#!/usr/bin/env python3
"""Fit scMACA to cell-by-gene expression and batch metadata, or export the effective configuration."""
from __future__ import annotations

import argparse
import copy
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import logging
import math
import platform
import sys
import threading
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .config import config as inherited_config
from .run import run_scmaca

SOURCE = Path(__file__).resolve().parent


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def json_safe(value):
    if isinstance(value, (float, np.floating)) and not math.isfinite(value):
        return "Infinity" if value > 0 else "-Infinity" if value < 0 else "NaN"
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    if isinstance(value, np.ndarray):
        return json_safe(value.tolist())
    if isinstance(value, np.generic):
        return json_safe(value.item())
    return value


def write_json(path, value):
    Path(path).write_text(json.dumps(json_safe(value), sort_keys=True,
                                    indent=2, allow_nan=False), encoding="utf-8")


def public_config(cfg):
    return {key: getattr(cfg, key) for key in sorted(dir(cfg))
            if key.isupper() and not key.startswith("_")}


def decode(value):
    if isinstance(value, str):
        if value == "Infinity":
            return float("inf")
        if value == "-Infinity":
            return -float("inf")
        if value == "NaN":
            raise ValueError("NaN is not a configuration value")
    if isinstance(value, dict):
        return {key: decode(item) for key, item in value.items()}
    if isinstance(value, list):
        return [decode(item) for item in value]
    return value


def apply_overrides(cfg, path):
    if path is None:
        return {}
    def reject(token):
        raise ValueError("Non-standard JSON constant: " + token)
    values = decode(json.loads(Path(path).read_text(encoding="utf-8"), parse_constant=reject))
    if not isinstance(values, dict):
        raise TypeError("Overrides must be a JSON object")
    for key, value in values.items():
        if not isinstance(key, str) or not key.isupper() or not hasattr(cfg, key):
            raise KeyError("Unknown or non-uppercase configuration key: " + str(key))
        setattr(cfg, key, value)
    return values


def source_hashes():
    files = {p.relative_to(SOURCE).as_posix(): sha256(p)
             for p in sorted(SOURCE.rglob("*.py"))}
    combined = hashlib.sha256("".join(f"{key}\0{files[key]}\n" for key in sorted(files)).encode()).hexdigest()
    return files, combined


def read_indexed_csv(path):
    # Inspect the raw header before the parser can suffix repeated gene names.
    header = pd.read_csv(path, header=None, nrows=1, dtype=str, keep_default_na=False).iloc[0].tolist()
    if len(header) < 2 or not all(header[1:]) or len(set(header[1:])) != len(header[1:]):
        raise ValueError(f"Missing or repeated data-column identifiers in {path.name}")
    table = pd.read_csv(path, dtype={0: str}, keep_default_na=False)
    ids = table.iloc[:, 0]
    if ids.eq("").any() or ids.duplicated().any():
        raise ValueError(f"Missing or repeated row identifiers in {path.name}")
    table = table.iloc[:, 1:]
    table.columns = header[1:]
    table.index = pd.Index(ids, name=header[0] or None)
    return table


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--expr", type=Path, help="CSV with cell IDs in the first column and genes across columns")
    p.add_argument("--meta", type=Path, help="CSV with matching cell IDs in the first column and a batch column")
    p.add_argument("--output-dir", required=True, type=Path)
    p.add_argument("--dataset", default="unnamed")
    p.add_argument("--overrides", type=Path)
    p.add_argument("--preprocessed", action="store_true")
    p.add_argument("--transpose-expr", action="store_true")
    p.add_argument("--export-default-only", action="store_true")
    args = p.parse_args()
    out = args.output_dir
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("Refusing to overwrite an existing run: " + str(out))
    out.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("scmaca.prospective.runner.%x" % id(out))
    logger.setLevel(logging.INFO)
    logger.propagate = False
    formatter = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
    run_handlers = [logging.FileHandler(out / "run.log", encoding="utf-8"),
                    logging.StreamHandler()]
    for handler in run_handlers:
        handler.setFormatter(formatter)
        logger.addHandler(handler)
    start = time.perf_counter()
    files, combined = source_hashes()
    versions = {}
    for name in ("numpy", "pandas", "scipy", "scikit-learn", "igraph", "leidenalg", "psutil"):
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = None
    manifest = {
        "status": "running", "study": "scMACA_fit",
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "dataset": args.dataset, "argv": sys.argv,
        "python": sys.version, "platform": platform.platform(), "versions": versions,
        "runner_sha256": sha256(__file__),
        "source_files_sha256": files, "source_combined_sha256": combined,
        "preprocessed": args.preprocessed, "transpose_expr": args.transpose_expr,
        "training_metadata_columns": [], "outputs_sha256": {},
    }
    write_json(out / "manifest.json", manifest)
    stop = threading.Event()
    peak = [0]
    def monitor():
        try:
            import psutil
            process = psutil.Process()
            while not stop.wait(0.1):
                peak[0] = max(peak[0], process.memory_info().rss)
        except Exception:
            pass
    thread = threading.Thread(target=monitor, daemon=True)
    thread.start()
    try:
        cfg = copy.deepcopy(inherited_config)
        manifest["overrides"] = apply_overrides(cfg, args.overrides)
        manifest["override_file_sha256"] = sha256(args.overrides) if args.overrides else None
        write_json(out / "effective_config.json", public_config(cfg))
        manifest["effective_config_sha256"] = sha256(out / "effective_config.json")
        if args.export_default_only:
            manifest["status"] = "config_export_only"
            return
        if args.expr is None or args.meta is None:
            raise ValueError("--expr and --meta are required")
        manifest.update(expr_sha256=sha256(args.expr), meta_sha256=sha256(args.meta))
        expr = read_indexed_csv(args.expr)
        if args.transpose_expr:
            expr = expr.T
        meta = read_indexed_csv(args.meta)
        if not expr.index.is_unique or not meta.index.is_unique:
            raise ValueError("Duplicate cell identifiers")
        if not expr.columns.is_unique or expr.index.hasnans or expr.columns.hasnans or meta.index.hasnans:
            raise ValueError("Duplicate genes or missing identifiers")
        if len(expr.index.difference(meta.index)) or len(meta.index.difference(expr.index)):
            raise ValueError("Expression and metadata must contain exactly the same cells")
        meta = meta.loc[expr.index]
        if (cfg.BATCH_COLUMN not in meta or meta[cfg.BATCH_COLUMN].isna().any()
                or meta[cfg.BATCH_COLUMN].eq("").any()):
            raise ValueError("Metadata requires a nonmissing batch column")
        if not all(pd.api.types.is_numeric_dtype(expr[c]) for c in expr):
            raise TypeError("Expression must contain only numeric values")
        values = expr.to_numpy(dtype=float)
        if not np.isfinite(values).all():
            raise ValueError("Expression contains nonfinite values")
        if not args.preprocessed and (values < 0).any():
            raise ValueError("Raw counts cannot be negative")
        training_meta = meta[[cfg.BATCH_COLUMN]].copy()
        manifest["training_metadata_columns"] = list(training_meta.columns)
        manifest["input_cells"] = len(expr)
        manifest["input_genes"] = expr.shape[1]
        manifest["status"] = "running_algorithm"
        write_json(out / "manifest.json", manifest)
        logger.info("Starting dataset=%s cells=%d genes=%d seed=%s", args.dataset, len(expr), expr.shape[1], cfg.SEED)
        embedding, diagnostics, arrays = run_scmaca(
            expr, training_meta, cfg, preprocessed=args.preprocessed,
            return_diagnostics=True, return_artifacts=True)
        embedding.to_csv(out / "embedding.csv", index_label="cell")
        write_json(out / "diagnostics.json", diagnostics)
        np.savez_compressed(out / "alignment_components.npz", **arrays)
        dropped = expr.index.difference(embedding.index)
        manifest["dropped_cell_ids"] = [str(x) for x in dropped]
        manifest["preprocessing_dropped_cells"] = len(dropped)
        manifest["output_cells"] = len(embedding)
        manifest["output_dimensions"] = embedding.shape[1]
        manifest["outputs_sha256"] = {name: sha256(out / name) for name in (
            "embedding.csv", "diagnostics.json", "alignment_components.npz", "effective_config.json")}
        manifest["status"] = "completed"
        logger.info("Completed cells=%d dimensions=%d preprocessing_drops=%d", *embedding.shape, len(dropped))
    except Exception as exc:
        manifest["status"] = "failed"
        manifest["error"] = {"type": type(exc).__name__, "message": str(exc)}
        logger.exception("Run failed; retaining configuration and failure manifest")
        raise
    finally:
        stop.set()
        thread.join(timeout=1)
        manifest["elapsed_seconds"] = time.perf_counter() - start
        manifest["peak_rss_bytes_sampled"] = peak[0] or None
        manifest["peak_rss_sampling_seconds"] = 0.1
        try:
            write_json(out / "manifest.json", manifest)
        finally:
            for handler in run_handlers:
                logger.removeHandler(handler)
                handler.flush()
                handler.close()


if __name__ == "__main__":
    main()
