"""Replay the cell-line policy contrast or rescore four fixed archives."""
import argparse
import hashlib
import io
import json
import platform
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy.spatial.distance import cdist
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
SEEDS = (1, 18)


def read_coordinates(path, ids):
    # Use Python's round-trip float conversion for the exact boundary-tie comparison.
    coordinates = pd.read_csv(path, index_col=0, dtype=str)
    np.testing.assert_array_equal(coordinates.index, ids)
    return coordinates.to_numpy(dtype=np.float64)


def mixture_neighbours(coords, queries, references, same_line):
    """Use ID order at exact distance ties for set overlap and fractional votes for labels."""
    retained, matched = [], []
    ref_coordinates = coords[references]
    for start in range(0, len(queries), 128):
        block = slice(start, start + 128)
        distances = cdist(coords[queries[block]], ref_coordinates)
        ranks = np.argsort(distances, kind="stable", axis=1)[:, :15]
        retained.append(np.sort(ranks, axis=1))
        cutoff = np.take_along_axis(distances, ranks[:, -1:], axis=1)
        closer = distances < cutoff
        equal = distances == cutoff
        available = 15 - closer.sum(axis=1)
        votes = (same_line[block] & closer).sum(axis=1)
        matched.append(votes + available * (same_line[block] & equal).sum(axis=1) / equal.sum(axis=1))
    return np.concatenate(retained), np.concatenate(matched)


def score_mixture(bundle, temp, output):
    sys.path.insert(0, str(ROOT / "src"))
    from scmaca.replay import replay

    calls = pd.read_csv(bundle.open("mixture_snv.csv"), index_col=0)
    truth = calls.loc[calls.snv_call.isin(["293T", "Jurkat"]), "snv_call"]
    if len(truth) != 3234 or not truth.index.is_unique:
        raise ValueError("Unexpected genotype roster")
    summaries, cells = [], []
    for seed in SEEDS:
        fit = temp / f"seed{seed}"
        fit.mkdir()
        for name in ("diagnostics.json", "effective_config.json", "embedding.csv", "alignment_components.npz"):
            (fit / name).write_bytes(bundle.read(f"seed{seed}/{name}"))
        diagnostic = json.loads((fit / "diagnostics.json").read_bytes())
        assignments = pd.DataFrame(diagnostic["cell_assignments"]).set_index("cell_id")
        if not assignments.index.is_unique:
            raise ValueError("Duplicate fitted-cell identifier")
        with np.load(fit / "alignment_components.npz", allow_pickle=False) as source:
            ids = pd.Index(source["cell_ids"].astype(str))
            start = source["shared_pca"]
        np.testing.assert_array_equal(ids, assignments.index)
        refs = assignments.loc[assignments.batch.ne("2")].sort_index()
        q, r = ids.get_indexer(truth.index), ids.get_indexer(refs.index)
        if len(r) != 6143 or np.min(q) < 0 or not assignments.iloc[q].batch.eq("2").all():
            raise ValueError("Query and reference rosters do not match the archived fit")
        same = np.equal.outer(truth.eq("293T").to_numpy(), refs.batch.eq("0").to_numpy())
        native = read_coordinates(fit / "embedding.csv", ids)
        native_ids, native_votes = mixture_neighbours(native, q, r, same)
        _, input_votes = mixture_neighbours(start, q, r, same)
        np.testing.assert_array_equal(native_votes, np.full(len(q), 15))
        np.testing.assert_allclose(input_votes.sum(), {1:40521,18:41169}[seed], atol=1e-9, rtol=0)
        for policy, keep in [("graph_order", False), ("fixed_order", True)]:
            dest = temp / f"{policy}_{seed}"
            replay(fit, dest, keep)
            result = json.loads((dest / "comparison.json").read_bytes())
            if keep and result["batch_order"] != diagnostic["alignment"]["order"]:
                raise ValueError("Restricted replay did not preserve the requested order")
            fitted = read_coordinates(dest / "embedding.csv", ids)
            restricted_ids, restricted_votes = mixture_neighbours(fitted, q, r, same)
            np.testing.assert_array_equal(restricted_votes, native_votes)
            overlap = (native_ids[:, :, None] == restricted_ids[:, None, :]).any(axis=2).sum(axis=1)
            changes = int((overlap < 15).sum())
            if changes != 3229:
                raise ValueError(f"Unexpected number of changed queries at seed {seed} under {policy}: {changes}")
            summaries.append(dict(seed=seed, policy=policy, queries=len(q), positions=15*len(q),
                                  native_order=diagnostic["alignment"]["order"], restricted_order=result["batch_order"],
                                  threshold_links=result["threshold_links"], restricted_links=result["one_to_one_links"],
                                  input_matches=float(input_votes.sum()), threshold_matches=float(native_votes.sum()),
                                  restricted_matches=float(restricted_votes.sum()), changed_reference_sets=changes,
                                  mean_shared_refs=float(overlap.mean())))
            cells.append(pd.DataFrame(dict(seed=seed, policy=policy, query_id=truth.index, genotype=truth.values,
                                           input_matches=input_votes, threshold_matches=native_votes,
                                           restricted_matches=restricted_votes, shared_ids=overlap)))
    pd.concat(cells, ignore_index=True).to_csv(output / "mixture_cells.csv", index=False)
    return summaries


def score_archives(bundle, output):
    rows, summaries = [], []
    pins = json.loads(bundle.read("archive_sources.json"))
    for name, pin in pins.items():
        with np.load(io.BytesIO(bundle.read(name+".npz")), allow_pickle=False) as data:
            raw, ids, labels = data["raw"], data["ids"], data["labels"]
            if hashlib.sha256("\n".join(ids).encode()).hexdigest() != pin["id_sha256"]:
                raise ValueError(f"Unexpected identifier order in {name}")
            if len(set(ids)) != 2000 or raw.shape != (2000,pin["archived_width"]):
                raise ValueError(f"Unexpected sample size or dimension for {name}")
            scaled = StandardScaler().fit_transform(raw)
            reduced = PCA(n_components=10,random_state=20261103).fit_transform(scaled) if scaled.shape[1] > 10 else scaled
            graphs = []
            for tag, coordinates in [("native",raw),("rescored",reduced)]:
                model = NearestNeighbors(n_neighbors=30, algorithm="auto", n_jobs=1).fit(coordinates)
                neighbours = model.kneighbors(return_distance=False)
                np.testing.assert_array_equal(neighbours, data[tag], err_msg=f"{name} {tag} rank mismatch")
                graphs.append(neighbours)
            original, rescored = graphs
            shared = (original[:,:,None] == rescored[:,None,:]).any(axis=2).sum(axis=1)
            before, after = [(labels[g] == labels[:,None]).sum(axis=1) for g in graphs]
            summaries.append(dict(dataset=name, queries=len(ids), original_width=raw.shape[1],
                                  scoring_width=reduced.shape[1], changed_reference_sets=int((shared<30).sum()),
                                  changed_same_label_counts=int((before!=after).sum())))
            rows.append(pd.DataFrame(dict(dataset=name,query_id=ids,shared_ids=shared,
                                          archived_matches=before,rescored_matches=after)))
    if len(rows) != 4:
        raise ValueError("Four distinct archives are required")
    pd.concat(rows, ignore_index=True).to_csv(output / "archive_cells.csv", index=False)
    return summaries


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--only", choices=("mixture","archives"), required=True)
    cli.add_argument("--out", type=Path, required=True, help="New or empty output directory")
    args = cli.parse_args()
    if args.out.exists() and any(args.out.iterdir()):
        cli.error("Specify a new or empty output directory.")
    path = ROOT / "release_assets/scMACA_retrieval_inputs.zip"
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    expected = json.loads((ROOT/"SHA256.json").read_bytes())["release_assets"]
    if digest != expected[path.relative_to(ROOT).as_posix()]:
        raise ValueError("Retrieval asset hash mismatch")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent) as tmp, threadpool_limits(limits=1), ZipFile(path) as bundle:
        stage = Path(tmp)/"results"
        stage.mkdir()
        if args.only == "mixture":
            rows = score_mixture(bundle, Path(tmp), stage)
        else:
            rows = score_archives(bundle, stage)
        report = dict(input_sha256=digest, python=platform.python_version(), numpy=np.__version__,
                      pandas=pd.__version__, scipy=scipy.__version__, sklearn=sklearn.__version__, results=rows)
        (stage/"verification.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
        args.out.mkdir(exist_ok=True)
        for file in stage.iterdir():
            file.replace(args.out/file.name)
        print(json.dumps(rows))


if __name__ == "__main__":
    main()
