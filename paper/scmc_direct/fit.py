"""Run the pinned scMC workflow on retained, unnormalised RNA count matrices."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pandas as pd
from scipy.linalg import eigh
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
PIN = "74a82e0883af235292b316ad810893ea4cc359f4dd9a99e33a02aeb0e2e4efab"
STUDIES = {"lawlor": (16382, 10), "vallet": (9737, 20)}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def metadata(folder, cohort):
    n, batches = STUDIES[cohort]
    blocks = pd.read_csv(folder/"blocks.csv")
    cells = pd.read_csv(folder/"map.csv", dtype=str)
    rows = pd.read_csv(folder/"rows.csv", dtype=str)
    assert len(blocks) == batches and blocks.genes.nunique() == 1
    assert blocks.block.to_list() == [f"B{i:02d}" for i in range(batches)]
    assert len(cells) == n and cells.batch.nunique() == batches
    assert cells[["fit_id", "uid", "block", "batch", "row"]].notna().all().all()
    assert cells.uid.is_unique and cells.fit_id.is_unique
    assert cells.groupby("block").batch.nunique().eq(1).all()
    pd.testing.assert_frame_equal(rows, cells[["block", "uid"]])
    np.testing.assert_array_equal(rows.block, np.repeat(blocks.block.to_numpy(), blocks.n))
    for b in blocks.itertuples():
        if sha(folder/(b.block+".mtx")) != b.sha256:
            raise ValueError(f"Invalid input checksum in {b.block}")
    cells["row"] = cells.row.astype(int)
    cells = cells.sort_values("row")
    np.testing.assert_array_equal(cells.row, np.arange(n))
    return cells


def matrix(folder, name, n, p):
    path = folder/(name+".bin")
    assert path.stat().st_size == n*p*8
    return np.memmap(path, mode="r", dtype="<f8", shape=(n, p), order="F")


def operator(folder):
    """Materialise the centred operator at lambda=1 for repeated products."""
    n, p, m, cells = map(int, (folder/"shape.txt").read_text().split())
    x = matrix(folder, "X", n, p)
    y = matrix(folder, "Y", n, m)
    assert np.max(abs(x.mean(0))) < 1e-10 and np.max(abs(y.mean(0))) < 1e-10
    kernel = y @ y.T
    a = x.T @ (x - kernel @ x)
    a = (a + a.T)/2
    probes = np.random.default_rng(20261213).normal(size=(p, 4))
    expected = x.T @ ((np.eye(n)-kernel) @ (x @ probes))
    err = np.linalg.norm(a @ probes - expected) / np.linalg.norm(expected)
    assert err < 1e-10
    return a, matrix(folder, "D", p, cells), float(err)


def project(a, data, basis):
    """Check the 40 largest algebraic eigenvalues and distances against LAPACK."""
    eigen = np.diag(basis.T @ a @ basis)
    values, vectors = eigh(a, subset_by_index=[len(a)-41, len(a)-1], driver="evr")
    assert values[1] > values[0]
    np.testing.assert_allclose(np.sort(eigen), values[1:], rtol=1e-7, atol=1e-7)
    np.testing.assert_allclose(basis.T @ basis, np.eye(40), atol=1e-7, rtol=0)
    residual = np.linalg.norm(a @ basis - basis*eigen)/np.linalg.norm(eigen)
    assert residual < 1e-7
    z = data.T @ basis
    check = data.T @ vectors[:, 1:]
    assert np.isfinite(z).all() and np.linalg.matrix_rank(z) == 40
    ix = np.random.default_rng(20261213).choice(len(z), min(len(z), 256), replace=False)
    delta = np.max(np.abs(cdist(z[ix], z) - cdist(check[ix], check)))
    assert delta < 1e-5
    return z, {"relative_residual": float(residual), "distance_max_discrepancy": float(delta)}


def command(rscript, script, log, *args):
    with log.open("wb") as out:
        process = subprocess.run([rscript, "--vanilla", str(HERE/script), *map(str, args)],
                       stdout=out, stderr=subprocess.STDOUT)
    if process.returncode:
        raise RuntimeError(log.read_text(errors='replace')[-1200:])


def fit(args, cohort, seed, cells):
    src = args.rna / cohort
    dest = args.out / cohort / f"seed{seed}"
    dest.mkdir(parents=True)
    command(args.rscript, "fit.R", dest/"fit.log", src, dest, args.source/"R/modeling.R", seed)
    a, data, err = operator(dest)
    a.astype("<f8").tofile(dest/"A.bin")
    command(args.rscript, "solve.R", dest/"solver.log", dest, seed)
    solver = pd.read_csv(dest/"solver.csv").iloc[0].to_dict()
    assert solver["nconv"] == 40 and solver["seed"] == seed
    z, audit = project(a, data, matrix(dest, "vectors", len(a), 40))
    names = pd.Index((dest/"order.txt").read_text().splitlines())
    assert len(z) == len(names) and names.is_unique and set(names) == set(cells.uid)
    target = dest/"embedding.npz"
    np.savez(target, Z=z[names.get_indexer(cells.uid)],
             fit_id=cells.fit_id.to_numpy(str), batch=cells.batch.to_numpy(str))
    audit.update(solver, cohort=cohort, operator_error=err, sha256=sha(target),
                 input_map=sha(src/"map.csv"), input_blocks=sha(src/"blocks.csv"))
    (dest/"audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(cohort, seed, "complete", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Keep validation assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("rna", "source", "out"):
        parser.add_argument("--"+flag, type=Path, required=True)
    parser.add_argument("--workers", choices=range(1, 5), type=int, default=4)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    script = (args.source/"R/modeling.R").read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(script).hexdigest() != PIN:
        raise ValueError("Use the pinned official R source specified in README.md.")
    cells = {ds: metadata(args.rna/ds, ds) for ds in STUDIES}
    args.out.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(fit, args, ds, k, cells[ds]) for ds in STUDIES for k in (1, 18)]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
