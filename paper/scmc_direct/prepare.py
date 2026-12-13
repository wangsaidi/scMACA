"""Partition retained cell-by-gene RNA counts by batch in order of first appearance."""
import argparse
import json
from pathlib import Path

from fit import STUDIES, metadata, sha
import numpy as np
import pandas as pd
from scipy import io, sparse


def prepare(src, dest, cohort):
    cells = pd.read_csv(src/"cells.csv", dtype=str)[["fit_id", "batch"]]
    counts = sparse.load_npz(src/"counts.npz").tocsr()
    counts.sum_duplicates()
    assert len(cells) == counts.shape[0] == STUDIES[cohort][0]
    assert cells.notna().all().all() and cells.fit_id.is_unique
    assert np.isfinite(counts.data).all() and np.all(counts.data >= 0)
    assert np.all(counts.data == np.floor(counts.data))
    assert counts.data.max() <= np.iinfo(np.int32).max
    assert (np.asarray(counts.sum(axis=1)).ravel() > 0).all()
    dest.mkdir(parents=True)
    cells["row"] = np.arange(len(cells))
    cells["uid"] = [f"C{i:05d}" for i in range(len(cells))]
    records, batches = [], []
    for i, (_, part) in enumerate(cells.groupby("batch", sort=False)):
        key = f"B{i:02d}"
        subset = counts[part.row.to_numpy()].astype(np.int32)
        path = dest/(key+".mtx")
        io.mmwrite(str(path), subset.T, field="integer", symmetry="general")
        records.append(dict(block=key, n=len(part), genes=counts.shape[1],
                            umis=int(subset.sum()), sha256=sha(path)))
        batches.append(part.assign(block=key))
    panel = pd.concat(batches, ignore_index=True)
    panel.to_csv(dest/"map.csv", index=False)
    panel[["block", "uid"]].to_csv(dest/"rows.csv", index=False)
    pd.DataFrame(records).to_csv(dest/"blocks.csv", index=False)
    metadata(dest, cohort)
    names = ("cells.csv", "counts.npz")
    (dest/"inputs.json").write_text(json.dumps({name:sha(src/name) for name in names}, indent=2),
                                    encoding="utf-8")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep validation assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    for study in STUDIES:
        prepare(args.inputs/study, args.out/study, study)
