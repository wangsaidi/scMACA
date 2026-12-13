"""Reconstruct the public 600-cell timing input directly from three 10x archives."""
import hashlib
import io
import tarfile
from collections import Counter
import numpy as np
from scipy.io import mmread

ARCHIVES = {
    '293t.tar.gz': '3f44b3027c55d621be2d5344bd8e8f1de5f29097c624bd892c0a3c9049062715',
    'jurkat.tar.gz': '2a72bfc734623792425728a2d1184649aa4e915cb6d1d31eb1d118cf429a926c',
    'mix.tar.gz': 'ef158da9339df2f0a154d3bbe5cfc906c2d7eca80196603b98f7096f181eedff',
}
AXES = {
    'batch': '6795e1fa649515712a57d4acb2816dd1ebab825ebd2e5ecb2ff24f35b9110f4e',
    'cell': 'de4a3638b77ee85b414e490d11b3a7deb936b9980cd37d801b7ffe5e89e2050c',
    'genes': '0f405ca81551bcc142eee36758857c4053ec5f4709345079f3037f091a724ac1',
    'x': 'd829af78a52463df37378ef114b5c8050becc4c99698299fb8df82ccac1523df',
}


def check_prepared(path):
    with np.load(path, allow_pickle=False) as a:
        for k, expected in AXES.items():
            raw = a[k].astype('<f8').tobytes() if k == 'x' else '\n'.join(a[k]).encode()
            if hashlib.sha256(raw).hexdigest() != expected:
                raise ValueError(f"Timing input differs along {k}.")


def prepare_10x(folder, work):
    counts, cells, batches = [], [], []
    seen = Counter()
    for batch, (name, expected) in enumerate(ARCHIVES.items()):
        archive = folder / name
        with archive.open('rb') as f:
            if hashlib.file_digest(f, 'sha256').hexdigest() != expected:
                raise ValueError(f"Unexpected 10x archive: {name}")
        with tarfile.open(archive) as t:
            def read(file):
                return t.extractfile('filtered_matrices_mex/hg19/' + file).read()
            genes = [x.split('\t')[1] for x in read('genes.tsv').decode().splitlines()]
            if batch == 0:
                features = genes
            elif features != genes:
                raise ValueError("Different feature axes.")
            ids = []
            for bc in read('barcodes.tsv').decode().splitlines():
                ids.append(bc if not seen[bc] else f"{bc}.{seen[bc]}")
                seen[bc] += 1
            take = sorted(sorted(range(len(ids)), key=lambda i: hashlib.sha256(ids[i].encode()).digest())[:200])
            X = mmread(io.BytesIO(read("matrix.mtx"))).T.tocsr()
            if X.shape != (len(ids), len(genes)):
                raise ValueError("10x dimensions differ from axis lengths.")
            counts.append(X[take].toarray())
            cells.extend(ids[i] for i in take)
            batches.extend([str(batch)] * len(take))
    np.savez(work / 'raw.npz', cell=cells, genes=features, batch=batches, x=np.vstack(counts))
