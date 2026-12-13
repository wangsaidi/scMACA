"""
snn.py
======
Per-batch:
  1. Build the SNN graph (PCA -> KNN; edge weight = Jaccard overlap of KNN neighborhoods)
  2. Multi-resolution Leiden community detection
  3. Consensus matrix (cell x cell co-clustering frequency) from the partitions

Only informative partitions (community count > 1 and < n) are accumulated into
the consensus matrix; if none are informative, all partitions are used.
If leidenalg/igraph is unavailable, _leiden_single falls back to a pure-scipy
resolution-controllable community detection.
"""

import numpy as np
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
import scipy.sparse as sp


def build_snn(X, n_pca, k, prune, seed):
    n_cells = X.shape[0]
    n_comp = min(n_pca, X.shape[1], max(1, n_cells - 1))
    pca = PCA(n_components=n_comp, random_state=seed)
    pca_emb = pca.fit_transform(X)

    k_eff = min(k, n_cells - 1) if n_cells > 1 else 1
    nn = NearestNeighbors(n_neighbors=k_eff + 1)
    nn.fit(pca_emb)
    _, knn_idx = nn.kneighbors(pca_emb)

    rows = np.repeat(np.arange(n_cells), knn_idx.shape[1])
    cols = knn_idx.flatten()
    data = np.ones(len(rows))
    A = sp.csr_matrix((data, (rows, cols)), shape=(n_cells, n_cells))

    inter = (A @ A.T).toarray()
    deg = np.array(A.sum(axis=1)).flatten()
    union = deg[:, None] + deg[None, :] - inter
    with np.errstate(divide="ignore", invalid="ignore"):
        jac = np.where(union > 0, inter / union, 0.0)

    jac[jac <= prune] = 0.0
    np.fill_diagonal(jac, 1.0)
    jac = np.maximum(jac, jac.T)
    snn = sp.csr_matrix(jac)
    return snn, pca_emb


# ---------------------------------------------------------------------------
# Single Leiden run (leidenalg preferred; pure-scipy fallback otherwise)
# ---------------------------------------------------------------------------
def _leiden_single(snn, resolution, seed):
    try:
        import igraph as ig
        import leidenalg
    except Exception:
        return _louvain_single_fallback(snn, resolution, seed)

    snn_coo = sp.triu(snn, k=1).tocoo()
    edges = list(zip(snn_coo.row.tolist(), snn_coo.col.tolist()))
    weights = snn_coo.data.tolist()

    g = ig.Graph(n=snn.shape[0], edges=edges, directed=False)
    g.es["weight"] = weights

    part = leidenalg.find_partition(
        g,
        leidenalg.RBConfigurationVertexPartition,
        weights="weight",
        resolution_parameter=resolution,
        seed=seed,
    )
    return np.array(part.membership, dtype=int)


def _louvain_single_fallback(snn, resolution, seed):
    rng = np.random.default_rng(seed)
    A = snn.tocsr().astype(np.float64)
    n = A.shape[0]
    A = A - sp.diags(A.diagonal())
    deg = np.asarray(A.sum(axis=1)).ravel()
    m2 = deg.sum()
    if m2 <= 0:
        return np.arange(n, dtype=int)
    gamma = float(resolution)
    comm = np.arange(n, dtype=int)
    Acsr = A.tocsr()

    comm_deg = deg.copy()
    improved = True
    passes = 0
    while improved and passes < 20:
        improved = False
        passes += 1
        order = rng.permutation(n)
        for i in order:
            ci = comm[i]
            ki = deg[i]
            row = Acsr.getrow(i)
            neigh = row.indices
            wts = row.data
            k_in = {}
            for j, w in zip(neigh, wts):
                cj = comm[j]
                k_in[cj] = k_in.get(cj, 0.0) + w
            comm_deg[ci] -= ki
            best_c, best_gain = ci, 0.0
            base = k_in.get(ci, 0.0) - gamma * ki * comm_deg[ci] / m2
            for cj, kin in k_in.items():
                if cj == ci:
                    continue
                gain = kin - gamma * ki * comm_deg[cj] / m2 - base
                if gain > best_gain + 1e-12:
                    best_gain, best_c = gain, cj
            comm[i] = best_c
            comm_deg[best_c] += ki
            if best_c != ci:
                improved = True
    uniq = {c: idx for idx, c in enumerate(sorted(np.unique(comm)))}
    return np.array([uniq[c] for c in comm], dtype=int)


def multi_resolution_consensus(snn, resolutions, seed, skip_trivial=True):
    n = snn.shape[0]
    partitions = []
    n_clusters_each = []
    for r in resolutions:
        labels = _leiden_single(snn, r, seed)
        nc = len(np.unique(labels))
        n_clusters_each.append(nc)
        partitions.append((nc, labels))

    if skip_trivial:
        chosen = [lab for nc, lab in partitions if (nc > 1 and nc < n)]
        if len(chosen) == 0:
            chosen = [lab for _, lab in partitions]
    else:
        chosen = [lab for _, lab in partitions]

    CM = np.zeros((n, n), dtype=np.float64)
    for labels in chosen:
        same = (labels[:, None] == labels[None, :]).astype(np.float64)
        CM += same
    CM /= max(1, len(chosen))
    return CM, n_clusters_each
