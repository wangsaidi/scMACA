"""
clustering.py  (scMACA)
==========================
Per-batch:
  1. Hierarchical clustering on the consensus matrix into exactly K clusters
     (hierarchical_on_consensus)
  2. Merge fragment clusters (smaller than MIN_CLUSTER_SIZE) into the neighbor
     with highest consensus (merge_small_clusters)
  3. Select confident cells from each cluster (identify_confident_cells)
"""

import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform


def _exact_k_from_linkage(Z, n, k):
    parent = list(range(2 * n - 1))

    def find(x):
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:
            parent[x], x = root, parent[x]
        return root

    n_merge = max(0, n - k)
    for m in range(n_merge):
        a = int(Z[m, 0]); b = int(Z[m, 1]); new = n + m
        parent[find(a)] = new
        parent[find(b)] = new

    roots, labels = {}, np.empty(n, dtype=int)
    for i in range(n):
        r = find(i)
        if r not in roots:
            roots[r] = len(roots)
        labels[i] = roots[r]
    return labels


def hierarchical_on_consensus(CM, k, linkage_method):
    n = CM.shape[0]
    if k <= 1 or n <= 1:
        return np.zeros(n, dtype=int)
    k = min(k, n)

    dist = 1.0 - CM
    np.fill_diagonal(dist, 0.0)
    dist = (dist + dist.T) / 2.0
    dist[dist < 0] = 0.0
    condensed = squareform(dist, checks=False)
    Z = linkage(condensed, method=linkage_method)
    return _exact_k_from_linkage(Z, n, k)


def _cluster_consensus_matrix(CM, labels, clusters):
    K = len(clusters)
    idx = [np.where(labels == c)[0] for c in clusters]
    S = np.zeros((K, K))
    for a in range(K):
        for b in range(K):
            if a == b:
                S[a, b] = -np.inf
            else:
                S[a, b] = CM[np.ix_(idx[a], idx[b])].mean()
    return S


def merge_small_clusters(CM, labels, min_size, verbose=True, tag=""):
    labels = labels.copy()
    n_merged = 0
    while True:
        clusters = list(np.unique(labels))
        if len(clusters) <= 1:
            break
        sizes = np.array([int((labels == c).sum()) for c in clusters])
        small = [i for i in range(len(clusters)) if sizes[i] < min_size]
        if len(small) == 0:
            break
        i_small = small[int(np.argmin(sizes[small]))]
        S = _cluster_consensus_matrix(CM, labels, clusters)
        target = int(np.argmax(S[i_small]))
        labels[labels == clusters[i_small]] = clusters[target]
        n_merged += 1

    uniq = {c: i for i, c in enumerate(sorted(np.unique(labels)))}
    labels = np.array([uniq[c] for c in labels], dtype=int)
    return labels


def identify_confident_cells(snn, labels, quantile_cutoff, min_cluster, min_confident=3):
    snn = snn.tocsr()
    n = snn.shape[0]
    confident_mask = np.zeros(n, dtype=bool)

    for c in np.unique(labels):
        idx = np.where(labels == c)[0]
        if len(idx) < min_cluster:
            if len(idx) == 0:
                continue
            Si = snn[idx][:, idx].toarray()
            colsi = Si.sum(axis=0) / Si.shape[0]
            order = np.argsort(-colsi)
            confident_mask[idx[order[:min(min_confident, len(idx))]]] = True
            continue
        Si = snn[idx][:, idx].toarray()
        colsi = Si.sum(axis=0) / Si.shape[0]
        thresh = np.quantile(colsi, quantile_cutoff)
        keep = idx[colsi > thresh]
        if len(keep) < min_confident:
            order = np.argsort(-colsi)
            keep = idx[order[:min(min_confident, len(idx))]]
        confident_mask[keep] = True
    return confident_mask
