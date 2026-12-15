"""Sample-level QC from a variance-stabilised (DESeq2::vst) matrix: PCA and
a clustered sample-distance heatmap."""

import numpy as np
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA

from .deseq2 import round_significant

# DESeq2::plotPCA defaults: the 500 rows with the highest variance, centred
# but not scaled (prcomp's defaults).
PCA_NTOP = 500
MAX_COMPONENTS = 4


def pca(vst, ntop=PCA_NTOP):
    """PCA as DESeq2::plotPCA computes it, for every component.

    Returns sample coordinates on the first MAX_COMPONENTS components and
    the percentage of variance each one explains, out of all components
    (plotPCA's percentVar).
    """
    variances = vst.var(axis=1, ddof=1)
    top = variances.sort_values(ascending=False, kind="stable").index[:ntop]
    x = vst.loc[top].T.to_numpy()
    n_components = min(x.shape)
    model = PCA(n_components=n_components, svd_solver="full")
    coords = model.fit_transform(x)
    k = min(MAX_COMPONENTS, n_components)
    return {
        "ntop": len(top),
        "percent_var": [
            round(100 * float(v), 2) for v in model.explained_variance_ratio_[:k]
        ],
        "coords": [round_significant(coords[:, i]) for i in range(k)],
    }


def distances(vst):
    """Euclidean distances between samples over all rows, as in the DESeq2
    vignette (dist(t(assay(vsd)))), ordered by complete-linkage clustering
    (pheatmap's default)."""
    x = vst.T.to_numpy()
    condensed = pdist(x, metric="euclidean")
    if len(x) > 2:
        order = leaves_list(linkage(condensed, method="complete")).tolist()
    else:
        order = list(range(len(x)))
    matrix = squareform(condensed)
    return {
        "order": order,
        "matrix": [round_significant(row) for row in matrix],
    }


def samples_view(vst, samples):
    """QC data for one VST matrix, limited to samples in the sample sheet
    (the workflows drop samples left out of it)."""
    keep = [s for s in samples.samples if s in vst.columns]
    if len(keep) < 2:
        raise ValueError("A VST matrix needs at least two samples from the sheet")
    vst = vst[keep]
    vst = vst[np.isfinite(vst).all(axis=1)]
    return {
        "samples": keep,
        "conditions": [samples.condition[s] for s in keep],
        "batches": [samples.batch[s] for s in keep],
        "n_rows": int(len(vst)),
        "pca": pca(vst),
        "distances": distances(vst),
    }
