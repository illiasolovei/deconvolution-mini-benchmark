"""Build the reference matrix X and the pseudo-bulk mixtures with known proportions.

Everything that defines X uses the reference halfonly. The mixtures use the other half.
Units: X is the mean raw count of 1 cell of each type, a mixture is the summed
counts of N cells divided by N, so y = X c holds directly in cell fractions.
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def _dense(X) -> np.ndarray:
    return X.toarray() if sp.issparse(X) else np.asarray(X)


def cell_types(adata: ad.AnnData) -> list[str]:
    """Cell types in a fixed order (the category order), used everywhere."""
    return list(adata.obs["cell_type"].cat.categories)


def select_markers(ref: ad.AnnData, n_per_type: int = 50) -> list[str]:
    """Union of the top marker genes per cell type, computed on the reference half.

    Wilcoxon rank-sum test on log-normalised counts.
    Normalisation is used only to RANK genes; X itself is built from raw counts.
    """
    import scanpy as sc

    tmp = ref.copy()
    sc.pp.normalize_total(tmp, target_sum=1e4)
    sc.pp.log1p(tmp)
    sc.tl.rank_genes_groups(tmp, groupby="cell_type", method="wilcoxon")

    names = tmp.uns["rank_genes_groups"]["names"]
    genes: list[str] = []
    for t in cell_types(ref):
        for g in list(names[t][:n_per_type]):
            if g not in genes:
                genes.append(g)
    return genes


def build_reference(ref: ad.AnnData, genes: list[str]) -> pd.DataFrame:
    """X: genes x cell types, the mean raw count per cell of each type."""
    sub = ref[:, genes]
    counts = _dense(sub.X)
    labels = sub.obs["cell_type"].to_numpy()
    return pd.DataFrame(
        {t: counts[labels == t].mean(axis=0) for t in cell_types(ref)},
        index=genes,
    )


def simulate_mixtures(
    mix: ad.AnnData,
    genes: list[str],
    n_mixtures: int = 200,
    n_cells: int = 1000,
    alpha: float = 1.0,
    seed: int = 0,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Pseudo-bulk Y (genes x mixtures) and true proportions C (types x mixtures).

    For each mixture: draw c ~ Dirichlet(alpha), draw cell counts per type
    ~ Multinomial(n_cells, c), sample that many cells of each type from the
    mixture half (with replacement: rare types have only a few cells), sum
    their raw counts and divide by n_cells. The ground truth is the REALISED
    fraction of cells, not the Dirichlet draw.
    """
    rng = np.random.default_rng(seed)
    types = cell_types(mix)
    counts = _dense(mix[:, genes].X)
    labels = mix.obs["cell_type"].to_numpy()
    idx_by_type = [np.flatnonzero(labels == t) for t in types]

    Y = np.zeros((len(genes), n_mixtures))
    C = np.zeros((len(types), n_mixtures))
    for j in range(n_mixtures):
        c = rng.dirichlet(np.full(len(types), alpha))
        k = rng.multinomial(n_cells, c)
        picked = np.concatenate(
            [rng.choice(idx, size=n, replace=True) for idx, n in zip(idx_by_type, k)]
        )
        Y[:, j] = counts[picked].sum(axis=0) / n_cells
        C[:, j] = k / n_cells

    cols = [f"mix{j}" for j in range(n_mixtures)]
    return pd.DataFrame(Y, index=genes, columns=cols), pd.DataFrame(C, index=types, columns=cols)


def add_noise(Y: pd.DataFrame, sigma: float, seed: int = 0) -> pd.DataFrame:
    """Multiplicative log-normal noise per gene and mixture, mean-preserving.

    y <- y * exp(sigma * z - sigma^2 / 2), z ~ N(0, 1). The -sigma^2/2 term makes
    the expected factor exactly 1, so noise adds spread but no systematic bias.
    """
    if sigma == 0:
        return Y.copy()
    rng = np.random.default_rng(seed)
    z = rng.standard_normal(Y.shape)
    return Y * np.exp(sigma * z - sigma**2 / 2)
