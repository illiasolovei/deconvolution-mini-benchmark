from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np

RAW_FILE = "pbmc3k_raw.h5ad"
PROCESSED_FILE = "pbmc3k_processed.h5ad"
LABEL_KEY = "louvain"


def _read_or_download(data_dir: Path) -> tuple[ad.AnnData, ad.AnnData]:
    raw_path, proc_path = data_dir / RAW_FILE, data_dir / PROCESSED_FILE
    if not (raw_path.exists() and proc_path.exists()):
        import scanpy as sc

        sc.settings.datasetdir = data_dir
        sc.datasets.pbmc3k()
        sc.datasets.pbmc3k_processed()
    return ad.read_h5ad(raw_path), ad.read_h5ad(proc_path)


def load_pbmc3k(data_dir: str | Path = "data") -> ad.AnnData:
    raw, proc = _read_or_download(Path(data_dir))
    raw.var_names_make_unique()

    labels = proc.obs[LABEL_KEY]
    missing = ~labels.index.isin(raw.obs_names)
    if missing.any():
        raise ValueError(f"{missing.sum()} labelled barcodes are not in the raw file")

    adata = raw[labels.index].copy()
    adata.obs["cell_type"] = labels.astype("category").values
    return adata


def split_cells(
    adata: ad.AnnData, ref_fraction: float = 0.5, seed: int = 0
) -> tuple[ad.AnnData, ad.AnnData]:
    """Stratified split into (reference half, mixture half)."""
    # if not 0 < ref_fraction < 1:
    #     raise ValueError("ref_fraction in (0, 1)")

    rng = np.random.default_rng(seed)
    cell_type = adata.obs["cell_type"].to_numpy()
    ref_idx, mix_idx = [], []

    for t in np.unique(cell_type):
        idx = rng.permutation(np.flatnonzero(cell_type == t))
        if len(idx) < 2:
            raise ValueError(f"cell type {t!r} has {len(idx)} cell(s); need at least 2")
        n_ref = min(max(1, round(len(idx) * ref_fraction)), len(idx) - 1)
        ref_idx.extend(idx[:n_ref])
        mix_idx.extend(idx[n_ref:])

    return adata[np.sort(ref_idx)].copy(), adata[np.sort(mix_idx)].copy()
