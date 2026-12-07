# deconvolution-mini-benchmark

A small, reproducible benchmark of classical bulk-deconvolution estimators on pseudo-bulk mixtures built from PBMC 3k single-cell data, under controlled noise, a cell type missing from the reference, and a reference that doesn't match the mixture.

> **Status:** in progress, December 2026. Sections marked *TBD* get filled in as the results come in. 

> **Note on transparancy:** Academic language and LaTeX structures were enriched with the help of Claude AI.

---

## Problem

Bulk deconvolution treats the expression profile of a tissue sample as a mixture of cell-type reference profiles:

$$
y = Xc + \varepsilon, \qquad c \ge 0,\ \ \textstyle\sum_k c_k = 1
$$

| Symbol | Shape | Meaning |
|---|---|---|
| $y$ | $p$ | bulk expression of one sample over $p$ genes |
| $X$ | $p \times q$ | reference matrix, one column per cell type |
| $c$ | $q$ | cell-type proportions to recover |
| $\varepsilon$ | $p$ | noise |

The benchmark asks how far standard estimators can be trusted when the assumptions behind this model are violated in a controlled way, with the true proportions $c$ known.

## Why these scenarios

1. **Noise and conditioning.** Some cell types have nearly identical profiles, for example CD4 and CD8 T cells. Their columns in $X$ are then close to collinear, so $\kappa(X)$ is large, and a small amount of noise in $y$ can move proportion from one of these types to the other. The benchmark measures this directly.
2. **A cell type missing from the reference.** Real tissue contains cells the reference doesn't cover. A constrained least-squares fit has to explain their signal using the profiles it does have, which distorts the reported proportions. Handling this case is one of the two extensions ADTD [1] makes to plain deconvolution, through a hidden background term.
3. **Reference mismatch** *(optional, dropped first if time runs short)*. Cells in a tissue express genes differently from the reference cells. ADTD [1] addresses this by adapting $X$ to each sample.

This repo does **not** implement ADTD or DTD. It measures how much the classical baselines degrade in exactly the situations those methods were designed for.

## Data

- **PBMC 3k** (10x Genomics), loaded with `scanpy.datasets.pbmc3k()` for raw counts (2,700 cells × 32,738 genes) and `scanpy.datasets.pbmc3k_processed()` for cell-type labels (`louvain`, 8 types, 2,638 cells after QC).
- Cells are matched across the two by barcode. The ~62 cells removed by QC are dropped.
- Only the labels are taken from the processed file. Its expression values are normalised and scaled, so every count comes from the raw file.

> **Data files are not tracked in git.** On first run, scanpy downloads `pbmc3k_raw.h5ad` (~6 MB) and `pbmc3k_processed.h5ad` (~24 MB) into `data/`, and later runs reuse them from there. `data/` is listed in `.gitignore`. To use copies you already have, place them in `data/` under exactly these file names.

TBD

## License

MIT
