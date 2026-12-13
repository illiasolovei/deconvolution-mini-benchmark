# deconvolution-mini-benchmark

A small, reproducible benchmark of classical bulk-deconvolution estimators on pseudo-bulk mixtures built from PBMC 3k single-cell data, under controlled noise and with a cell type missing from the reference.

> **Status:** in progress, December 2026. Sections marked *TBD* get filled in as the results come in. 

> **Note on transparency:** Parts of the code, including the tests, and of the text were drafted with the help of Claude AI and served as a skeleton for my later adaptation and extension. I designed this benchmark, made the methodological decisions and conducted the experiments.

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

This repo does **not** implement ADTD or DTD. It measures how much the classical baselines degrade in exactly the situations those methods were designed for.

## Data

- **PBMC 3k** (10x Genomics), loaded with `scanpy.datasets.pbmc3k()` for raw counts (2,700 cells × 32,738 genes) and `scanpy.datasets.pbmc3k_processed()` for cell-type labels (`louvain`, 8 types, 2,638 cells after QC).
- Cells are matched across the two by barcode. The 62 cells removed by QC are dropped.
- Only the labels are taken from the processed file. Its expression values are normalised and scaled, so every count comes from the raw file.

> **Data files are not tracked in git.** On first run, scanpy downloads `pbmc3k_raw.h5ad` (~6 MB) and `pbmc3k_processed.h5ad` (~24 MB) into `data/`, and later runs reuse them from there. `data/` is listed in `.gitignore`. To use copies you already have, place them in `data/` under exactly these file names.

## Pipeline

1. **Split.** Stratified 50/50 split by cell type into a reference half and a mixture half (1,319 cells each). No cell is in both halves; a test enforces this.
2. **Marker genes.** Top 50 genes per type by Wilcoxon test on log-normalised counts of the reference half only. Union: 295 genes.
3. **Reference $X$.** Mean raw count per cell, per marker gene and cell type, from the reference half.
4. **Pseudo-bulk.** 200 mixtures: $c \sim \mathrm{Dirichlet}(\mathbf{1})$, 1,000 cells drawn from the mixture half in those proportions (with replacement), counts summed and divided by 1,000. Ground truth = realised cell fractions.
5. **Noise.** Mean-preserving log-normal noise, $y_g \leftarrow y_g\, e^{\sigma z_g - \sigma^2/2}$.

Because $X$ is per cell and $y$ is divided by the number of cells, $y \approx Xc$ holds in cell fractions, not mRNA fractions.

## Methods

*TBD.*

## Results

*TBD.*

## References

1. Görtler F. et al. *Adaptive digital tissue deconvolution.* Bioinformatics 40 (Suppl. 1), ISMB 2024. [PMC11256946](https://pmc.ncbi.nlm.nih.gov/articles/PMC11256946)
2. Görtler F., Solbrig S., Wettig T., Oefner P. J., Spang R., Altenbuchinger M. *Loss-function learning for digital tissue deconvolution.* Journal of Computational Biology 27(3), 2020. [arXiv:1801.08447](https://arxiv.org/abs/1801.08447), [PubMed 31995401](https://pubmed.ncbi.nlm.nih.gov/31995401/)
3. *DeconomiX* (Python implementation of DTD/ADTD). [deconomix.bioinf.med.uni-goettingen.de](https://deconomix.bioinf.med.uni-goettingen.de/)
4. 10x Genomics, *3k PBMCs from a Healthy Donor*, via `scanpy.datasets`.

## License

MIT