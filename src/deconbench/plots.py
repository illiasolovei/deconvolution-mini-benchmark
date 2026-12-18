from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def rmse_vs_noise(s1: pd.DataFrame, path: Path) -> None:
    summary = s1.groupby(["method", "sigma"])["rmse"].mean().unstack("method")
    fig, ax = plt.subplots(figsize=(6, 4))
    for m in summary.columns:
        ax.plot(summary.index, summary[m] * 100, marker="o", label=m)
    ax.set_xlabel("noise level σ (log-normal, multiplicative)")
    ax.set_ylabel("mean RMSE over cell types (percentage points)")
    ax.set_title("Estimation error grows with noise")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def cd4_cd8_scatter(C_hat: pd.DataFrame, C: pd.DataFrame, title: str, path: Path,
                    a: str = "CD4 T cells", b: str = "CD8 T cells") -> None:
    err = (C_hat - C.loc[C_hat.index]) * 100
    r = np.corrcoef(err.loc[a], err.loc[b])[0, 1]
    lim = float(np.abs(err.loc[[a, b]].to_numpy()).max()) * 1.05
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.axhline(0, color="grey", lw=0.8)
    ax.axvline(0, color="grey", lw=0.8)
    ax.plot([-lim, lim], [lim, -lim], ls="--", color="grey", lw=0.8, label="pure trade-off")
    ax.scatter(err.loc[a], err.loc[b], s=10, alpha=0.6)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel(f"{a}: estimate − truth (points)")
    ax.set_ylabel(f"{b}: estimate − truth (points)")
    ax.set_title(f"{title}\nerror correlation r = {r:.2f}")
    ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def missing_type_heatmap(bias: pd.DataFrame, title: str, path: Path) -> None:
    vals = bias.to_numpy() * 100
    lim = np.nanmax(np.abs(vals))
    fig, ax = plt.subplots(figsize=(8, 6))
    im = ax.imshow(vals, cmap="RdBu_r", vmin=-lim, vmax=lim)
    ax.set_xticks(range(bias.shape[1]), bias.columns, rotation=45, ha="right")
    ax.set_yticks(range(bias.shape[0]), bias.index)
    for i in range(vals.shape[0]):
        for j in range(vals.shape[1]):
            if not np.isnan(vals[i, j]):
                ax.text(j, i, f"{vals[i, j]:+.1f}", ha="center", va="center", fontsize=7)
    ax.set_xlabel("estimated type")
    ax.set_ylabel("type missing from the reference")
    ax.set_title(title)
    fig.colorbar(im, ax=ax, label="mean bias (percentage points)")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
