from __future__ import annotations
 
import argparse
import sys
from pathlib import Path
 
import numpy as np
import pandas as pd
import yaml
 
sys.path.insert(0, str(Path(__file__).parent / "src"))
 
from deconbench.data import load_pbmc3k, split_cells
from deconbench.methods import estimate
from deconbench.metrics import error_correlation, per_type_metrics, relative_residual
from deconbench.plots import cd4_cd8_scatter, missing_type_heatmap, rmse_vs_noise
from deconbench.simulate import add_noise, build_reference, select_markers, simulate_mixtures
 
CD4, CD8 = "CD4 T cells", "CD8 T cells"
 
 
def main(config_path: str) -> None:
    cfg = yaml.safe_load(Path(config_path).read_text())
    seed = cfg["seed"]
    results, figures = Path(cfg["results_dir"]), Path(cfg["figures_dir"])
    results.mkdir(exist_ok=True)
    figures.mkdir(exist_ok=True)
 
    adata = load_pbmc3k(cfg["data_dir"])
    ref, mix = split_cells(adata, cfg["ref_fraction"], seed=seed)
    genes = select_markers(ref, cfg["n_markers_per_type"])
    X = build_reference(ref, genes)
    Y, C = simulate_mixtures(mix, genes, cfg["n_mixtures"], cfg["n_cells"],
                             cfg["dirichlet_alpha"], seed=seed + 1)
    print(f"{adata.n_obs} cells | reference {ref.n_obs} / mixtures {mix.n_obs} | {len(genes)} marker genes")
 
    kappa = pd.Series({
        "all types": np.linalg.cond(X.to_numpy()),
        f"without {CD8}": np.linalg.cond(X.drop(columns=CD8).to_numpy()),
        f"without {CD4}": np.linalg.cond(X.drop(columns=CD4).to_numpy()),
    }, name="condition_number")
    kappa.to_csv(results / "condition_numbers.csv")
    print(kappa.round(1).to_string())

    rows, estimates = [], {}
    for i, sigma in enumerate(cfg["sigmas"]):
        Yn = add_noise(Y, sigma, seed=seed + 100 + i)
        for method in cfg["methods"]:
            C_hat = estimate(Yn, X, method)
            estimates[(method, sigma)] = C_hat
            m = per_type_metrics(C_hat, C).assign(method=method, sigma=sigma)
            m["cd4_cd8_error_corr"] = error_correlation(C_hat, C, CD4, CD8)
            rows.append(m.rename_axis("cell_type").reset_index())
    s1 = pd.concat(rows, ignore_index=True)
    s1.to_csv(results / "s1_noise_sweep.csv", index=False)
 
    summary = s1.groupby(["sigma", "method"]).agg(
        mean_rmse=("rmse", "mean"), cd4_cd8_error_corr=("cd4_cd8_error_corr", "first"))
    summary.to_csv(results / "s1_summary.csv")
    print("\nS1 summary\n", summary.round(3).to_string())
 
    table = s1[s1["sigma"] == cfg["table_sigma"]].pivot(
        index="cell_type", columns="method", values="pearson_r")
    table.to_csv(results / f"s1_pearson_r_sigma{cfg['table_sigma']}.csv")
 
    rmse_vs_noise(s1, figures / "fig1_rmse_vs_noise.png")
    sig = cfg["scatter_sigma"]
    cd4_cd8_scatter(estimates[("nnls", sig)], C, f"NNLS, σ = {sig}",
                    figures / "fig2_cd4_cd8_tradeoff.png")

    Y2 = add_noise(Y, cfg["s2_sigma"], seed=seed + 200)
    s2_rows, heat = [], {}
    for method in cfg["methods"]:
        base = relative_residual(Y2, X, estimate(Y2, X, method))
        bias_rows = {}
        for dropped in X.columns:
            X_drop = X.drop(columns=dropped)
            C_hat = estimate(Y2, X_drop, method)
            bias = (C_hat - C.loc[X_drop.columns]).mean(axis=1)
            bias_rows[dropped] = bias.reindex(X.columns)
            s2_rows.append({
                "method": method,
                "dropped": dropped,
                "dropped_true_mean": float(C.loc[dropped].mean()),
                "most_inflated": bias.idxmax(),
                "most_inflated_bias": float(bias.max()),
                "residual_full": base,
                "residual_dropped": relative_residual(Y2, X_drop, C_hat),
            })
        heat[method] = pd.DataFrame(bias_rows).T
        heat[method].to_csv(results / f"s2_bias_{method}.csv")
    s2 = pd.DataFrame(s2_rows)
    s2.to_csv(results / "s2_missing_type.csv", index=False)
    print("\nS2 (nnls)\n", s2[s2["method"] == "nnls"].round(3).to_string(index=False))
 
    hm = cfg["s2_heatmap_method"]
    missing_type_heatmap(heat[hm], f"Where a missing type's share goes ({hm}, σ = {cfg['s2_sigma']})",
                         figures / "fig3_missing_type_bias.png")
    print(f"\nDone. Results in {results}/, figures in {figures}/")
 
 
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="configs/default.yaml")
    main(parser.parse_args().config)
 