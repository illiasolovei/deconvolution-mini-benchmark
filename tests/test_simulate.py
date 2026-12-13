import numpy as np

from deconbench.simulate import add_noise, build_reference, simulate_mixtures

# Test file drafted by Claude 

def test_reference_is_mean_count_per_type(adata):
    genes = list(adata.var_names[:5])
    X = build_reference(adata, genes)
    assert X.shape == (5, 3)
    a_cells = adata[adata.obs["cell_type"] == "A", genes].X.toarray()
    np.testing.assert_allclose(X["A"].to_numpy(), a_cells.mean(axis=0))


def test_mixtures_shapes_and_proportions(adata):
    genes = list(adata.var_names)
    Y, C = simulate_mixtures(adata, genes, n_mixtures=30, n_cells=200, seed=1)
    assert Y.shape == (len(genes), 30)
    assert C.shape == (3, 30)
    np.testing.assert_allclose(C.sum(axis=0), 1.0)
    assert (C.to_numpy() >= 0).all()


def test_noiseless_mixture_matches_reference_on_average(adata):
    # With many cells, y should be close to X c (the model the methods assume).
    genes = list(adata.var_names)
    X = build_reference(adata, genes)
    Y, C = simulate_mixtures(adata, genes, n_mixtures=5, n_cells=20000, seed=2)
    pred = X.to_numpy() @ C.to_numpy()
    np.testing.assert_allclose(Y.to_numpy(), pred, rtol=0.1, atol=0.05)


def test_same_seed_same_mixtures(adata):
    genes = list(adata.var_names)
    Y1, _ = simulate_mixtures(adata, genes, n_mixtures=5, seed=3)
    Y2, _ = simulate_mixtures(adata, genes, n_mixtures=5, seed=3)
    np.testing.assert_array_equal(Y1.to_numpy(), Y2.to_numpy())


def test_noise_zero_is_identity_and_noise_is_unbiased(adata):
    genes = list(adata.var_names)
    Y, _ = simulate_mixtures(adata, genes, n_mixtures=200, seed=4)
    np.testing.assert_array_equal(add_noise(Y, 0.0).to_numpy(), Y.to_numpy())
    ratio = add_noise(Y, 0.5, seed=5).to_numpy() / Y.to_numpy()
    assert abs(np.nanmean(ratio) - 1.0) < 0.02
