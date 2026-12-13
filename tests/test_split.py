import pytest
 
from conftest import make_adata
from deconbench.data import split_cells

# Test file drafted by Claude.
 
def test_halves_are_disjoint_and_complete():
    adata = make_adata()
    ref, mix = split_cells(adata, seed=1)
    assert set(ref.obs_names).isdisjoint(mix.obs_names)
    assert set(ref.obs_names) | set(mix.obs_names) == set(adata.obs_names)
 
 
def test_every_type_in_both_halves():
    ref, mix = split_cells(make_adata(), seed=1)
    assert set(ref.obs["cell_type"]) == set(mix.obs["cell_type"]) == {"A", "B", "C"}
 
 
def test_split_is_stratified():
    ref, _ = split_cells(make_adata(), ref_fraction=0.5, seed=1)
    counts = ref.obs["cell_type"].value_counts()
    assert counts["A"] == 20
    assert counts["B"] in (12, 13)
 
 
def test_same_seed_same_split():
    adata = make_adata()
    a, _ = split_cells(adata, seed=7)
    b, _ = split_cells(adata, seed=7)
    assert list(a.obs_names) == list(b.obs_names)
 
 
def test_type_with_one_cell_is_rejected():
    with pytest.raises(ValueError):
        split_cells(make_adata({"A": 10, "B": 1}))
 