"""CytoVI preprocessing without AnnData copies must give the same results as before."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scvi.external import cytovi
from scvi.external.cytovi._preprocessing import merge_batches
from scvi.external.cytovi._utils import apply_scaling


def _adata(n_obs=600, n_vars=12, n_batches=4, seed=0):
    rng = np.random.default_rng(seed)
    adata = ad.AnnData(np.zeros((n_obs, n_vars), dtype=np.float32))
    adata.var_names = [f"marker_{i}" for i in range(n_vars)]
    adata.obs_names = [f"cell_{i}" for i in range(n_obs)]
    adata.layers["transformed"] = rng.gamma(2.0, 1.0, size=(n_obs, n_vars)).astype(np.float32)
    batches = rng.integers(0, n_batches, n_obs).astype(str)
    adata.obs["batch"] = pd.Categorical(batches)
    adata.obs["other"] = rng.normal(size=n_obs)
    return adata


def _old_scale(adata, method, quantile, clip_quantile, feat_eps=1e-6):
    """Previous implementation of ``scale(..., batch_key=...)``."""
    feature_range = (0.0 + feat_eps, 1.0 - feat_eps)
    adata_list = []
    idx = adata.obs_names
    for batch in adata.obs["batch"].unique():
        adata_batch = adata[adata.obs["batch"] == batch].copy()
        scaled_data, _ = apply_scaling(
            adata_batch.layers["transformed"].copy(),
            method,
            feature_range,
            quantile,
            clip_quantile,
        )
        adata_batch.layers["scaled"] = scaled_data
        adata_list.append(adata_batch)
    adata_temp = ad.concat(adata_list, join="outer")
    adata_temp = adata_temp[idx].copy()
    return adata_temp.layers["scaled"].copy()


@pytest.mark.parametrize(
    ("method", "clip_quantile"),
    [
        ("minmax", False),
        ("standard", False),
        ("quantile_minmax", False),
        ("quantile_minmax", True),
    ],
)
def test_scale_with_batch_key_matches_previous(method, clip_quantile):
    adata = _adata()
    expected = _old_scale(adata, method, quantile=0.99, clip_quantile=clip_quantile)
    cytovi.scale(
        adata, method=method, quantile=0.99, clip_quantile=clip_quantile, batch_key="batch"
    )
    result = adata.layers["scaled"]
    assert result.dtype == expected.dtype
    assert result.shape == expected.shape
    np.testing.assert_array_equal(result, expected)
    # input layer untouched
    assert "transformed" in adata.layers


def test_scale_without_batch_key_matches_apply_scaling():
    adata = _adata()
    original = adata.layers["transformed"].copy()
    expected, _ = apply_scaling(original.copy(), "minmax", (1e-6, 1 - 1e-6))
    cytovi.scale(adata)
    np.testing.assert_array_equal(adata.layers["scaled"], expected)
    np.testing.assert_array_equal(adata.layers["transformed"], original)


def test_mask_markers_matches_previous():
    adata = _adata(n_batches=3)
    adata.layers["scaled"] = adata.layers["transformed"].copy()
    markers = ["marker_1", "marker_5"]

    # previous implementation (copies of every batch)
    adata_list = []
    for batch in adata.obs["batch"].cat.categories:
        adata_batch = adata[adata.obs["batch"] == batch].copy()
        if batch == "1":
            adata_batch = adata_batch[:, ~adata_batch.var_names.isin(markers)].copy()
        adata_list.append(adata_batch)
    expected = merge_batches(adata_list)[adata.obs_names].copy()

    result = cytovi.mask_markers(adata, markers, batch_key="batch", masked_batch="1")

    pd.testing.assert_frame_equal(result.obs, expected.obs)
    pd.testing.assert_frame_equal(result.var, expected.var)
    assert set(result.layers) == set(expected.layers)
    for key in expected.layers:
        np.testing.assert_array_equal(result.layers[key], expected.layers[key])
    np.testing.assert_array_equal(np.asarray(result.X), np.asarray(expected.X))
    # the input is not modified
    assert adata.n_vars == 12
    assert not np.isnan(adata.layers["scaled"]).any()
