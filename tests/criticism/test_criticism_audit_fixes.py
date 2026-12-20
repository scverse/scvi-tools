"""Regression tests for the criticism part of the inference performance audit."""

from __future__ import annotations

import numpy as np
import pytest

from scvi.criticism import PosteriorPredictiveCheck as PPC
from scvi.criticism._constants import DATA_VAR_RAW
from scvi.data import synthetic_iid
from scvi.model import SCVI


@pytest.fixture(scope="module")
def scvi_model():
    adata = synthetic_iid(n_genes=12)
    SCVI.setup_anndata(adata, batch_key="batch", labels_key="labels")
    model = SCVI(adata, n_latent=5)
    model.train(1)
    return model


def _make_dense(dataset):
    from sparse import SparseArray

    return dataset.map(lambda x: x.data.todense() if isinstance(x.data, SparseArray) else x)


def _legacy_cv(samples_dataset, dim):
    """Implementation of ``coefficient_of_variation`` before the audit (generic reductions)."""
    mean = samples_dataset.mean(dim=dim, skipna=False)
    squared = samples_dataset**2
    std = (squared.mean(dim=dim, skipna=False) - mean**2) ** 0.5
    cv = _make_dense(std / mean)
    cv_mean = cv.mean(dim="samples", skipna=True)
    cv_mean[DATA_VAR_RAW].data = np.nan_to_num(cv_mean[DATA_VAR_RAW].data)
    return cv_mean.to_dataframe()


def _legacy_zero_fraction(samples_dataset):
    mean = (samples_dataset != 0).mean(dim="cells", skipna=False).mean(dim="samples", skipna=False)
    return _make_dense(mean).to_dataframe()


@pytest.fixture(scope="module")
def trained_by_format():
    """One trained model per sparse format, shared by the parametrized tests."""
    cache = {}

    def get(sparse_format):
        if sparse_format not in cache:
            adata = synthetic_iid(n_genes=14, sparse_format=sparse_format)
            SCVI.setup_anndata(adata, batch_key="batch")
            model = SCVI(adata, n_latent=5)
            model.train(1)
            cache[sparse_format] = model
        return cache[sparse_format]

    return get


@pytest.mark.parametrize("sparse_format", [None, "csr_matrix"])
@pytest.mark.parametrize("n_samples", [2, 5])
def test_ppc_metrics_match_legacy_reductions(sparse_format, n_samples, trained_by_format):
    model = trained_by_format(sparse_format)
    ppc = PPC(model.adata, {"m1": model, "m2": model}, n_samples=n_samples, indices=np.arange(150))
    assert not ppc.is_float_data

    for dim, key in (("cells", "cv_gene"), ("features", "cv_cell")):
        expected = _legacy_cv(ppc.samples_dataset, dim)
        ppc.coefficient_of_variation(dim)
        result = ppc.metrics[key]
        assert result.columns.tolist() == expected.columns.tolist()
        assert result.index.equals(expected.index)
        assert result.dtypes.tolist() == expected.dtypes.tolist()
        # the legacy reductions are done in float32 for the samples, hence the tolerance
        np.testing.assert_allclose(
            result.to_numpy(dtype=float), expected.to_numpy(dtype=float), rtol=2e-4, atol=1e-6
        )
        np.testing.assert_allclose(
            result[DATA_VAR_RAW].to_numpy(), expected[DATA_VAR_RAW].to_numpy(), rtol=1e-10
        )

    expected = _legacy_zero_fraction(ppc.samples_dataset)
    ppc.zero_fraction()
    result = ppc.metrics["zero_fraction"]
    assert result.columns.tolist() == expected.columns.tolist()
    assert result.index.equals(expected.index)
    assert result.dtypes.tolist() == expected.dtypes.tolist()
    np.testing.assert_allclose(result.to_numpy(), expected.to_numpy(), rtol=1e-12)


def test_ppc_batch_size_argument(scvi_model):
    from scvi import settings

    ppc = PPC(scvi_model.adata, {"m": scvi_model}, n_samples=2)
    assert ppc.batch_size == settings.batch_size
    ppc = PPC(scvi_model.adata, {"m": scvi_model}, n_samples=2, batch_size=64)
    assert ppc.batch_size == 64
    assert ppc.samples_dataset["m"].shape == (scvi_model.adata.n_obs, scvi_model.adata.n_vars, 2)
