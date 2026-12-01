"""Regression tests for the criticism part of the inference performance audit."""

from __future__ import annotations

import numpy as np
import pandas as pd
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


def test_ppc_calibration_arbitrary_model_names(scvi_model):
    """``calibration_error`` must not assume a model called ``model1``."""
    ppc = PPC(scvi_model.adata, {"a": scvi_model, "b": scvi_model}, n_samples=4)
    ppc.calibration_error()
    df = ppc.metrics["calibration"]
    assert isinstance(df, pd.DataFrame)
    assert df.columns.tolist() == ["a", "b"]
    assert np.isfinite(df.to_numpy().astype(float)).all()


def test_ppc_cv_does_not_modify_samples(scvi_model):
    """``coefficient_of_variation`` must leave the stored samples untouched."""
    ppc = PPC(scvi_model.adata, {"m": scvi_model}, n_samples=3)
    before = {
        k: (v.data.dtype, np.asarray(v.data.todense()).copy())
        for k, v in ppc.samples_dataset.data_vars.items()
    }
    ppc.coefficient_of_variation("cells")
    ppc.coefficient_of_variation("features")
    for k, v in ppc.samples_dataset.data_vars.items():
        dtype, dense = before[k]
        assert v.data.dtype == dtype, k
        np.testing.assert_array_equal(np.asarray(v.data.todense()), dense)
    assert DATA_VAR_RAW in before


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


@pytest.mark.parametrize("sparse_format", [None, "csr_matrix"])
@pytest.mark.parametrize("n_samples", [2, 5])
def test_ppc_metrics_match_legacy_reductions(sparse_format, n_samples):
    adata = synthetic_iid(n_genes=14, sparse_format=sparse_format)
    SCVI.setup_anndata(adata, batch_key="batch")
    model = SCVI(adata, n_latent=5)
    model.train(1)
    ppc = PPC(adata, {"m1": model, "m2": model}, n_samples=n_samples, indices=np.arange(150))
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
