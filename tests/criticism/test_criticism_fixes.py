"""Regression tests for PosteriorPredictiveCheck bug fixes."""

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


def test_ppc_de_summary_multiple_models():
    """``differential_expression`` summary must record every (group, model) pair without overwriting."""
    adata = synthetic_iid(n_genes=50)
    SCVI.setup_anndata(adata, batch_key="batch", labels_key="labels")
    model = SCVI(adata, n_latent=5)
    model.train(1)

    ppc = PPC(adata, {"model_a": model, "model_b": model}, n_samples=2)
    ppc.differential_expression(de_groupby="labels", p_val_thresh=0.7)

    summary = ppc.metrics["diff_exp"]["summary"]
    expected_groups = list(adata.obs["labels"].astype("category").cat.categories)
    assert len(summary) == len(expected_groups) * 2
    assert not summary[["group", "model", "n_cells", "gene_f1", "lfc_mae"]].isna().any().any()
    assert set(zip(summary["group"], summary["model"], strict=True)) == {
        (g, m) for g in expected_groups for m in ("model_a", "model_b")
    }
