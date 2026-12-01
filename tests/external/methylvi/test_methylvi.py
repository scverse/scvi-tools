import pytest
from mudata import MuData

from scvi.data import synthetic_iid
from scvi.external import METHYLVI


@pytest.mark.parametrize("dispersion", ["region", "region-cell"])
def test_methylvi_dispersion(dispersion: str):
    adata1 = synthetic_iid()
    adata1.layers["mc"] = adata1.X
    adata1.layers["cov"] = adata1.layers["mc"] + 10

    adata2 = synthetic_iid()
    adata2.layers["mc"] = adata2.X
    adata2.layers["cov"] = adata2.layers["mc"] + 10

    mdata = MuData({"mod1": adata1, "mod2": adata2})

    METHYLVI.setup_mudata(
        mdata,
        mc_layer="mc",
        cov_layer="cov",
        methylation_contexts=["mod1", "mod2"],
        batch_key="batch",
        modalities={"batch_key": "mod1"},
    )
    vae = METHYLVI(mdata, dispersion=dispersion)
    vae.train(1)


def test_methylvi():
    adata1 = synthetic_iid()
    adata1.layers["mc"] = adata1.X
    adata1.layers["cov"] = adata1.layers["mc"] + 10

    adata2 = synthetic_iid()
    adata2.layers["mc"] = adata2.X
    adata2.layers["cov"] = adata2.layers["mc"] + 10

    mdata = MuData({"mod1": adata1, "mod2": adata2})

    METHYLVI.setup_mudata(
        mdata,
        mc_layer="mc",
        cov_layer="cov",
        methylation_contexts=["mod1", "mod2"],
        batch_key="batch",
        modalities={"batch_key": "mod1"},
    )
    vae = METHYLVI(
        mdata,
    )
    vae.train(3)
    vae.get_elbo(indices=vae.validation_indices)
    vae.get_normalized_methylation()  # Retrieve methylation for all contexts
    vae.get_normalized_methylation(context="mod1")  # Retrieve for specific context
    with pytest.raises(ValueError):  # Should fail when invalid context selected
        vae.get_normalized_methylation(context="mod3")
    vae.get_latent_representation()
    vae.differential_methylation(groupby="mod1:labels", group1="label_1")
    vae.differential_methylation(groupby="mod1:labels", group1="label_1", two_sided=False)


def test_methylvi_importance_weighting_kwargs_warn():
    import warnings

    import numpy as np
    import torch

    adata1 = synthetic_iid()
    adata1.layers["mc"] = adata1.X
    adata1.layers["cov"] = adata1.layers["mc"] + 10
    adata2 = synthetic_iid()
    adata2.layers["mc"] = adata2.X
    adata2.layers["cov"] = adata2.layers["mc"] + 10
    mdata = MuData({"mod1": adata1, "mod2": adata2})
    METHYLVI.setup_mudata(
        mdata,
        mc_layer="mc",
        cov_layer="cov",
        methylation_contexts=["mod1", "mod2"],
        batch_key="batch",
        modalities={"batch_key": "mod1"},
    )
    vae = METHYLVI(mdata)
    vae.train(1)

    with warnings.catch_warnings():
        warnings.simplefilter("error", FutureWarning)
        torch.manual_seed(0)
        expected = vae.get_normalized_methylation(context="mod1", return_numpy=True)
        # the differential methylation interface must not warn
        vae.get_specific_normalized_methylation(
            context="mod1", transform_batch="batch_0", weights="uniform"
        )
    torch.manual_seed(0)
    with pytest.warns(FutureWarning, match="importance_weighting_kwargs"):
        result = vae.get_normalized_methylation(context="mod1", return_numpy=True, truncation=True)
    np.testing.assert_allclose(result, expected)
    with pytest.warns(FutureWarning, match="importance_weighting_kwargs"):
        vae.get_specific_normalized_methylation(context="mod1", truncation=True)
