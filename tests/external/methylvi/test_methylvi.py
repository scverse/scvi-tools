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


def test_methylvi_transform_batch():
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
    vae.module.eval()
    batch = mdata["mod1"].obs["batch"].to_numpy()
    idx_0 = np.where(batch == "batch_0")[0]

    def norm(**kwargs):
        torch.manual_seed(0)
        return vae.get_normalized_methylation(context="mod1", return_numpy=True, **kwargs)

    observed = norm()
    # default and conditioning every cell on its own batch are the same thing
    np.testing.assert_allclose(
        norm(indices=idx_0, transform_batch="batch_0"), observed[idx_0], rtol=1e-5
    )
    # conditioning on another batch changes the decoded methylation
    transformed = norm(transform_batch="batch_1")
    assert not np.allclose(transformed[idx_0], observed[idx_0])
    np.testing.assert_allclose(
        transformed[batch == "batch_1"], observed[batch == "batch_1"], rtol=1e-5
    )
    # a list averages over the batches
    np.testing.assert_allclose(
        norm(transform_batch=["batch_0", "batch_1"]),
        (norm(transform_batch="batch_0") + transformed) / 2,
        rtol=1e-5,
    )
    # the differential methylation helper forwards transform_batch
    torch.manual_seed(0)
    specific = vae.get_specific_normalized_methylation(
        context="mod1", transform_batch="batch_1", return_numpy=True
    )
    np.testing.assert_allclose(specific, transformed, rtol=1e-5)


def test_methylvi_transform_batch_none_uses_observed_batch():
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
    vae.module.eval()

    def norm(transform_batch):
        torch.manual_seed(0)
        return vae.get_normalized_methylation(
            context="mod1", return_numpy=True, transform_batch=transform_batch
        )

    # a None entry decodes with the observed batch, whatever comes before it
    expected = (norm("batch_1") + norm(None)) / 2
    np.testing.assert_allclose(norm(["batch_1", None]), expected, rtol=1e-5)
    np.testing.assert_allclose(norm([None, "batch_1"]), expected, rtol=1e-5)
