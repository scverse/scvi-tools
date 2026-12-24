import importlib
import json
import os
import tempfile
from dataclasses import asdict

import anndata
import numpy as np
import pytest

import scvi
from scvi.criticism import create_criticism_report
from scvi.data import synthetic_iid

pytest.importorskip("huggingface_hub")
from huggingface_hub import ModelCard

from scvi.hub import HubMetadata, HubModel, HubModelCardHelper
from scvi.hub._constants import _SCVI_HUB


def prep_model() -> scvi.model.SCVI:
    adata = scvi.data.synthetic_iid()
    scvi.model.SCVI.setup_anndata(adata)
    model = scvi.model.SCVI(adata)
    model.train(1)
    return model


def prep_scvi_hub_model(save_path: str) -> HubModel:
    model = prep_model()
    model_path = os.path.join(save_path, "test_scvi")
    model.save(model_path, save_anndata=True, overwrite=True)
    create_criticism_report(model, save_folder=model_path, n_samples=2)

    metadata = HubMetadata.from_dir(
        model_path, anndata_version=importlib.metadata.version("anndata")
    )
    desc = "scVI model trained on synthetic IID data and uploaded with the full training data."
    card = HubModelCardHelper.from_dir(
        model_path,
        license_info="cc-by-4.0",
        anndata_version=importlib.metadata.version("anndata"),
        data_modalities=["rna"],
        data_is_annotated=False,
        description=desc,
    )
    return HubModel(model_path, metadata=metadata, model_card=card)


def prep_scvi_no_anndata_hub_model(save_path: str) -> HubModel:
    model = prep_model()
    model_path = os.path.join(save_path, "test_scvi_no_anndata")
    model.save(model_path, save_anndata=False, overwrite=True)

    metadata = HubMetadata.from_dir(
        model_path, anndata_version=importlib.metadata.version("anndata")
    )
    card = HubModelCardHelper.from_dir(
        model_path,
        license_info="cc-by-4.0",
        anndata_version=importlib.metadata.version("anndata"),
        data_modalities=["rna"],
        data_is_annotated=False,
        description="scVI model trained on synthetic IID data and uploaded with no data.",
    )
    return HubModel(model_path, metadata=metadata, model_card=card)


def prep_scvi_minified_hub_model(save_path: str) -> HubModel:
    model = prep_model()
    model_path = os.path.join(save_path, "test_scvi_minified")
    model.save(model_path, save_anndata=False, overwrite=True)

    qzm, qzv = model.get_latent_representation(return_dist=True, give_mean=False)
    model.adata.obsm["X_latent_qzm"] = qzm
    model.adata.obsm["X_latent_qzv"] = qzv
    model.minify_adata()
    model_path = os.path.join(save_path, "test_scvi_minified")
    model.save(model_path, save_anndata=True, overwrite=True)

    metadata = HubMetadata.from_dir(
        model_path, anndata_version=importlib.metadata.version("anndata")
    )
    desc = "scVI model trained on synthetic IID data and uploaded with the minified data."
    card = HubModelCardHelper.from_dir(
        model_path,
        license_info="cc-by-4.0",
        anndata_version=importlib.metadata.version("anndata"),
        data_modalities=["rna"],
        data_is_annotated=False,
        description=desc,
    )
    return HubModel(model_path, metadata=metadata, model_card=card)


def test_hub_model_init(request, save_path):
    model = prep_model()
    test_save_path = os.path.join(save_path, request.node.name)
    model.save(test_save_path, overwrite=True, save_anndata=True)

    # remove any leftover metadata/model card files from previous runs
    for fname in [_SCVI_HUB.METADATA_FILE_NAME, _SCVI_HUB.MODEL_CARD_FILE_NAME]:
        fpath = os.path.join(test_save_path, fname)
        if os.path.isfile(fpath):
            os.remove(fpath)

    # no metadata, no model card
    with pytest.raises(ValueError) as e:
        HubModel(test_save_path)
    assert str(e.value) == "No metadata found"

    # metadata, no model card
    hm = HubMetadata(scvi.__version__, anndata.__version__, "SCVI")
    with pytest.raises(ValueError) as e:
        HubModel(test_save_path, metadata=hm)
    assert str(e.value) == "No model card found"

    # model card, no metadata
    hmch = HubModelCardHelper.from_dir(
        test_save_path,
        license_info="cc-by-4.0",
        anndata_version=anndata.__version__,
        model_parent_module="other_module",
    )
    with pytest.raises(ValueError) as e:
        HubModel(test_save_path, model_card=hmch.model_card)
    assert str(e.value) == "No metadata found"

    # successful inits
    hmo = HubModel(test_save_path, metadata=hm, model_card=hmch.model_card)
    assert hmo.metadata is hm
    assert hmo.model_card is hmch.model_card

    hmo = HubModel(test_save_path, metadata=hm, model_card=hmch)
    assert hmo.metadata is hm
    assert hmo.model_card is hmch.model_card

    hmch.model_card.save(os.path.join(test_save_path, _SCVI_HUB.MODEL_CARD_FILE_NAME))
    with open(os.path.join(test_save_path, _SCVI_HUB.METADATA_FILE_NAME), "w") as fp:
        json.dump(asdict(hm), fp, indent=4)
    hmo = HubModel(test_save_path)
    assert hmo.metadata == hm
    assert hmo.model_card.content == hmch.model_card.content

    assert hmo._local_dir == test_save_path
    assert hmo._model is None
    assert hmo._adata is None
    assert hmo._large_training_adata is None


def test_hub_model_load(request, save_path):
    model = prep_model()
    test_save_path = os.path.join(save_path, request.node.name)
    model.save(test_save_path, overwrite=True, save_anndata=True)

    hm = HubMetadata(scvi.__version__, anndata.__version__, "SCVI")
    hmch = HubModelCardHelper.from_dir(
        test_save_path,
        license_info="cc-by-4.0",
        anndata_version=anndata.__version__,
        model_parent_module="other_module",
    )

    hmo = HubModel(test_save_path, metadata=hm, model_card=hmch.model_card)
    assert isinstance(hmo.model, scvi.model.SCVI)
    assert isinstance(hmo.model.module, scvi.module.VAE)
    assert np.array_equal(hmo.adata.X, model.adata.X)
    assert hmo.adata.obs.equals(model.adata.obs)
    assert hmo.adata.var.equals(model.adata.var)
    assert hmo.large_training_adata is None

    # with a custom adata
    test_save_path = os.path.join(save_path, request.node.name + "_2")
    model.save(test_save_path, overwrite=True)
    hmo = HubModel(test_save_path, metadata=hm, model_card=hmch.model_card)
    adata2 = scvi.data.synthetic_iid()
    hmo.load_model(adata=adata2)
    assert isinstance(hmo.model, scvi.model.SCVI)
    assert isinstance(hmo.model.module, scvi.module.VAE)
    assert np.array_equal(hmo.model.adata.X, adata2.X)
    assert hmo.adata is None
    assert hmo.large_training_adata is None

    # no adata
    hmo = HubModel(test_save_path, metadata=hm, model_card=hmch.model_card)
    with pytest.raises(ValueError):
        print(hmo.model)


def test_hub_model_load_external_model(request, save_path):
    """Models in scvi.external load, also when the metadata records scvi.model as parent."""
    adata = synthetic_iid()
    scvi.external.POISSONVI.setup_anndata(adata, batch_key="batch")
    model = scvi.external.POISSONVI(adata)
    model.train(1)
    test_save_path = os.path.join(save_path, request.node.name)
    model.save(test_save_path, overwrite=True, save_anndata=True)

    # the parent module is inferred from the model class
    hm = HubMetadata.from_dir(test_save_path, anndata_version=anndata.__version__)
    assert hm.model_parent_module == "scvi.external"
    # HubModelCardHelper has no model-card template for POISSONVI, so use a plain card
    model_card = ModelCard("test model card")
    hmo = HubModel(test_save_path, metadata=hm, model_card=model_card)
    assert isinstance(hmo.model, scvi.external.POISSONVI)

    # metadata of models uploaded before the parent module was inferred
    hm_old = HubMetadata(scvi.__version__, anndata.__version__, "POISSONVI")
    assert hm_old.model_parent_module == _SCVI_HUB.DEFAULT_PARENT_MODULE
    hmo = HubModel(test_save_path, metadata=hm_old, model_card=model_card)
    assert isinstance(hmo.model, scvi.external.POISSONVI)

    # an unknown class raises a clear error
    hm_bad = HubMetadata(scvi.__version__, anndata.__version__, "NotAModel")
    hmo = HubModel(test_save_path, metadata=hm_bad, model_card=model_card)
    with pytest.raises(ValueError, match="NotAModel not found"):
        print(hmo.model)

    # a custom parent module never falls back to a same-named built-in model class
    hm_custom = HubMetadata(
        scvi.__version__,
        anndata.__version__,
        "POISSONVI",
        model_parent_module="not_a_real_package.models",
    )
    hmo = HubModel(test_save_path, metadata=hm_custom, model_card=model_card)
    with pytest.raises(ModuleNotFoundError):
        print(hmo.model)
    hm_custom = HubMetadata(
        scvi.__version__, anndata.__version__, "POISSONVI", model_parent_module="scvi.hub"
    )
    hmo = HubModel(test_save_path, metadata=hm_custom, model_card=model_card)
    with pytest.raises(AttributeError):
        print(hmo.model)


@pytest.mark.parametrize("save_anndata", [True, False])
def test_hub_model_save(save_anndata: bool, save_path: str):
    model = prep_model()
    model_path = os.path.join(save_path, "model_save")
    model.save(model_path, save_anndata=save_anndata, overwrite=True)

    metadata = HubMetadata.from_dir(model_path, anndata_version=anndata.__version__)
    card = HubModelCardHelper.from_dir(
        model_path,
        license_info="cc-by-4.0",
        anndata_version=anndata.__version__,
        data_modalities=["rna"],
        data_is_annotated=False,
    )
    hub_model = HubModel(model_path, metadata=metadata, model_card=card)
    hub_model.save(overwrite=True)

    card_path = os.path.join(model_path, _SCVI_HUB.MODEL_CARD_FILE_NAME)
    assert os.path.exists(card_path)
    assert os.path.isfile(card_path)
    metadata_path = os.path.join(model_path, _SCVI_HUB.METADATA_FILE_NAME)
    assert os.path.exists(metadata_path)
    assert os.path.isfile(metadata_path)

    with pytest.raises(FileExistsError):
        hub_model.save(overwrite=False)

    hub_model.save(overwrite=True)


@pytest.mark.private  # ~50s in CI: the criticism report JIT-compiles umap/sparse/scanpy
def test_prep_scvi_hub_model(save_path: str) -> HubModel:
    prep_scvi_hub_model(save_path)


def test_hub_model_read_mudata(save_path: str, monkeypatch):
    import mudata
    import mudata._core.io as mudata_io

    hub_model = prep_scvi_no_anndata_hub_model(save_path)
    hub_model.read_mudata()
    assert hub_model._adata is None

    # mudata < 0.4 passes anndata >= 0.13's ``layers[None]`` (backing X) to write_elem;
    # drop it, as scvi.autotune._experiment._write_mudata_compat does
    write_elem = mudata_io.write_elem

    def write_elem_without_none_layer(store, k, elem, **kwargs):
        if k == "layers" and isinstance(elem, dict) and None in elem:
            elem = {key: val for key, val in elem.items() if key is not None}
        return write_elem(store, k, elem, **kwargs)

    monkeypatch.setattr(mudata_io, "write_elem", write_elem_without_none_layer)
    mdata = mudata.MuData({"rna": synthetic_iid()})
    mdata.write_h5mu(hub_model._mudata_path)
    monkeypatch.undo()
    hub_model.read_mudata()
    assert isinstance(hub_model._adata, mudata.MuData)
    assert hub_model._adata.mod_names == ["rna"]


@pytest.mark.private
def test_hub_model_large_training_adata(request, save_path):
    training_data_url = "https://huggingface.co/datasets/scvi-tools/DATASET-FOR-UNIT-TESTING-1/resolve/main/adata.h5ad"
    model = prep_model()
    test_save_path = os.path.join(save_path, request.node.name)
    model.save(test_save_path, overwrite=True)

    hm = HubMetadata(
        scvi.__version__,
        importlib.metadata.version("anndata"),
        "SCVI",
        training_data_url=training_data_url,
    )
    hmch = HubModelCardHelper.from_dir(
        test_save_path,
        license_info="cc-by-4.0",
        anndata_version=importlib.metadata.version("anndata"),
        model_parent_module="other_module",
    )

    hmo = HubModel(test_save_path, metadata=hm, model_card=hmch.model_card)
    assert isinstance(hmo.model, scvi.model.SCVI)
    assert isinstance(hmo.model.module, scvi.module.VAE)
    assert hmo.large_training_adata is hmo.model.adata
    assert hmo.adata is None


@pytest.mark.private
def test_hub_model_create_repo_hf(save_path: str):
    from huggingface_hub import delete_repo, repo_exists

    if repo_exists("scvi-tools/test-scvi-create"):
        delete_repo("scvi-tools/test-scvi-create", token=os.environ.get("HF_API_TOKEN", None))

    hub_model = prep_scvi_hub_model(save_path)
    hub_model.push_to_huggingface_hub(
        "scvi-tools/test-scvi-create",
        os.environ.get("HF_API_TOKEN", None),
        collection_name="test",
        repo_create=True,
    )
    delete_repo("scvi-tools/test-scvi-create", token=os.environ.get("HF_API_TOKEN", None))


@pytest.mark.private
def test_hub_model_push_to_hf(save_path: str):
    hub_model = prep_scvi_hub_model(save_path)
    hub_model.push_to_huggingface_hub(
        "scvi-tools/test-scvi",
        os.environ.get("HF_API_TOKEN", None),
        repo_create=False,
        collection_name="test",
    )

    hub_model = prep_scvi_no_anndata_hub_model(save_path)
    hub_model.push_to_huggingface_hub(
        "scvi-tools/test-scvi-no-anndata",
        os.environ.get("HF_API_TOKEN", None),
        repo_create=False,
        push_anndata=False,
        collection_name="test",
    )

    hub_model = prep_scvi_minified_hub_model(save_path)
    hub_model.push_to_huggingface_hub(
        "scvi-tools/test-scvi-minified",
        os.environ.get("HF_API_TOKEN", None),
        repo_create=False,
        collection_name="test",
    )


@pytest.mark.private
def test_hub_model_pull_from_hf():
    hub_model = HubModel.pull_from_huggingface_hub(repo_name="scvi-tools/test-scvi")
    assert hub_model.model is not None
    assert hub_model.adata is not None

    hub_model = HubModel.pull_from_huggingface_hub(repo_name="scvi-tools/test-scvi-minified")
    assert hub_model.model is not None
    assert hub_model.adata is not None

    hub_model = HubModel.pull_from_huggingface_hub(repo_name="scvi-tools/test-scvi-no-anndata")
    with pytest.raises(FileNotFoundError):
        _ = hub_model.model

    adata = synthetic_iid()
    hub_model.load_model(adata=adata)
    assert hub_model.model is not None
    assert hub_model.adata is None


@pytest.mark.private
def test_hub_model_pull_from_hf_train_make_query(save_path):
    save_dir = tempfile.TemporaryDirectory()
    model_path = os.path.join(save_path, "test_scvi")
    hub_model = HubModel.pull_from_huggingface_hub(
        repo_name="scvi-tools/test-scvi", cache_dir=save_dir.name
    )
    assert hub_model.model is not None
    assert hub_model.adata is not None

    adata_orig = hub_model.adata
    model_orig = hub_model.model
    model_orig.save(model_path, save_anndata=True, overwrite=True)

    model_orig.get_latent_representation()

    adata = synthetic_iid()
    hub_model.load_model(adata=adata)

    surgery_epochs = 1
    train_kwargs_surgery = {
        "early_stopping": True,
        "early_stopping_monitor": "elbo_train",
        "early_stopping_patience": 10,
        "early_stopping_min_delta": 0.001,
        "plan_kwargs": {"weight_decay": 0.0},
    }

    model_orig.train(max_epochs=surgery_epochs, **train_kwargs_surgery)

    # Prepare query
    scvi.model.SCVI.prepare_query_anndata(adata_orig, model_path)
    query_model = scvi.model.SCVI.load_query_data(adata_orig, model_path)
    query_model.train(max_epochs=surgery_epochs, **train_kwargs_surgery)

    # Prepare query
    scvi.model.SCVI.prepare_query_anndata(adata, model_orig)
    model = scvi.model.SCVI.load_query_data(adata, model_orig)
    model.train(max_epochs=surgery_epochs, **train_kwargs_surgery)


@pytest.mark.private
def test_hub_model_push_to_s3(save_path: str):
    hub_model = prep_scvi_hub_model(save_path)
    hub_model.push_to_s3("scvi-tools-wis", "tests/hub/test-scvi")

    hub_model = prep_scvi_no_anndata_hub_model(save_path)
    with pytest.raises(ValueError):
        hub_model.push_to_s3("scvi-tools-wis", "tests/hub/test-scvi-no-anndata", push_anndata=True)
    hub_model.push_to_s3("scvi-tools-wis", "tests/hub/test-scvi-no-anndata", push_anndata=False)

    hub_model = prep_scvi_minified_hub_model(save_path)
    hub_model.push_to_s3("scvi-tools-wis", "tests/hub/test-scvi-minified")


@pytest.mark.private
def test_hub_model_pull_from_s3():
    from botocore.exceptions import ClientError

    hub_model = HubModel.pull_from_s3(
        "scvi-tools-wis",
        "tests/hub/test-scvi",
    )
    assert hub_model.model is not None
    assert hub_model.adata is not None

    hub_model = HubModel.pull_from_s3("scvi-tools-wis", "tests/hub/test-scvi-minified")
    assert hub_model.model is not None
    assert hub_model.adata is not None

    with pytest.raises(ClientError):
        hub_model = HubModel.pull_from_s3("scvi-tools-wis", "tests/hub/test-scvi-no-anndata")

    hub_model = HubModel.pull_from_s3(
        "scvi-tools-wis",
        "tests/hub/test-scvi-no-anndata",
        pull_anndata=False,
    )
    with pytest.raises(ValueError):
        _ = hub_model.model

    adata = synthetic_iid()
    hub_model.load_model(adata=adata)
    assert hub_model.model is not None
    assert hub_model.adata is None
