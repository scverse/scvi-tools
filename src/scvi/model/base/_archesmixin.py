from __future__ import annotations

import inspect
import logging
import warnings
from copy import deepcopy
from typing import TYPE_CHECKING

import anndata
import numpy as np
import pandas as pd
import pyro
import torch
from anndata import AnnData
from mudata import MuData
from scipy.sparse import csr_matrix
from torch.distributions import transform_to

from scvi import REGISTRY_KEYS, settings
from scvi.data import _constants
from scvi.data._constants import _MODEL_NAME_KEY, _SETUP_ARGS_KEY, _SETUP_METHOD_NAME
from scvi.model._utils import parse_device_args
from scvi.model.base._save_load import (
    _initialize_model,
    _load_saved_files,
    _validate_var_names,
)
from scvi.nn import FCLayers
from scvi.utils._docstrings import devices_dsp

if TYPE_CHECKING:
    from lightning import LightningDataModule

    from scvi._types import AnnOrMuData

    from ._base_model import BaseModelClass

logger = logging.getLogger(__name__)

MIN_VAR_NAME_RATIO = 0.8


def _partial_freeze_embedding_hook_factory(freeze: int):
    """Freeze the first ``freeze`` rows of an embedding gradient."""

    def _partial_freeze_embedding_hook(grad: torch.Tensor) -> torch.Tensor:
        grad = grad.clone()
        grad[:freeze] = 0.0
        return grad

    return _partial_freeze_embedding_hook


class ArchesMixin:
    """Universal scArches implementation."""

    @classmethod
    @devices_dsp.dedent
    def load_query_data(
        cls,
        adata: AnnOrMuData = None,
        reference_model: str | BaseModelClass = None,
        registry: dict = None,
        inplace_subset_query_vars: bool = False,
        accelerator: str = "auto",
        device: int | str = "auto",
        unfrozen: bool = False,
        freeze_dropout: bool = False,
        freeze_expression: bool = True,
        freeze_decoder_first_layer: bool = True,
        freeze_batchnorm_encoder: bool = True,
        freeze_batchnorm_decoder: bool = False,
        freeze_classifier: bool = True,
        transfer_batch: bool = True,
        datamodule: LightningDataModule | None = None,
        is_query_model_: bool = True,
    ):
        """Online update of a reference model with scArches algorithm :cite:p:`Lotfollahi21`.

        Parameters
        ----------
        adata
            AnnData organized in the same way as data used to train model.
            It is not necessary to run setup_anndata,
            as AnnData is validated against the ``registry``.
        reference_model
            Either an already instantiated model of the same class or a path to
            saved outputs for the reference model.
        inplace_subset_query_vars
            Whether to subset and rearrange query vars inplace based on vars used to
            train the reference model.
        %(param_accelerator)s
        %(param_device)s
        unfrozen
            Override all other freeze options for a fully unfrozen model
        freeze_dropout
            Whether to freeze dropout during training
        freeze_expression
            Freeze neurons corresponding to expression in first layer
        freeze_decoder_first_layer
            Freeze neurons corresponding to first layer in decoder
        freeze_batchnorm_encoder
            Whether to freeze batchnorm weight and bias during training for encoder
        freeze_batchnorm_decoder
            Whether to freeze batchnorm weight and bias during training for decoder
        freeze_classifier
            Whether to freeze classifier completely. Only applies to `SCANVI`.
        transfer_batch
            Allow for surgery on the batch covariate. Only applies to `SYSVI`.
        datamodule
            ``EXPERIMENTAL`` A :class:`~lightning.pytorch.core.LightningDataModule` instance to use
            for training in place of the default :class:`~scvi.dataloaders.DataSplitter`. Can only
            be passed in if the model was not initialized with :class:`~anndata.AnnData`.
        is_query_model_
            sets the ``is_query_model_`` flag so that the prototype callback knows
            to freeze reference prototypes during query training. Only applies to `scPOLI`.
        """
        if reference_model is None:
            raise ValueError("Please provide a reference model as string or loaded model.")
        if adata is None and registry is None:
            raise ValueError("Please provide either an AnnData or a registry dictionary.")

        _, _, device = parse_device_args(
            accelerator=accelerator,
            devices=device,
            return_device="torch",
            validate_single_device=True,
        )

        # The reference weights are only read here (resized entries are replaced by new tensors
        # and ``load_state_dict`` copies the values), so there is no need to deep copy them.
        attr_dict, var_names, load_state_dict, pyro_param_store = _get_loaded_data(
            reference_model, device=device, adata=adata, copy_state_dict=False
        )

        if not transfer_batch:
            reference_batches = attr_dict["registry_"]["field_registries"][
                REGISTRY_KEYS.BATCH_KEY
            ]["state_registry"]["categorical_mapping"]
            if adata:
                batch_col = attr_dict["registry_"]["field_registries"][REGISTRY_KEYS.BATCH_KEY][
                    "state_registry"
                ]["original_key"]
                query_batches = adata.obs[batch_col].unique()
            else:
                query_batches = registry["field_registries"][REGISTRY_KEYS.BATCH_KEY][
                    "state_registry"
                ]["categorical_mapping"]
            if any(batch not in reference_batches for batch in query_batches):
                raise ValueError(
                    "This model does not allow for query having batch categories "
                    "missing from the reference."
                )

        if adata:
            if isinstance(adata, MuData):
                for modality in adata.mod:
                    if inplace_subset_query_vars:
                        logger.debug(f"Subsetting {modality} query vars to reference vars.")
                        adata[modality]._inplace_subset_var(var_names[modality])
                    _validate_var_names(adata[modality], var_names[modality])

                if inplace_subset_query_vars:
                    logger.debug("Subsetting query vars to reference vars.")
                    adata._inplace_subset_var(var_names)
                _validate_var_names(adata, var_names)
            else:
                # subsetting copies the whole AnnData, do it (and the validation) only once
                if inplace_subset_query_vars:
                    logger.debug("Subsetting query vars to reference vars.")
                    adata._inplace_subset_var(var_names)
                _validate_var_names(adata, var_names)

            registry = attr_dict.pop("registry_")
            if _MODEL_NAME_KEY in registry and registry[_MODEL_NAME_KEY] != cls.__name__:
                raise ValueError("It appears you are loading a model from a different class.")

            if _SETUP_ARGS_KEY not in registry:
                raise ValueError(
                    "Saved model does not contain original setup inputs. "
                    "Cannot load the original setup."
                )

            setup_method_name = registry.get(_SETUP_METHOD_NAME, "setup_anndata")
            if setup_method_name != "setup_datamodule":
                setup_method = getattr(cls, setup_method_name)
                setup_method(
                    adata,
                    source_registry=registry,
                    extend_categories=True,
                    allow_missing_labels=True,
                    **registry[_SETUP_ARGS_KEY],
                )

        model = _initialize_model(cls, adata, registry, attr_dict, datamodule)

        version_split = model.registry[_constants._SCVI_VERSION_KEY].split(".")

        if int(version_split[1]) < 8 and int(version_split[0]) == 0:
            warnings.warn(
                "Query integration should be performed using models trained with version >= 0.8",
                UserWarning,
                stacklevel=settings.warnings_stacklevel,
            )

        method_name = registry.get(_SETUP_METHOD_NAME, "setup_anndata")
        if method_name == "setup_datamodule":
            attr_dict["n_input"] = attr_dict["n_vars"]
            module_exp_params = inspect.signature(model._module_cls).parameters.keys()
            common_keys1 = list(attr_dict.keys() & module_exp_params)
            common_keys2 = model.init_params_["non_kwargs"].keys() & module_exp_params
            common_items1 = {key: attr_dict[key] for key in common_keys1}
            common_items2 = {key: model.init_params_["non_kwargs"][key] for key in common_keys2}
            module = model._module_cls(**common_items1, **common_items2)
            model.module = module

            model.module.load_state_dict(load_state_dict)

        model.to_device(device)

        # model tweaking
        new_state_dict = model.module.state_dict()
        batch_embedding_freeze = {}
        for key, load_ten in load_state_dict.items():
            new_ten = new_state_dict[key]
            load_ten = load_ten.to(new_ten.device)
            if new_ten.size() == load_ten.size():
                continue
            if (
                key.endswith(f"_embeddings_dict.{REGISTRY_KEYS.BATCH_KEY}.weight")
                and new_ten.ndim == 2
                and new_ten.size(0) > load_ten.size(0)
            ):
                batch_embedding_freeze[key] = load_ten.size(0)
            fixed_ten = load_ten.clone()
            for dim in range(len(new_ten.shape)):
                if new_ten.size(dim) != load_ten.size(dim):
                    dim_diff = new_ten.size(dim) - load_ten.size(dim)
                    if dim_diff > 0:
                        # Query model is larger — pad with freshly-initialised values.
                        pad_ten = new_ten.narrow(dim, start=-dim_diff, length=dim_diff)
                        fixed_ten = torch.cat([fixed_ten, pad_ten], dim=dim)
                    # dim_diff < 0: reference is larger (e.g. prototype buffers that
                    # start empty in the query model).  Keep fixed_ten = load_ten so
                    # the full reference tensor is restored; the buffer is resized
                    # below before load_state_dict is called.
            load_state_dict[key] = fixed_ten

        # Resize buffers whose shape grew relative to the freshly-initialised
        # query model (e.g. ScPoli unlabeled-prototype buffer starts as (0, n_latent)
        # but the reference may have (n_clusters, n_latent) after training).
        # Parameters never shrink, so this only touches registered buffers.
        named_buffers = dict(model.module.named_buffers())
        for key, fixed_ten in load_state_dict.items():
            buf = named_buffers.get(key)
            if buf is not None and buf.shape != fixed_ten.shape:
                # Navigate to the owning sub-module and re-register the buffer
                # with a zero-filled tensor of the correct shape; load_state_dict
                # below will fill in the actual values.
                *parent_parts, attr_name = key.split(".")
                owner = model.module
                for part in parent_parts:
                    owner = getattr(owner, part)
                owner.register_buffer(attr_name, torch.zeros_like(fixed_ten))

        model.module.load_state_dict(load_state_dict)
        if isinstance(model.module, pyro.nn.PyroModule):
            cls._arches_pyro_setup(model, pyro_param_store)
        model.module.eval()

        _set_params_online_update(
            model.module,
            unfrozen=unfrozen,
            freeze_decoder_first_layer=freeze_decoder_first_layer,
            freeze_batchnorm_encoder=freeze_batchnorm_encoder,
            freeze_batchnorm_decoder=freeze_batchnorm_decoder,
            freeze_dropout=freeze_dropout,
            freeze_expression=freeze_expression,
            freeze_classifier=freeze_classifier,
            batch_embedding_freeze=batch_embedding_freeze,
        )
        model.is_trained_ = False
        model.is_query_model_ = is_query_model_

        return model

    @staticmethod
    def _arches_pyro_setup(model, pyro_param_store):
        # Initialize pyro parameters before setting requires_grad false.
        model.module.on_load(model)
        param_names = pyro.get_param_store().get_all_param_names()
        param_store = pyro.get_param_store().get_state()
        pyro.clear_param_store()  # we will re-add the params with the correct loaded values.
        block_parameter = []
        for name in param_names:
            new_param = param_store["params"][name]
            new_constraint = param_store["constraints"][name]
            old_param = pyro_param_store["params"].pop(name, None).to(new_param.device)
            old_constraint = pyro_param_store["constraints"].pop(name, None)
            if old_param is None:
                logging.warning(
                    f"Parameter {name} in pyro param_store but not found in reference model."
                )
                pyro.param(name, new_param, constraint=new_constraint)
                continue
            if type(new_constraint) is not type(old_constraint):
                logging.warning(
                    f"Constraint mismatch for {name} in pyro param_store. "
                    f"Cannot transfer map parameter."
                )
                pyro.param(name, new_param, constraint=new_constraint)
                continue
            old_param = transform_to(old_constraint)(old_param).detach().requires_grad_()
            new_param = transform_to(new_constraint)(new_param).detach().requires_grad_()
            if new_param.size() == old_param.size():
                pyro.param(name, old_param, constraint=old_constraint)
                block_parameter.append(name)
            else:
                dim_diff = new_param.size()[-1] - old_param.size()[-1]
                fixed_param = old_param.clone()
                for dim in range(len(new_param.shape)):
                    if new_param.size(dim) != old_param.size(dim):
                        dim_diff = new_param.size(dim) - old_param.size(dim)
                        # Concatenate additional "missing" part
                        pad_param = new_param.narrow(dim, start=-dim_diff, length=dim_diff)
                        fixed_param = torch.cat([fixed_param, pad_param], dim=dim)
                updated_param = fixed_param.detach().requires_grad_()
                pyro.param(name, updated_param, constraint=old_constraint)

        if hasattr(model, "_block_parameters"):
            model._block_parameters = block_parameter

    @staticmethod
    def prepare_query_anndata(
        adata: AnnData,
        reference_model: str | BaseModelClass,
        return_reference_var_names: bool = False,
        inplace: bool = True,
    ) -> AnnData | pd.Index | None:
        """Prepare data for query integration.

        This function will return a new AnnData object with padded zeros
        for missing features, as well as correctly sorted features.

        Parameters
        ----------
        adata
            AnnData organized in the same way as data used to train model.
            It is not necessary to run setup_anndata,
            as AnnData is validated against the ``registry``.
        reference_model
            Either an already instantiated model of the same class or a path to
            saved outputs for the reference model.
        return_reference_var_names
            Only load and return reference var names if True.
        inplace
            Whether to subset and rearrange query vars inplace or return new AnnData.

        Returns
        -------
        Query adata ready to use in `load_query_data` unless `return_reference_var_names`
        in which case a pd.Index of reference var names is returned.
        """
        _, var_names, _, _ = _get_loaded_data(reference_model, device="cpu")
        var_names = pd.Index(var_names)

        if return_reference_var_names:
            return var_names

        return _pad_and_sort_query_anndata(adata, var_names, inplace)

    @staticmethod
    def prepare_query_mudata(
        mdata: MuData,
        reference_model: str | BaseModelClass,
        return_reference_var_names: bool = False,
        inplace: bool = True,
    ) -> MuData | dict[str, pd.Index] | None:
        """Prepare multimodal dataset for query integration.

        This function will return a new MuData object such that the
        AnnData objects for individual modalities are given padded zeros
        for missing features, as well as correctly sorted features.

        Parameters
        ----------
        mdata
            MuData organized in the same way as data used to train the model.
            It is not necessary to run setup_mudata,
            as MuData is validated against the ``registry``.
        reference_model
            Either an already instantiated model of the same class or a path to
            saved outputs for the reference model.
        return_reference_var_names
            Only load and return reference var names if True.
        inplace
            Whether to subset and rearrange query vars inplace or return new MuData.

        Returns
        -------
        Query mudata ready to use in `load_query_data` unless `return_reference_var_names`
        in which case a dictionary of pd.Index of reference var names is returned.
        """
        attr_dict, var_names, _, _ = _get_loaded_data(reference_model, device="cpu")

        for modality in var_names.keys():
            var_names[modality] = pd.Index(var_names[modality])

        if return_reference_var_names:
            return var_names

        reference_modalities_dict = attr_dict["registry_"][_SETUP_ARGS_KEY]["modalities"]

        reference_modalities = reference_modalities_dict.values()
        query_modalities = mdata.mod

        for mod in reference_modalities:
            if mod not in query_modalities:
                raise ValueError(
                    "Query MuData does not contain same modalities as reference. "
                    "Cannot load the original setup."
                )

        adata_dict = {}
        for modality in reference_modalities:
            adata_out = _pad_and_sort_query_anndata(
                adata=mdata[modality],
                reference_var_names=var_names[modality],
                inplace=False,
            )
            adata_dict[modality] = adata_out

        new_mdata = MuData(adata_dict)
        new_mdata.obs = mdata.obs.copy()
        new_mdata.uns = mdata.uns.copy()

        if not inplace:
            return new_mdata
        else:
            if new_mdata is not mdata:
                mdata._init_as_actual(new_mdata)


def _set_params_online_update(
    module,
    unfrozen,
    freeze_decoder_first_layer,
    freeze_batchnorm_encoder,
    freeze_batchnorm_decoder,
    freeze_dropout,
    freeze_expression,
    freeze_classifier,
    batch_embedding_freeze=None,
):
    """Freeze parts of the network for scArches."""
    # do nothing if unfrozen
    if unfrozen:
        return

    batch_embedding_freeze = batch_embedding_freeze or {}
    mod_inference_mode = {"encoder_z2_z1", "decoder_z1_z2"}
    mod_no_hooks_yes_grad = {"l_encoder"}
    if not freeze_classifier:
        mod_no_hooks_yes_grad.add("classifier")
    parameters_yes_grad = {"background_pro_alpha", "background_pro_log_beta"}

    def no_hook_cond(key):
        one = (not freeze_expression) and "encoder" in key
        two = (not freeze_decoder_first_layer) and "px_decoder" in key
        return one or two

    def requires_grad(key):
        mod_name = key.split(".")[0]
        # linear weights and bias that need grad
        one = "fc_layers" in key and ".0." in key and mod_name not in mod_inference_mode
        # modules that need grad
        two = mod_name in mod_no_hooks_yes_grad
        three = sum([p in key for p in parameters_yes_grad]) > 0
        # batch norm option
        four = (
            "fc_layers" in key
            and ".1." in key
            and "encoder" in key
            and (not freeze_batchnorm_encoder)
        )
        five = (
            "fc_layers" in key
            and ".1." in key
            and "decoder" in key
            and (not freeze_batchnorm_decoder)
        )
        six = "_embeddings_dict." in key or key in batch_embedding_freeze
        if one or two or three or four or five or six:
            return True
        else:
            return False

    for key, mod in module.named_modules():
        # skip over protected modules
        if key.split(".")[0] in mod_no_hooks_yes_grad:
            continue
        if isinstance(mod, FCLayers):
            hook_first_layer = False if no_hook_cond(key) else True
            mod.set_online_update_hooks(hook_first_layer)
        if isinstance(mod, torch.nn.Dropout):
            if freeze_dropout:
                mod.p = 0
        # momentum freezes the running stats of batchnorm
        freeze_batchnorm = ("decoder" in key and freeze_batchnorm_decoder) or (
            "encoder" in key and freeze_batchnorm_encoder
        )
        if isinstance(mod, torch.nn.BatchNorm1d) and freeze_batchnorm:
            mod.momentum = 0

    for key, par in module.named_parameters():
        if requires_grad(key):
            par.requires_grad = True
        else:
            par.requires_grad = False
        if key in batch_embedding_freeze:
            par.register_hook(_partial_freeze_embedding_hook_factory(batch_embedding_freeze[key]))


def _get_loaded_data(reference_model, device=None, adata=None, copy_state_dict: bool = True):
    if isinstance(reference_model, str):
        attr_dict, var_names, load_state_dict, _ = _load_saved_files(
            reference_model, load_adata=False, map_location=device
        )
        pyro_param_store = load_state_dict.pop("pyro_param_store", None)
    else:
        attr_dict = reference_model._get_user_attributes()
        attr_dict = {a[0]: a[1] for a in attr_dict if a[0][-1] == "_"}
        var_names = reference_model.get_var_names()
        load_state_dict = reference_model.module.state_dict()
        # ``state_dict`` shares memory with the parameters of the reference model
        load_state_dict = deepcopy(load_state_dict) if copy_state_dict else dict(load_state_dict)
        pyro_param_store = pyro.get_param_store().get_state()

    return attr_dict, var_names, load_state_dict, pyro_param_store


def _pad_and_sort_query_anndata(
    adata: AnnData,
    reference_var_names: pd.Index,
    inplace: bool,
):
    intersection = adata.var_names.intersection(reference_var_names)
    inter_len = len(intersection)
    if inter_len == 0:
        raise ValueError(
            "No reference var names found in query data. "
            "Please rerun with return_reference_var_names=True "
            "to see reference var names."
        )

    ratio = inter_len / len(reference_var_names)
    logger.info(f"Found {ratio * 100}% reference vars in query data.")
    if ratio < MIN_VAR_NAME_RATIO:
        warnings.warn(
            f"Query data contains less than {MIN_VAR_NAME_RATIO:.0%} of reference "
            "var names. This may result in poor performance.",
            UserWarning,
            stacklevel=settings.warnings_stacklevel,
        )
    genes_to_add = reference_var_names.difference(adata.var_names)
    needs_padding = len(genes_to_add) > 0
    if needs_padding:
        # empty sparse matrix, without allocating a dense (n_obs, n_missing) array of zeros
        padding_mtx = csr_matrix((adata.n_obs, len(genes_to_add)), dtype=np.float64)
        adata_padding = AnnData(
            X=padding_mtx.copy(),
            layers={layer: padding_mtx.copy() for layer in adata.layers if layer is not None},
        )
        adata_padding.var_names = genes_to_add
        adata_padding.obs_names = adata.obs_names
        # Concatenate object
        adata_out = anndata.concat(
            [adata, adata_padding],
            axis=1,
            join="outer",
            index_unique=None,
            merge="unique",
        )
    else:
        adata_out = adata

    # also covers the case when new adata has more var names than old
    if not reference_var_names.equals(adata_out.var_names):
        adata_out._inplace_subset_var(reference_var_names)

    if inplace:
        if adata_out is not adata:
            adata._init_as_actual(adata_out)
    else:
        return adata_out
