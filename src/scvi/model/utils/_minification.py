from __future__ import annotations

from typing import TYPE_CHECKING

from scipy.sparse import csr_matrix

from scvi import REGISTRY_KEYS

if TYPE_CHECKING:
    from anndata import AnnData
    from mudata import MuData

    from scvi.data import AnnDataManager


def get_minified_adata_scrna(
    adata_manager: AnnDataManager,
    keep_count_data: bool = False,
) -> AnnData:
    """Returns a minified AnnData.

    Parameters
    ----------
    adata_manager
        Manager with original AnnData, of which we want to create a minified version.
    keep_count_data
        If True, the count data is kept in the minified data. If False, the count data is removed.
    """
    if keep_count_data:
        return adata_manager.adata.copy()
    counts = adata_manager.get_from_registry(REGISTRY_KEYS.X_KEY)
    # Same result as copying the AnnData and then replacing the counts, but without the
    # transient copy of ``X``, the layers and ``raw``.
    return _copy_annotations_with_empty_data(
        adata_manager.adata, counts.shape, layers=list(adata_manager.adata.layers)
    )


def get_minified_mudata(
    adata_manager: AnnDataManager,
    keep_count_data: bool = False,
) -> MuData:
    """Returns a minified MuData that works for most multi modality models (MULTIVI, TOTALVI).

    Parameters
    ----------
    adata_manager
        Manager with original MuData, of which we want to create a minified version.
    keep_count_data
        If True, the count data is kept in the minified data. If False, the count data is removed.
    """
    mdata = adata_manager.adata
    if keep_count_data:
        return mdata.copy()
    if mdata.isbacked:
        # ``MuData.copy`` requires a filename in backed mode; keep the previous behavior
        mdata = mdata.copy()
        for modality in mdata.mod_names:
            del mdata[modality].raw
            all_zeros = csr_matrix(mdata[modality].X.shape)
            mdata[modality].X = all_zeros.copy()
            if len(mdata[modality].layers) > 0:
                layers = {layer: all_zeros.copy() for layer in mdata[modality].layers}
                mdata[modality].layers = layers
        return mdata

    from copy import deepcopy

    from mudata import MuData

    # Same result as copying the MuData and then replacing the counts of every modality, but
    # without the transient copy of the counts, the layers and ``raw``.
    mod = {
        modality: _copy_annotations_with_empty_data(
            adata, adata.X.shape, layers=list(adata.layers)
        )
        for modality, adata in mdata.mod.items()
    }
    return MuData(
        data=mod,
        obs=mdata.obs.copy(),
        var=mdata.var.copy(),
        uns=deepcopy(mdata.uns),
        obsm=mdata.obsm.copy(),
        varm=mdata.varm.copy(),
        obsp=mdata.obsp.copy(),
        varp=mdata.varp.copy(),
        obsmap=mdata.obsmap.copy(),
        varmap=mdata.varmap.copy(),
        axis=mdata.axis,
    )


def _copy_annotations_with_empty_data(
    adata: AnnData, shape: tuple[int, int], layers: list[str]
) -> AnnData:
    """Copy of ``adata`` with all-zero sparse ``X`` and ``layers`` and without ``raw``.

    Only the annotations are copied (``obs``, ``var``, ``obsm``, ``varm``, ``obsp``, ``varp``,
    ``uns``), the count matrices are never copied.
    """
    from copy import deepcopy

    from anndata import AnnData

    if adata.isbacked:
        # in backed mode ``X`` lives on disk, a full copy is not possible without a filename
        adata = adata.to_memory()
    all_zeros = csr_matrix(shape)
    return AnnData(
        X=all_zeros,
        obs=adata.obs.copy(),
        var=adata.var.copy(),
        uns=deepcopy(adata.uns),
        obsm=adata.obsm.copy(),
        varm=adata.varm.copy(),
        obsp=adata.obsp.copy(),
        varp=adata.varp.copy(),
        # anndata exposes ``X`` as ``layers[None]``, which is set through ``X`` above
        layers={layer: all_zeros.copy() for layer in layers if layer is not None},
    )
