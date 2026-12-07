from __future__ import annotations

import logging
from os.path import join
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import torch
from anndata import AnnData
from lightning.pytorch.callbacks import Callback
from lightning.pytorch.loggers import TensorBoardLogger
from mudata import MuData
from ray.tune import Tuner
from ray.util.annotations import PublicAPI

from scvi.data._constants import _SETUP_ARGS_KEY, _SETUP_METHOD_NAME
from scvi.utils import dependencies, is_package_installed

if TYPE_CHECKING:
    from typing import Any, Literal

    import lightning.pytorch as pl
    from lightning.pytorch import LightningDataModule
    from ray.tune import ResultGrid
    from ray.tune.schedulers import TrialScheduler
    from ray.tune.search import SearchAlgorithm

    from scvi._types import AnnOrMuData
    from scvi.model.base import BaseModelClass

_ASHA_DEFAULT_KWARGS = {
    "max_t": 100,
    "grace_period": 1,
    "reduction_factor": 2,
}

logger = logging.getLogger(__name__)


def _write_mudata_compat(mdata: MuData, path: str) -> None:
    """Write MuData, compatible with anndata >= 0.13.0.

    In anndata >= 0.13.0, the X matrix is backed by layers[None]. mudata's
    write_h5mu calls dict(adata.layers) which includes this None key, causing
    anndata's write_elem to fail. We temporarily patch mudata's write_elem
    reference to filter None from layers dicts, matching what anndata's own
    h5ad writer does internally.
    """
    import mudata._core.io as _mudata_io

    _orig = _mudata_io.write_elem

    def _filtered(store, k, elem, **kwargs):
        if k == "layers" and isinstance(elem, dict) and None in elem:
            elem = {key: val for key, val in elem.items() if key is not None}
        return _orig(store, k, elem, **kwargs)

    _mudata_io.write_elem = _filtered
    try:
        mdata.write_h5mu(path)
    finally:
        _mudata_io.write_elem = _orig


if is_package_installed("ray") and is_package_installed("scib_metrics"):
    from ray.tune.integration.pytorch_lightning import TuneReportCheckpointCallback

    @PublicAPI
    class ScibTuneReportCheckpointCallback(TuneReportCheckpointCallback):
        """Ray-based PyTorch Lightning report and checkpoint callback, suited for Scib-Metrics

        Saves checkpoints after each validation step. Also reports metrics to Tune,
        which is needed for checkpoint registration.

        Args:
            metrics: Metrics to report to Tune. If this is a list,
                each item describes the metric key reported to PyTorch Lightning,
                and it will be reported under the same name to Tune. If this is a
                dict, each key will be the name reported to Tune and the respective
                value will be the metric key reported to PyTorch Lightning.
            filename: Filename of the checkpoint within the checkpoint
                directory. Defaults to "checkpoint".
            save_checkpoints: If True (default), checkpoints will be saved and
                reported to Ray. If False, only metrics will be reported.
            on: When to trigger checkpoint creations and metric reports. Must be one of
                the PyTorch Lightning event hooks (less the ``on_``), e.g.
                "train_batch_start", or "train_end". Defaults to "validation_end".
            bio_conservation_metrics: Specification of which bio conservation metrics to run.
            batch_correction_metrics: Specification of which batch correction metrics to run.
            num_rows_to_select: select the number of rows to subsample (5000 default).
                This is important to save Scib computation time
            indices_list: If not empty, will be used to select the indices to calc the scib metric
                on, otherwise will use the random indices selection in size of scib_subsample_rows
            n_jobs
                Number of jobs to use for parallelization of neighbor search.
            solver
                SVD solver to use during PCA. it can help stability issues. Choose from: "arpack",
                "randomized" or "auto"
        """

        from scib_metrics.benchmark import BatchCorrection, BioConservation

        def __init__(
            self,
            metrics: str | list[str] | dict[str, str] | None = None,
            filename: str = "checkpoint",
            save_checkpoints: bool = True,
            on: str | list[str] = "train_end",
            bio_conservation_metrics: BioConservation | None = BioConservation(),
            batch_correction_metrics: BatchCorrection | None = BatchCorrection(),
            num_rows_to_select: int = 5000,
            indices_list: list | None = None,
            n_jobs: int = 1,
            solver: str = "arpack",
        ):
            super().__init__(
                on=on, metrics=metrics, filename=filename, save_checkpoints=save_checkpoints
            )
            if isinstance(metrics, str):
                metrics = [metrics]
            self.stage = "training" if on == "train_end" else "validation"
            self.metric = metrics[0]
            self.num_rows_to_select = num_rows_to_select
            self.bio_conservation_metrics = bio_conservation_metrics
            self.batch_correction_metrics = batch_correction_metrics
            self.on = on
            self.indices_list = indices_list
            self.solver = solver
            self.n_jobs = n_jobs

        def _get_report_dict(self, trainer: pl.Trainer, pl_module: pl.LightningModule):
            # Don't report if just doing initial validation sanity checks.
            if trainer.sanity_checking:
                return
            if not self._metrics:
                report_dict = {k: v.item() for k, v in trainer.callback_metrics.items()}
            else:
                from scib_metrics.benchmark import BatchCorrection, Benchmarker, BioConservation

                # Don't report if just doing initial validation sanity checks.
                report_dict = {}
                if self.metric is None:
                    return

                # Ray's TuneCallback passes pl_module=None, so take it from the trainer. Don't
                # index trainer.callbacks: the training plan may insert its own callbacks
                # (e.g. _EpochEndMetricLogger) at position 0.
                pl_module = trainer.lightning_module
                if not hasattr(pl_module, f"_{self.stage}_epoch_outputs"):
                    raise ValueError(
                        f"The training plan must have a `_{self.stage}_epoch_outputs` attribute."
                    )

                outputs = getattr(pl_module, f"_{self.stage}_epoch_outputs")
                if not outputs or len(outputs["z"]) == 0:
                    return
                z = torch.cat(outputs["z"]).numpy()
                batch = torch.cat(outputs["batch"]).numpy()
                labels = torch.cat(outputs["labels"]).numpy()
                # Counts of the same cells, for the pre-integration PCA used by the PCR
                # comparison metric. Without them, X is all zeros and that metric is NaN.
                if outputs.get("x"):
                    from scipy.sparse import vstack

                    x = vstack(outputs["x"], format="csr")
                else:
                    x = np.zeros(z.shape)

                # subsample to save time
                if self.indices_list is None or len(self.indices_list) == 0:
                    rand_idx = np.random.choice(
                        z.shape[0], np.min([z.shape[0], self.num_rows_to_select]), replace=False
                    )
                else:
                    rand_idx = self.indices_list
                batch = batch[rand_idx]
                labels = labels[rand_idx]
                x = x[rand_idx]
                z = z[rand_idx]

                # because originally those classes are frozen, we can't just set the metric to True
                # Need to do it manually unfortunately
                if self.metric == "Isolated labels":
                    self.bio_conservation_metrics = BioConservation(
                        True, False, False, False, False
                    )
                    self.batch_correction_metrics = None
                elif (
                    self.metric == "Leiden NMI"
                    or self.metric == "Leiden ARI"
                    or self.metric == "Leiden"
                ):
                    self.bio_conservation_metrics = BioConservation(
                        False, True, False, False, False
                    )
                    self.batch_correction_metrics = None
                elif (
                    self.metric == "KMeans NMI"
                    or self.metric == "KMeans ARI"
                    or self.metric == "KMeans"
                ):
                    self.bio_conservation_metrics = BioConservation(
                        False, False, True, False, False
                    )
                    self.batch_correction_metrics = None
                elif self.metric == "Silhouette label":
                    self.bio_conservation_metrics = BioConservation(
                        False, False, False, True, False
                    )
                    self.batch_correction_metrics = None
                elif self.metric == "cLISI":
                    self.bio_conservation_metrics = BioConservation(
                        False, False, False, False, True
                    )
                    self.batch_correction_metrics = None
                elif self.metric == "BRAS":
                    self.bio_conservation_metrics = None
                    self.batch_correction_metrics = BatchCorrection(
                        True, False, False, False, False
                    )
                elif self.metric == "iLISI":
                    self.bio_conservation_metrics = None
                    self.batch_correction_metrics = BatchCorrection(
                        False, True, False, False, False
                    )
                elif self.metric == "KBET":
                    self.bio_conservation_metrics = None
                    self.batch_correction_metrics = BatchCorrection(
                        False, False, True, False, False
                    )
                elif self.metric == "Graph connectivity":
                    self.bio_conservation_metrics = None
                    self.batch_correction_metrics = BatchCorrection(
                        False, False, False, True, False
                    )
                elif self.metric == "PCR comparison":
                    self.bio_conservation_metrics = None
                    self.batch_correction_metrics = BatchCorrection(
                        False, False, False, False, True
                    )
                # else:
                # it's an aggregation metric
                elif self.metric == "Total":
                    # we just run them all, which is the default
                    self.bio_conservation_metrics = BioConservation()
                    self.batch_correction_metrics = BatchCorrection()
                elif self.metric == "Batch correction":
                    # we run all batch correction and no bio conservation
                    self.bio_conservation_metrics = None
                elif self.metric == "Bio conservation":
                    # we run all bio conservation and no batch correction
                    self.batch_correction_metrics = None
                else:
                    # an invalid metric!
                    raise ValueError(
                        f"`{self.metric}` is an invalid metric in scib-metrics autotune."
                    )

                adata = AnnData(X=x, obs={"batch": batch, "labels": labels}, obsm={"z": z})
                if not isinstance(x, np.ndarray):
                    # Benchmarker expects normalized, non-integrated data in X.
                    import scanpy as sc

                    adata.X = adata.X.astype(np.float32)
                    sc.pp.normalize_total(adata, target_sum=1e4)
                    sc.pp.log1p(adata)
                benchmarker = Benchmarker(
                    adata,
                    batch_key="batch",
                    label_key="labels",
                    embedding_obsm_keys=["z"],
                    bio_conservation_metrics=self.bio_conservation_metrics,
                    batch_correction_metrics=self.batch_correction_metrics,
                    solver=self.solver,
                    n_jobs=self.n_jobs,
                )
                benchmarker.benchmark()
                results = benchmarker.get_results(min_max_scale=False).to_dict()
                metrics = {f"training {self.metric}": results[self.metric]["z"]}
                pl_module.logger.log_metrics(metrics, trainer.global_step)
                trainer.callback_metrics[self.metric] = torch.tensor(results[self.metric]["z"])
                report_dict[self.metric] = trainer.callback_metrics[self.metric].item()
            return report_dict


class AutotuneExperiment:
    """Track hyperparameter tuning experiments.

    Parameters
    ----------
    model_cls
        Model class on which to tune hyperparameters. Must implement a constructor and a ``train``
        method.
    data
        :class:`~anndata.AnnData` or :class:`~mudata.MuData` that has been set up with
        ``model_cls`` or a :class:`~lightning.pytorch.core.LightningDataModule`.
    metrics
        Either a single metric or a list of metrics to track during the experiment. If a list is
        provided, the primary metric will be the first element in the list.
    mode
        Optimization mode for the primary metric. One of ``"min"`` or ``"max"``.
    search_space
        Dictionary of hyperparameter names and their respective search spaces. See the
        `API <https://docs.ray.io/en/latest/tune/api/search_space.html>`_ for available search
        specifications. Must only contain the following top-level keys:

        - ``"model_params"``: parameters to pass to the model constructor.
        - ``"train_params"``: parameters to pass to the model's ``train`` method.

        Passed into :class:`~ray.tune.Tuner` as ``param_space``.
    num_samples
        Total number of hyperparameter configurations to sample from the search space. Passed into
        :class:`~ray.tune.tune_config.TuneConfig`.
    scheduler
        Ray Tune scheduler to use. One of the following:

        - ``"asha"``: :class:`~ray.tune.schedulers.AsyncHyperBandScheduler`
        - ``"hyperband"``: :class:`~ray.tune.schedulers.HyperBandScheduler`
        - ``"median"``: :class:`~ray.tune.schedulers.MedianStoppingRule`
        - ``"fifo"``: :class:`~ray.tune.schedulers.FIFOScheduler`

        Configured with reasonable defaults, which can be overridden with ``scheduler_kwargs``.
    searcher
        Ray Tune search algorithm to use. One of the following:

        - ``"hyperopt"``: :class:`~ray.tune.search.hyperopt.HyperOptSearch`
        - ``"random"``: :class:`~ray.tune.search.basic_variant.BasicVariantGenerator`

        Configured with reasonable defaults, which can be overridden with ``searcher_kwargs``.
    seed
        Random seed to use for the experiment. Propagated to `scvi.settings.seed`
        and search algorithms. If not provided, defaults to `scvi.settings.seed`.
    resources
        Dictionary of resources to allocate per trial in the experiment. Available keys include:

        - ``"cpu"``: number of CPU cores
        - ``"gpu"``: number of GPUs
        - ``"memory"``: amount of memory

        Passed into :func:`~ray.tune.with_resources`.
    experiment_name
        Name of the experiment, used for logging purposes. Defaults to a unique ID.
    logging_dir
        Base directory to store experiment logs. Defaults to :attr:`~scvi._settings.ScviConfig.logging_dir`.
    save_checkpoints
        If True, checkpoints will be saved and reported to Ray. Default False.
    scheduler_kwargs
        Additional keyword arguments to pass to the scheduler.
    searcher_kwargs
        Additional keyword arguments to pass to the search algorithm.
    scib_stage
        Used when performing scib-metrics tune, select whether to perform on validation (default)
        or training end.
    scib_subsample_rows
        Used when performing scib-metrics tune, select the number of rows to subsample
        (100 default). This is important to save computation time
    scib_indices_list
        If not empty will be used to select the indices to calc the scib metric on, otherwise will
        use the random indices selection in size of scib_subsample_rows
    n_jobs
        Number of jobs to use for parallelization of neighbor search.
    solver
        SVD solver to use during PCA. It can help stability issues. Choose from: "arpack",
        "randomized" or "auto"
    mudata_file_name
        name of the mudata file. can be a full path, but will not create folders

    Notes
    -----
    Lifecycle: beta

    See Also
    --------
    :func:`~scvi.autotune.run_autotune`
    """

    def __init__(
        self,
        model_cls: BaseModelClass,
        data: AnnOrMuData | LightningDataModule,
        metrics: str | list[str],
        mode: Literal["min", "max"],
        search_space: dict[str, dict[Literal["model_params", "train_params"], dict[str, Any]]],
        num_samples: int,
        scheduler: Literal["asha", "hyperband", "median", "fifo"] = "asha",
        searcher: Literal["hyperopt", "random"] = "hyperopt",
        seed: int | None = None,
        resources: dict[Literal["cpu", "gpu", "memory"], float] | None = None,
        experiment_name: str | None = None,
        logging_dir: str | None = None,
        save_checkpoints: bool = False,
        scheduler_kwargs: dict | None = None,
        searcher_kwargs: dict | None = None,
        scib_stage: str | None = "train_end",
        scib_subsample_rows: int | None = 5000,
        scib_indices_list: list | None = None,
        n_jobs: int = 1,
        solver: str = "arpack",
        mudata_file_name: str = "mydata.h5mu",
    ) -> None:
        self.model_cls = model_cls
        self.metrics = metrics
        self.mode = mode
        self.search_space = search_space
        self.num_samples = num_samples
        self.seed = seed
        self.scheduler_kwargs = scheduler_kwargs
        self.searcher_kwargs = searcher_kwargs
        self.scheduler = scheduler
        self.searcher = searcher
        self.resources = resources
        self.experiment_name = experiment_name
        self.logging_dir = logging_dir
        self.save_checkpoints = save_checkpoints
        self.scib_stage = scib_stage
        self.scib_subsample_rows = scib_subsample_rows
        self.scib_indices_list = scib_indices_list
        self.n_jobs = n_jobs
        self.solver = solver
        self.mudata_file_name = mudata_file_name

        if type(data).__name__ == "MuData":
            # save mudata on disk as it can't be pickled by ray
            mudata_file_path = join(self._logging_dir, mudata_file_name)
            Path(self._logging_dir).mkdir(parents=True, exist_ok=True)
            _write_mudata_compat(data, mudata_file_path)
            self.is_mudata = True
            # need to forcefully register it
            data_manager = self.model_cls._get_most_recent_anndata_manager(data, required=True)
            self._setup_method_name = data_manager.registry.get(
                _SETUP_METHOD_NAME, "setup_anndata"
            )
            self._setup_method_args = data_manager._get_setup_method_args().get(
                _SETUP_ARGS_KEY, {}
            )
            self.data = mudata_file_path  # file will be read from the trainable folder upstream
        else:
            self.is_mudata = False
            self.data = data

    @property
    def id(self) -> str:
        """Unique identifier for the experiment."""
        from uuid import uuid4

        if not hasattr(self, "_id"):
            self._id = str(uuid4())
        return self._id

    @property
    def model_cls(self) -> BaseModelClass:
        """Model class on which to tune hyperparameters."""
        return self._model_cls

    @model_cls.setter
    def model_cls(self, value: BaseModelClass) -> None:
        if hasattr(self, "_model_cls"):
            raise AttributeError("Cannot reassign `model_cls`")
        self._model_cls = value

    @property
    def data(self) -> AnnOrMuData | LightningDataModule:
        """Data on which to tune hyperparameters."""
        return self._data

    @data.setter
    def data(self, value: AnnOrMuData | LightningDataModule) -> None:
        if hasattr(self, "_data"):
            raise AttributeError("Cannot reassign `data`")

        self._data = value
        if isinstance(value, AnnData | MuData):
            data_manager = self.model_cls._get_most_recent_anndata_manager(value, required=True)
            self._setup_method_name = data_manager.registry.get(
                _SETUP_METHOD_NAME, "setup_anndata"
            )
            self._setup_method_args = data_manager._get_setup_method_args().get(
                _SETUP_ARGS_KEY, {}
            )

    @property
    def setup_method_name(self) -> str:
        """Either ``"setup_anndata"`` or ``"setup_mudata"``."""
        if not hasattr(self, "_setup_method_name"):
            raise AttributeError("`setup_method_name` not available.")
        return self._setup_method_name

    @property
    def setup_method_args(self) -> dict[str, Any]:
        """Keyword arguments for the setup method."""
        if not hasattr(self, "_setup_method_args"):
            raise AttributeError("`setup_method_args` not available.")
        return self._setup_method_args

    @property
    def metrics(self) -> list[str]:
        """Metrics to track during the experiment."""
        if not hasattr(self, "_metrics"):
            raise AttributeError("`metrics` not yet available.")
        return self._metrics

    @metrics.setter
    def metrics(self, value: str | list[str]) -> None:
        if hasattr(self, "_metrics"):
            raise AttributeError("Cannot reassign `metrics`")
        elif value is None:
            raise ValueError("`metrics` must not be `None`")
        elif not isinstance(value, str) and not isinstance(value, list):
            raise TypeError("`metrics` must be a string or a list of strings")
        elif isinstance(value, str):
            value = [value]
        elif isinstance(value, list) and len(value) < 1:
            raise ValueError("`metrics` must not be empty")
        self._metrics = value

    @property
    def mode(self) -> Literal["min", "max"]:
        """Optimization mode for the primary metric."""
        if not hasattr(self, "_mode"):
            raise AttributeError("`mode` not yet available.")
        return self._mode

    @mode.setter
    def mode(self, value: Literal["min", "max"]) -> None:
        if hasattr(self, "_mode"):
            raise AttributeError("Cannot reassign `mode`")
        elif value not in ["min", "max"]:
            raise ValueError("`mode` must be either 'min' or 'max'")
        self._mode = value

    @property
    def search_space(
        self,
    ) -> dict[str, dict[Literal["model_params", "train_params"], dict[str, Any]]]:
        """Search space for hyperparameters."""
        if not hasattr(self, "_search_space"):
            raise AttributeError("`search_space` not yet available.")
        return self._search_space

    @search_space.setter
    def search_space(self, value: dict[str, Any]) -> None:
        if hasattr(self, "_search_space"):
            raise AttributeError("Cannot reassign `search_space`")
        elif not isinstance(value, dict):
            raise TypeError("`search_space` must be a dictionary")
        elif len(value) == 0:
            raise ValueError("`search_space` must not be empty")
        elif any(key not in ["model_params", "train_params"] for key in value.keys()):
            raise KeyError(
                "`search_space` must only contain 'model_params' and 'train_params' keys"
            )

        self._search_space = value

    @property
    def num_samples(self) -> int:
        """Total number of hyperparameter configurations to sample."""
        if not hasattr(self, "_num_samples"):
            raise AttributeError("`num_samples` not yet available.")
        return self._num_samples

    @num_samples.setter
    def num_samples(self, value: int | None) -> None:
        if hasattr(self, "_num_samples"):
            raise AttributeError("Cannot reassign `num_samples`")
        elif not isinstance(value, int):
            raise TypeError("`num_samples` must be an integer")
        self._num_samples = value

    @property
    def scheduler(self) -> TrialScheduler:
        """Ray Tune scheduler to use."""
        if not hasattr(self, "_scheduler"):
            raise AttributeError("`scheduler` not yet available.")
        return self._scheduler

    @scheduler.setter
    def scheduler(self, value: Literal["asha", "hyperband", "median", "fifo"]) -> None:
        from ray.tune.schedulers import (
            AsyncHyperBandScheduler,
            FIFOScheduler,
            HyperBandScheduler,
            MedianStoppingRule,
        )

        if hasattr(self, "_scheduler"):
            raise AttributeError("Cannot reassign `scheduler`")
        elif not isinstance(value, str):
            raise TypeError("`scheduler` must be a string")
        elif value not in ["asha", "hyperband", "median", "fifo"]:
            raise ValueError("`scheduler` must be one of 'asha', 'hyperband', 'median', 'fifo'")

        kwargs = {
            "metric": self.metrics[0],
            "mode": self.mode,
        }
        if value == "asha":
            kwargs.update(_ASHA_DEFAULT_KWARGS)
            scheduler_cls = AsyncHyperBandScheduler
        elif value == "hyperband":
            scheduler_cls = HyperBandScheduler
        elif value == "median":
            scheduler_cls = MedianStoppingRule
        else:
            kwargs = {}
            scheduler_cls = FIFOScheduler

        kwargs.update(self.scheduler_kwargs)
        self._scheduler = scheduler_cls(**kwargs)

    @property
    def scheduler_kwargs(self) -> dict[str, Any]:
        """Additional keyword arguments to pass to the scheduler."""
        if not hasattr(self, "_scheduler_kwargs"):
            raise AttributeError("`scheduler_kwargs` not yet available.")
        return self._scheduler_kwargs

    @scheduler_kwargs.setter
    def scheduler_kwargs(self, value: dict | None) -> None:
        if hasattr(self, "_scheduler_kwargs"):
            raise AttributeError("Cannot reassign `scheduler_kwargs`")
        elif value is not None and not isinstance(value, dict):
            raise TypeError("`scheduler_kwargs` must be a dictionary")
        self._scheduler_kwargs = value or {}

    @property
    def searcher(self) -> SearchAlgorithm:
        """Ray Tune search algorithm to use."""
        if not hasattr(self, "_searcher"):
            raise AttributeError("`searcher` not yet available.")
        return self._searcher

    @searcher.setter
    def searcher(self, value: Literal["hyperopt", "random"]) -> None:
        from ray.tune.search import BasicVariantGenerator
        from ray.tune.search.hyperopt import HyperOptSearch

        if hasattr(self, "_searcher"):
            raise AttributeError("Cannot reassign `searcher`")
        elif not isinstance(value, str):
            raise TypeError("`searcher` must be a string")
        elif value not in ["hyperopt", "random"]:
            raise ValueError("`searcher` must be one of 'hyperopt', 'random'")

        if value == "random":
            kwargs = {"random_state": self.seed}
            searcher_cls = BasicVariantGenerator
        else:
            kwargs = {
                "metric": self.metrics[0],
                "mode": self.mode,
                "random_state_seed": self.seed,
            }
            searcher_cls = HyperOptSearch

        kwargs.update(self.searcher_kwargs)
        self._searcher = searcher_cls(**kwargs)

    @property
    def searcher_kwargs(self) -> dict[str, Any]:
        """Additional keyword arguments to pass to the search algorithm."""
        if not hasattr(self, "_searcher_kwargs"):
            raise AttributeError("`searcher_kwargs` not yet available.")
        return self._searcher_kwargs

    @searcher_kwargs.setter
    def searcher_kwargs(self, value: dict | None) -> None:
        if hasattr(self, "_searcher_kwargs"):
            raise AttributeError("Cannot reassign `searcher_kwargs`")
        elif value is not None and not isinstance(value, dict):
            raise TypeError("`searcher_kwargs` must be a dictionary")
        self._searcher_kwargs = value or {}

    @property
    def seed(self) -> int | None:
        """Random seed to use for the experiment."""
        if not hasattr(self, "_seed"):
            raise AttributeError("`seed` not yet available.")
        return self._seed

    @seed.setter
    def seed(self, value: int | None) -> None:
        from scvi import settings

        if hasattr(self, "_seed"):
            raise AttributeError("Cannot reassign `seed`")
        elif value is not None and not isinstance(value, int):
            raise TypeError("`seed` must be an integer")
        self._seed = value or settings.seed

    @property
    def resources(self) -> dict[Literal["cpu", "gpu", "memory"], float] | None:
        """Resources to allocate per trial in the experiment."""
        if not hasattr(self, "_resources"):
            raise AttributeError("`resources` not yet available.")
        return self._resources

    @resources.setter
    def resources(self, value: dict[Literal["cpu", "gpu", "memory"], float] | None) -> None:
        if hasattr(self, "_resources"):
            raise AttributeError("Cannot reassign `resources`")
        elif value is not None and not isinstance(value, dict):
            raise TypeError("`resources` must be a dictionary or `None`")
        self._resources = value or {}

    @property
    def experiment_name(self) -> str:
        """Name of the experiment."""
        if not hasattr(self, "_experiment_name"):
            raise AttributeError("`experiment_name` not yet available.")
        return self._experiment_name

    @experiment_name.setter
    def experiment_name(self, value: str | None) -> None:
        if hasattr(self, "_experiment_name"):
            raise AttributeError("Cannot reassign `experiment_name`")
        elif value is not None and not isinstance(value, str):
            raise TypeError("`experiment_name` must be a string or `None`")

        if value is None:
            default = f"{self._model_cls.__name__.lower()}_"
            default += self.id
        self._experiment_name = value or default

    @property
    def logging_dir(self) -> str:
        """Base directory to store experiment logs."""
        if not hasattr(self, "_logging_dir"):
            raise AttributeError("`logging_dir` not yet available.")
        return self._logging_dir

    @logging_dir.setter
    def logging_dir(self, value: str | None) -> None:
        from scvi import settings

        if hasattr(self, "_logging_dir"):
            raise AttributeError("Cannot reassign `logging_dir`")
        elif value is not None and not isinstance(value, str):
            raise TypeError("`logging_dir` must be a string")
        self._logging_dir = value or join(settings.logging_dir, self.experiment_name)

    @property
    def metrics_callback(self) -> Callback:
        from ray.tune.integration.pytorch_lightning import TuneReportCheckpointCallback

        if not hasattr(self, "_metrics"):
            raise AttributeError("`metrics_callback` not yet available.")

        # this is to get around lightning import changes
        callback_cls = type(
            "_TuneReportCheckpointCallback",
            (TuneReportCheckpointCallback, Callback),
            {},
        )
        on = "validation_end" if "validation" in self.metrics[0] else "train_end"

        return callback_cls(metrics=self.metrics, on=on, save_checkpoints=self.save_checkpoints)

    @property
    def scib_metrics_callback(self) -> Callback:
        if not hasattr(self, "_metrics"):
            raise AttributeError("`scib metrics_callback` not yet available.")

        # this is to get around lightning import changes
        callback_cls = type(
            "_ScibTuneReportCheckpointCallback",
            (ScibTuneReportCheckpointCallback, Callback),
            {},
        )

        return callback_cls(
            metrics=self.metrics,
            on=self.scib_stage,
            save_checkpoints=self.save_checkpoints,
            num_rows_to_select=self.scib_subsample_rows,
            indices_list=self.scib_indices_list,
            n_jobs=self.n_jobs,
            solver=self.solver,
        )

    @property
    def result_grid(self) -> ResultGrid:
        """Result grid for the experiment."""
        if not hasattr(self, "_result_grid"):
            raise AttributeError("`result_grid` not yet available.")
        return self._result_grid

    @result_grid.setter
    def result_grid(self, value: ResultGrid) -> None:
        if hasattr(self, "_result_grid"):
            raise AttributeError("Cannot reassign `result_grid`")
        self._result_grid = value

    def __repr__(self) -> str:
        return f"Experiment {self.experiment_name}"

    def get_tuner(self) -> Tuner:
        """Configure a :class:`~ray.tune.Tuner` from this experiment."""
        from ray.tune import RunConfig, with_parameters, with_resources
        from ray.tune.tune_config import TuneConfig

        trainable = with_parameters(_trainable, experiment=self)
        trainable = with_resources(trainable, resources=self.resources)

        tune_config = TuneConfig(
            scheduler=self.scheduler,
            search_alg=self.searcher,
            num_samples=self.num_samples,
        )
        run_config = RunConfig(
            name=self.experiment_name,
            storage_path=self.logging_dir,
        )
        return Tuner(
            trainable=trainable,
            param_space=self.search_space,
            tune_config=tune_config,
            run_config=run_config,
        )

    def get_logger(self, trial_name: str) -> TensorBoardLogger:
        """Configure TensorBoard logger for a trial in this experiment."""
        return TensorBoardLogger(join(self.logging_dir, f"{trial_name}_tensorboard"))


@dependencies("scib_metrics")
def _trainable(
    param_sample: dict[str, dict[Literal["model_params", "train_params"], dict[str, Any]]],
    experiment: AutotuneExperiment,
) -> None:
    """Implements a Ray Tune trainable function for an :class:`~scvi.autotune.AutotuneExperiment`.

    Setup on the :class:`~anndata.AnnData` or :class:`~mudata.MuData` has to be performed since Ray
    opens a new process per trial, and thus the initial setup on the main process is not
    transferred.

    Parameters
    ----------
    param_sample
        Hyperparameter configuration on which to train. Note: this is different from
        :attr:`~scvi.autotune.AutotuneExperiment.search_space` in that it is a single configuration
        sampled from the search space, not the specification of the search space itself.
    experiment
        :class:`~scvi.autotune.AutotuneExperiment` to evaluate.

    Notes
    -----
    See the Ray Tune
    `documentation <https://docs.ray.io/en/latest/tune/api/trainable.html#function-trainable-api>`_
    for more details.
    """
    from ray.tune import get_context
    from scib_metrics.benchmark._core import metric_name_cleaner

    from scvi import settings
    from scvi.train._callbacks import ScibCallback

    metric_name_cleaner["SCIB_Total"] = "Total"  # manual addition
    metric_name_cleaner["BatchCorrection"] = "Batch correction"  # manual addition
    metric_name_cleaner["BioConservation"] = "Bio conservation"  # manual addition

    model_params, train_params = (
        param_sample.get("model_params", {}),
        param_sample.get("train_params", {}),
    )
    if experiment.metrics[0] in metric_name_cleaner.values():
        # This is how we decide on running a scib tuner
        tune_callback = [
            # just to have the data ready
            ScibCallback(),
            experiment.scib_metrics_callback,
        ]
        model_params["extra_payload_autotune"] = True
    else:
        tune_callback = [experiment.metrics_callback]
    train_params = {
        "accelerator": "auto",
        "devices": "auto",
        "check_val_every_n_epoch": 1,
        "enable_progress_bar": False,
        "logger": experiment.get_logger(get_context().get_trial_name()),
        "callbacks": tune_callback,
        **train_params,
    }

    settings.seed = experiment.seed
    if isinstance(experiment.data, AnnData | str):
        # str means it's the link to the stored mudata (which can't be pickled)
        if experiment.is_mudata:
            import muon as mu

            adata_or_mdata = mu.read_h5mu(experiment.data)
        else:
            adata_or_mdata = experiment.data
        getattr(experiment.model_cls, experiment.setup_method_name)(
            adata_or_mdata,
            **experiment.setup_method_args,
        )
        model = experiment.model_cls(adata_or_mdata, **model_params)
        model.train(**train_params)
    else:
        model = experiment.model_cls(**model_params)
        model.train(datamodule=experiment.data, **train_params)
