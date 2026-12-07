from __future__ import annotations

import logging
import warnings
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from scipy.stats import ttest_ind

from scvi import settings
from scvi.data import AnnDataManager
from scvi.data.fields import LayerField
from scvi.dataloaders import DataSplitter
from scvi.external.velovi._constants import VELOVI_REGISTRY_KEYS
from scvi.external.velovi._module import VELOVAE
from scvi.model.base import BaseModelClass, UnsupervisedTrainingMixin, VAEMixin
from scvi.train import TrainingPlan, TrainRunner
from scvi.train._config import merge_kwargs
from scvi.utils._docstrings import devices_dsp, setup_anndata_dsp

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator, Sequence
    from typing import Literal

    from anndata import AnnData

logger = logging.getLogger(__name__)

# Upper bound on the number of elements of the ``(n_posterior_samples * n_cells, n_genes, 4)``
# mixture tensors decoded in one pass when drawing several posterior samples per minibatch.
_POSTERIOR_SAMPLE_MAX_ELEMENTS = 2**23


def _softplus_inverse(x: np.ndarray) -> np.ndarray:
    x = torch.from_numpy(x)
    x_inv = torch.where(x > 20, x, x.expm1().log()).numpy()
    return x_inv


class VELOVI(VAEMixin, UnsupervisedTrainingMixin, BaseModelClass):
    """Velocity Variational Inference :cite:p:`GayosoWeiler23`.

    Parameters
    ----------
    adata
        AnnData object that has been registered via :meth:`~scvi.external.VELOVI.setup_anndata`.
    n_hidden
        Number of nodes per hidden layer.
    n_latent
        Dimensionality of the latent space.
    n_layers
        Number of hidden layers used for encoder and decoder NNs.
    dropout_rate
        Dropout rate for neural networks.
    gamma_init_data
        Initialize gamma using the data-driven technique.
    linear_decoder
        Use a linear decoder from latent space to time.
    **model_kwargs
        Keyword args for :class:`~scvi.external.velovi.VELOVAE`
    """

    def __init__(
        self,
        adata: AnnData,
        n_hidden: int = 256,
        n_latent: int = 10,
        n_layers: int = 1,
        dropout_rate: float = 0.1,
        gamma_init_data: bool = False,
        linear_decoder: bool = False,
        **model_kwargs,
    ):
        super().__init__(adata)
        self.n_latent = n_latent

        spliced = self.adata_manager.get_from_registry(VELOVI_REGISTRY_KEYS.X_KEY)
        unspliced = self.adata_manager.get_from_registry(VELOVI_REGISTRY_KEYS.U_KEY)

        sorted_unspliced = np.argsort(unspliced, axis=0)
        ind = int(adata.n_obs * 0.99)
        us_upper_ind = sorted_unspliced[ind:, :]

        us_upper = []
        ms_upper = []
        for i in range(len(us_upper_ind)):
            row = us_upper_ind[i]
            us_upper += [unspliced[row, np.arange(adata.n_vars)][np.newaxis, :]]
            ms_upper += [spliced[row, np.arange(adata.n_vars)][np.newaxis, :]]
        us_upper = np.median(np.concatenate(us_upper, axis=0), axis=0)
        ms_upper = np.median(np.concatenate(ms_upper, axis=0), axis=0)

        alpha_unconstr = _softplus_inverse(us_upper)
        alpha_unconstr = np.asarray(alpha_unconstr).ravel()

        alpha_1_unconstr = np.zeros(us_upper.shape).ravel()
        lambda_alpha_unconstr = np.zeros(us_upper.shape).ravel()

        if gamma_init_data:
            gamma_unconstr = np.clip(_softplus_inverse(us_upper / ms_upper), None, 10)
        else:
            gamma_unconstr = None

        self.module = VELOVAE(
            n_input=self.summary_stats["n_vars"],
            n_hidden=n_hidden,
            n_latent=n_latent,
            n_layers=n_layers,
            dropout_rate=dropout_rate,
            gamma_unconstr_init=gamma_unconstr,
            alpha_unconstr_init=alpha_unconstr,
            alpha_1_unconstr_init=alpha_1_unconstr,
            lambda_alpha_unconstr_init=lambda_alpha_unconstr,
            switch_spliced=ms_upper,
            switch_unspliced=us_upper,
            linear_decoder=linear_decoder,
            **model_kwargs,
        )
        self._model_summary_string = (
            f"VELOVI Model with the following params: \nn_hidden: {n_hidden}, "
            f"n_latent: {n_latent}, n_layers: {n_layers}, dropout_rate: {dropout_rate}"
        )
        self.init_params_ = self._get_init_params(locals())

    @devices_dsp.dedent
    def train(
        self,
        max_epochs: int | None = 500,
        lr: float = 1e-2,
        weight_decay: float = 1e-2,
        accelerator: str = "auto",
        devices: int | list[int] | str = "auto",
        train_size: float | None = None,
        validation_size: float | None = None,
        batch_size: int = 256,
        early_stopping: bool = True,
        gradient_clip_val: float = 10,
        plan_kwargs: dict | None = None,
        external_indexing: list[np.ndarray] = None,
        **trainer_kwargs,
    ):
        """Train the model.

        Parameters
        ----------
        max_epochs
            Number of passes through the dataset. If ``None``, defaults to
            `np.min([round((20000 / n_cells) * 400), 400])`
        lr
            Learning rate for optimization.
        weight_decay
            Weight decay for optimization.
        %(param_accelerator)s
        %(param_devices)s
        train_size
            Size of the training set in the range ``[0.0, 1.0]``.
        validation_size
            Size of the test set. If ``None``, defaults to ``1 - train_size``. If
            ``train_size + validation_size < 1``, the remaining cells belong to a test set.
        batch_size
            Minibatch size to use during training.
        early_stopping
            Perform early stopping. Additional arguments can be passed in ``**kwargs``.
            See :class:`~scvi.train.Trainer` for further options.
        gradient_clip_val
            Value for gradient clipping.
        plan_kwargs
            Keyword args for :class:`~scvi.train.TrainingPlan`. Keyword arguments passed to
            this method will overwrite values present in ``plan_kwargs``, when appropriate.
        external_indexing
            A list of data split indices in the order of training, validation, and test sets.
            Validation and test set are not required and can be left empty.
        **trainer_kwargs
            Other keyword args for :class:`~scvi.train.Trainer`.
        """
        user_plan_kwargs = merge_kwargs(None, plan_kwargs, name="plan")
        plan_kwargs = {"lr": lr, "weight_decay": weight_decay, "optimizer": "AdamW"}
        plan_kwargs.update(user_plan_kwargs)

        user_train_kwargs = trainer_kwargs.copy()
        trainer_kwargs = {"gradient_clip_val": gradient_clip_val}
        trainer_kwargs.update(user_train_kwargs)

        data_splitter = DataSplitter(
            self.adata_manager,
            train_size=train_size,
            validation_size=validation_size,
            batch_size=batch_size,
            external_indexing=external_indexing,
        )
        training_plan = TrainingPlan(self.module, **plan_kwargs)

        es = "early_stopping"
        trainer_kwargs[es] = (
            early_stopping if es not in trainer_kwargs.keys() else trainer_kwargs[es]
        )
        runner = TrainRunner(
            self,
            training_plan=training_plan,
            data_splitter=data_splitter,
            max_epochs=max_epochs,
            accelerator=accelerator,
            devices=devices,
            **trainer_kwargs,
        )
        return runner()

    def _iter_posterior_samples(
        self,
        tensors: dict[str, torch.Tensor],
        n_samples: int,
        generative_kwargs: dict | None = None,
    ) -> Iterator[tuple[dict, dict, int]]:
        """Posterior samples of the generative outputs for one minibatch.

        The encoder runs once per minibatch. The ``n_samples`` latent draws are decoded in
        chunks of ``k`` draws that are folded into the batch axis, i.e. every tensor in the
        yielded generative outputs has ``k * n_cells`` rows ordered sample-major
        (row ``i_sample * n_cells + i_cell``).

        Yields
        ------
        Tuples of ``(inference_outputs, generative_outputs, k)``.
        """
        if n_samples == 1:
            inference_outputs, generative_outputs = self.module.forward(
                tensors=tensors,
                compute_loss=False,
                generative_kwargs=generative_kwargs,
            )
            yield inference_outputs, generative_outputs, 1
            return

        inference_inputs = self.module._get_inference_input(tensors)
        inference_outputs = self.module.inference(**inference_inputs, n_samples=n_samples)
        z = inference_outputs["z"]  # (n_samples, n_cells, n_latent)
        n_cells = z.shape[1]
        n_genes = self.module.n_input
        chunk_size = max(_POSTERIOR_SAMPLE_MAX_ELEMENTS // max(n_cells * n_genes * 4, 1), 1)
        for start in range(0, n_samples, chunk_size):
            z_chunk = z[start : start + chunk_size]
            k = z_chunk.shape[0]
            chunk_inference_outputs = {**inference_outputs, "z": z_chunk.reshape(k * n_cells, -1)}
            generative_inputs = self.module._get_generative_input(tensors, chunk_inference_outputs)
            generative_outputs = self.module.generative(
                **generative_inputs, **(generative_kwargs or {})
            )
            yield chunk_inference_outputs, generative_outputs, k

    @staticmethod
    def _split_samples(output: torch.Tensor, k: int) -> np.ndarray:
        """``(k * n_cells, ...)`` tensor to a ``(k, n_cells, ...)`` NumPy array."""
        return output.cpu().numpy().reshape(k, -1, *output.shape[1:])

    @torch.inference_mode()
    def get_state_assignment(
        self,
        adata: AnnData | None = None,
        indices: Sequence[int] | None = None,
        gene_list: Sequence[int] | None = None,
        hard_assignment: bool = False,
        n_samples: int = 20,
        batch_size: int | None = None,
        return_mean: bool = True,
        return_numpy: bool | None = None,
    ) -> tuple[np.ndarray | pd.DataFrame | list[str]]:
        """Returns cells by genes by states probabilities.

        Parameters
        ----------
        adata
            AnnData object with equivalent structure to initial AnnData. If ``None``, defaults to
            the AnnData object used to initialize the model.
        indices
            Indices of cells in adata to use. If ``None``, all cells are used.
        gene_list
            Return frequencies of expression for a subset of genes.
            This can save memory when working with large datasets, and few genes are
            of interest.
        hard_assignment
            Return a hard state assignment
        n_samples
            Number of posterior samples to use for estimation.
        batch_size
            Minibatch size for data loading into the model. Defaults to
            `scvi.settings.batch_size`.
        return_mean
            Whether to return the mean of the samples.
        return_numpy
            Return a :class:`~numpy.ndarray` instead of a :class:`~pandas.DataFrame`. DataFrame
            includes gene names as columns. If either ``n_samples=1`` or ``return_mean=True``,
            defaults to ``False``. Otherwise, it defaults to ``True``.

        Returns
        -------
        If ``n_samples`` > 1 and ``return_mean`` is ``False``, then the shape is
        ``(samples, cells, genes)``. Otherwise, the shape is ``(cells, genes)``. In this case,
        the return type is :class:`~pandas.DataFrame` unless ``return_numpy`` is ``True``.
        """
        adata = self._validate_anndata(adata)
        scdl = self._make_data_loader(adata=adata, indices=indices, batch_size=batch_size)

        if gene_list is None:
            gene_mask = slice(None)
        else:
            all_genes = adata.var_names
            gene_mask = [True if gene in gene_list else False for gene in all_genes]

        if n_samples > 1 and return_mean is False:
            if return_numpy is False:
                warnings.warn(
                    "return_numpy must be True if n_samples > 1 and return_mean is False, "
                    "returning np.ndarray",
                    UserWarning,
                    stacklevel=settings.warnings_stacklevel,
                )
            return_numpy = True
        if indices is None:
            indices = np.arange(adata.n_obs)

        states = []
        for tensors in scdl:
            minibatch_samples = []
            for _, generative_outputs, k in self._iter_posterior_samples(tensors, n_samples):
                output = generative_outputs["px_pi"]
                output = output[..., gene_mask, :]
                minibatch_samples.append(self._split_samples(output, k))
            # samples by cells by genes by four
            states.append(np.concatenate(minibatch_samples, axis=0))
            if return_mean:
                states[-1] = np.mean(states[-1], axis=0)

        states = np.concatenate(states, axis=0)
        state_cats = [
            "induction",
            "induction_steady",
            "repression",
            "repression_steady",
        ]
        if hard_assignment and return_mean:
            hard_assign = states.argmax(-1)

            hard_assign = pd.DataFrame(
                data=hard_assign, index=adata.obs_names, columns=adata.var_names
            )
            for i, s in enumerate(state_cats):
                hard_assign = hard_assign.replace(i, s)

            states = hard_assign

        return states, state_cats

    @torch.inference_mode()
    def get_latent_time(
        self,
        adata: AnnData | None = None,
        indices: Sequence[int] | None = None,
        gene_list: Sequence[str] | None = None,
        time_statistic: Literal["mean", "max"] = "mean",
        n_samples: int = 1,
        n_samples_overall: int | None = None,
        batch_size: int | None = None,
        return_mean: bool = True,
        return_numpy: bool | None = None,
    ) -> np.ndarray | pd.DataFrame:
        """Returns the cells by genes latent time.

        Parameters
        ----------
        adata
            AnnData object with equivalent structure to initial AnnData. If ``None``, defaults to
            the AnnData object used to initialize the model.
        indices
            Indices of cells in adata to use. If ``None``, all cells are used.
        gene_list
            Return frequencies of expression for a subset of genes.
            This can save memory when working with large datasets, and few genes are
            of interest.
        time_statistic
            Whether to compute expected time over states or maximum a posteriori time over maximal
            probability state.
        n_samples
            Number of posterior samples to use for estimation.
        n_samples_overall
            Number of overall samples to return. Setting this forces n_samples=1.
        batch_size
            Minibatch size for data loading into model. Defaults to
            `scvi.settings.batch_size`.
        return_mean
            Whether to return the mean of the samples.
        return_numpy
            Return a :class:`~numpy.ndarray` instead of a :class:`~pandas.DataFrame`. DataFrame
            includes gene names as columns. If either ``n_samples=1`` or ``return_mean=True``,
            defaults to ``False``. Otherwise, it defaults to ``True``.

        Returns
        -------
        If ``n_samples`` > 1 and ``return_mean`` is ``False``, then the shape is
        ``(samples, cells, genes)``. Otherwise, the shape is ``(cells, genes)``. In this case,
        the return type is :class:`~pandas.DataFrame` unless ``return_numpy`` is ``True``.
        """
        adata = self._validate_anndata(adata)
        if indices is None:
            indices = np.arange(adata.n_obs)
        if n_samples_overall is not None:
            indices = np.random.choice(indices, n_samples_overall)
        scdl = self._make_data_loader(adata=adata, indices=indices, batch_size=batch_size)

        if gene_list is None:
            gene_mask = slice(None)
        else:
            all_genes = adata.var_names
            gene_mask = [True if gene in gene_list else False for gene in all_genes]

        if n_samples > 1 and return_mean is False:
            if return_numpy is False:
                warnings.warn(
                    "return_numpy must be True if n_samples > 1 and return_mean is False, "
                    "returning np.ndarray",
                    UserWarning,
                    stacklevel=settings.warnings_stacklevel,
                )
            return_numpy = True
        if indices is None:
            indices = np.arange(adata.n_obs)

        times = []
        for tensors in scdl:
            minibatch_samples = []
            for _, generative_outputs, k in self._iter_posterior_samples(tensors, n_samples):
                pi = generative_outputs["px_pi"]
                ind_prob = pi[..., 0]
                steady_prob = pi[..., 1]
                rep_prob = pi[..., 2]
                switch_time = F.softplus(self.module.switch_time_unconstr)

                ind_time = generative_outputs["px_rho"] * switch_time
                rep_time = switch_time + (
                    generative_outputs["px_tau"] * (self.module.t_max - switch_time)
                )

                if time_statistic == "mean":
                    output = (
                        ind_prob * ind_time + rep_prob * rep_time + steady_prob * switch_time
                        # + rep_steady_prob * self.module.t_max
                    )
                else:
                    t = torch.stack(
                        [
                            ind_time,
                            switch_time.expand(ind_time.shape),
                            rep_time,
                            torch.zeros_like(ind_time),
                        ],
                        dim=2,
                    )
                    max_prob = torch.amax(pi, dim=-1)
                    max_prob = torch.stack([max_prob] * 4, dim=2)
                    max_prob_mask = pi.ge(max_prob)
                    output = (t * max_prob_mask).sum(dim=-1)

                output = output[..., gene_mask]
                minibatch_samples.append(self._split_samples(output, k))
            # samples by cells by genes
            times.append(np.concatenate(minibatch_samples, axis=0))
            if return_mean:
                times[-1] = np.mean(times[-1], axis=0)

        if n_samples > 1:
            # The -2 axis correspond to cells.
            times = np.concatenate(times, axis=-2)
        else:
            times = np.concatenate(times, axis=0)

        if return_numpy is None or return_numpy is False:
            return pd.DataFrame(
                times,
                columns=adata.var_names[gene_mask],
                index=adata.obs_names[indices],
            )
        else:
            return times

    def _iter_velocity_minibatches(
        self,
        scdl,
        n_samples: int,
        velo_statistic: str,
        velo_mode: Literal["spliced", "unspliced"],
        gene_mask,
    ) -> Iterator[tuple[dict[str, torch.Tensor], torch.Tensor]]:
        """Yield ``(tensors, velocity)`` for every minibatch of ``scdl``.

        ``velocity`` has shape ``(n_samples, n_cells_minibatch, n_genes)`` and stays on the
        model device.
        """
        for tensors in scdl:
            minibatch_samples = []
            for inference_outputs, generative_outputs, k in self._iter_posterior_samples(
                tensors, n_samples
            ):
                pi = generative_outputs["px_pi"]
                alpha = inference_outputs["alpha"]
                alpha_1 = inference_outputs["alpha_1"]
                lambda_alpha = inference_outputs["lambda_alpha"]
                beta = inference_outputs["beta"]
                gamma = inference_outputs["gamma"]
                tau = generative_outputs["px_tau"]
                rho = generative_outputs["px_rho"]

                ind_prob = pi[..., 0]
                steady_prob = pi[..., 1]
                rep_prob = pi[..., 2]
                switch_time = F.softplus(self.module.switch_time_unconstr)

                ind_time = switch_time * rho
                u_0, s_0 = self.module._get_induction_unspliced_spliced(
                    alpha, alpha_1, lambda_alpha, beta, gamma, switch_time
                )
                rep_time = (self.module.t_max - switch_time) * tau
                mean_u_rep, mean_s_rep = self.module._get_repression_unspliced_spliced(
                    u_0,
                    s_0,
                    beta,
                    gamma,
                    rep_time,
                )
                if velo_mode == "spliced":
                    velo_rep = beta * mean_u_rep - gamma * mean_s_rep
                else:
                    velo_rep = -beta * mean_u_rep
                mean_u_ind, mean_s_ind = self.module._get_induction_unspliced_spliced(
                    alpha, alpha_1, lambda_alpha, beta, gamma, ind_time
                )
                if velo_mode == "spliced":
                    velo_ind = beta * mean_u_ind - gamma * mean_s_ind
                else:
                    transcription_rate = alpha_1 - (alpha_1 - alpha) * torch.exp(
                        -lambda_alpha * ind_time
                    )
                    velo_ind = transcription_rate - beta * mean_u_ind

                # Steady states contribute zero velocity in both ``velo_mode``s (the two former
                # branches were identical). Analytical alternatives, disabled upstream:
                #   spliced:   velo_steady = beta * u_0 - gamma * s_0
                #   unspliced: velo_steady = alpha - beta * u_0
                velo_steady = torch.zeros_like(velo_ind)

                # expectation
                if velo_statistic == "mean":
                    output = ind_prob * velo_ind + rep_prob * velo_rep + steady_prob * velo_steady
                # maximum
                else:
                    v = torch.stack(
                        [
                            velo_ind,
                            velo_steady.expand(velo_ind.shape),
                            velo_rep,
                            torch.zeros_like(velo_rep),
                        ],
                        dim=2,
                    )
                    max_prob = torch.amax(pi, dim=-1)
                    max_prob = torch.stack([max_prob] * 4, dim=2)
                    max_prob_mask = pi.ge(max_prob)
                    output = (v * max_prob_mask).sum(dim=-1)

                output = output[..., gene_mask]
                minibatch_samples.append(output.reshape(k, -1, output.shape[-1]))
            yield tensors, torch.cat(minibatch_samples, dim=0)

    @torch.inference_mode()
    def get_velocity(
        self,
        adata: AnnData | None = None,
        indices: Sequence[int] | None = None,
        gene_list: Sequence[str] | None = None,
        n_samples: int = 1,
        n_samples_overall: int | None = None,
        batch_size: int | None = None,
        return_mean: bool = True,
        return_numpy: bool | None = None,
        velo_statistic: str = "mean",
        velo_mode: Literal["spliced", "unspliced"] = "spliced",
        clip: bool = True,
    ) -> np.ndarray | pd.DataFrame:
        """Returns cells by genes velocity estimates.

        Parameters
        ----------
        adata
            AnnData object with equivalent structure to initial AnnData. If ``None``, defaults to
            the AnnData object used to initialize the model.
        indices
            Indices of cells in adata to use. If ``None``, all cells are used.
        gene_list
            Return velocities for a subset of genes. This can save memory when working with large
            datasets, and few genes are of interest.
        n_samples
            Number of posterior samples to use for estimation for each cell.
        n_samples_overall
            Number of overall samples to return. Setting this forces ``n_samples=1``.
        batch_size
            Minibatch size for data loading into the model. Defaults to
            `scvi.settings.batch_size`.
        return_mean
            Whether to return the mean of the samples.
        return_numpy
            Return a :class:`~numpy.ndarray` instead of a :class:`~pandas.DataFrame`. DataFrame
            includes gene names as columns. If either ``n_samples=1`` or ``return_mean=True``,
            defaults to ``False``. Otherwise, it defaults to ``True``.
        velo_statistic
            Whether to compute expected velocity over the states or maximum a posteriori velocity
            over maximal probability state.
        velo_mode
            Compute ds/dt or du/dt.
        clip
            Clip to minus spliced value

        Returns
        -------
        If ``n_samples`` > 1 and ``return_mean`` is ``False``, then the shape is
        ``(samples, cells, genes)``. Otherwise, the shape is ``(cells, genes)``. In this case,
        the return type is :class:`~pandas.DataFrame` unless ``return_numpy`` is ``True``.
        """
        adata = self._validate_anndata(adata)
        if indices is None:
            indices = np.arange(adata.n_obs)
        if n_samples_overall is not None:
            indices = np.random.choice(indices, n_samples_overall)
            n_samples = 1
        scdl = self._make_data_loader(adata=adata, indices=indices, batch_size=batch_size)

        if gene_list is None:
            gene_mask = slice(None)
        else:
            all_genes = adata.var_names
            gene_mask = [True if gene in gene_list else False for gene in all_genes]

        if n_samples > 1 and return_mean is False:
            if return_numpy is False:
                warnings.warn(
                    "return_numpy must be True if n_samples > 1 and return_mean is False, "
                    "returning np.ndarray",
                    UserWarning,
                    stacklevel=settings.warnings_stacklevel,
                )
            return_numpy = True
        if indices is None:
            indices = np.arange(adata.n_obs)

        velos = []
        for _, velo in self._iter_velocity_minibatches(
            scdl, n_samples, velo_statistic, velo_mode, gene_mask
        ):
            # samples by cells by genes
            velos.append(velo.cpu().numpy())
            if return_mean:
                # mean over samples axis
                velos[-1] = np.mean(velos[-1], axis=0)

        if n_samples > 1:
            # The -2 axis correspond to cells.
            velos = np.concatenate(velos, axis=-2)
        else:
            velos = np.concatenate(velos, axis=0)

        spliced = self.adata_manager.get_from_registry(VELOVI_REGISTRY_KEYS.X_KEY)

        if clip:
            spliced = spliced[indices]
            if gene_list is not None:
                spliced = spliced[:, np.asarray(gene_mask)]
            velos = np.clip(velos, -spliced, None)

        if return_numpy is None or return_numpy is False:
            return pd.DataFrame(
                velos,
                columns=adata.var_names[gene_mask],
                index=adata.obs_names[indices],
            )
        else:
            return velos

    @torch.inference_mode()
    def get_expression_fit(
        self,
        adata: AnnData | None = None,
        indices: Sequence[int] | None = None,
        gene_list: Sequence[str] | None = None,
        n_samples: int = 1,
        batch_size: int | None = None,
        return_mean: bool = True,
        return_numpy: bool | None = None,
        restrict_to_latent_dim: int | None = None,
    ) -> np.ndarray | pd.DataFrame:
        r"""Returns the fitted spliced and unspliced abundance (s(t) and u(t)).

        Parameters
        ----------
        adata
            AnnData object with equivalent structure to initial AnnData. If ``None``, defaults to
            the AnnData object used to initialize the model.
        indices
            Indices of cells in adata to use. If ``None``, all cells are used.
        gene_list
            Return frequencies of expression for a subset of genes. This can save memory when
            working with large datasets, and few genes are of interest.
        n_samples
            Number of posterior samples to use for estimation.
        batch_size
            Minibatch size for data loading into the model. Defaults to
            `scvi.settings.batch_size`.
        return_mean
            Whether to return the mean of the samples.
        return_numpy
            Return a :class:`~numpy.ndarray` instead of a :class:`~pandas.DataFrame`. DataFrame
            includes gene names as columns. If either ``n_samples=1`` or ``return_mean=True``,
            defaults to ``False``. Otherwise, it defaults to ``True``.

        Returns
        -------
        If ``n_samples`` > 1 and ``return_mean`` is ``False``, then the shape is
        ``(samples, cells, genes)``. Otherwise, the shape is ``(cells, genes)``. In this case,
        the return type is :class:`~pandas.DataFrame` unless ``return_numpy`` is ``True``.
        """
        adata = self._validate_anndata(adata)

        scdl = self._make_data_loader(adata=adata, indices=indices, batch_size=batch_size)

        if gene_list is None:
            gene_mask = slice(None)
        else:
            all_genes = adata.var_names
            gene_mask = [True if gene in gene_list else False for gene in all_genes]

        if n_samples > 1 and return_mean is False:
            if return_numpy is False:
                warnings.warn(
                    "return_numpy must be True if n_samples > 1 and return_mean is False, "
                    "returning np.ndarray",
                    UserWarning,
                    stacklevel=settings.warnings_stacklevel,
                )
            return_numpy = True
        if indices is None:
            indices = np.arange(adata.n_obs)

        fits_s = []
        fits_u = []
        for tensors in scdl:
            minibatch_samples_s = []
            minibatch_samples_u = []
            for _, generative_outputs, k in self._iter_posterior_samples(
                tensors, n_samples, generative_kwargs={"latent_dim": restrict_to_latent_dim}
            ):
                # ``generative`` already evaluates ``get_px`` with the same arguments.
                fit_s = generative_outputs["mixture_dist_s"].mean[..., gene_mask]
                fit_u = generative_outputs["mixture_dist_u"].mean[..., gene_mask]
                minibatch_samples_s.append(self._split_samples(fit_s, k))
                minibatch_samples_u.append(self._split_samples(fit_u, k))

            # samples by cells by genes
            fits_s.append(np.concatenate(minibatch_samples_s, axis=0))
            if return_mean:
                # mean over samples axis
                fits_s[-1] = np.mean(fits_s[-1], axis=0)
            # samples by cells by genes
            fits_u.append(np.concatenate(minibatch_samples_u, axis=0))
            if return_mean:
                # mean over samples axis
                fits_u[-1] = np.mean(fits_u[-1], axis=0)

        if n_samples > 1:
            # The -2 axis correspond to cells.
            fits_s = np.concatenate(fits_s, axis=-2)
            fits_u = np.concatenate(fits_u, axis=-2)
        else:
            fits_s = np.concatenate(fits_s, axis=0)
            fits_u = np.concatenate(fits_u, axis=0)

        if return_numpy is None or return_numpy is False:
            df_s = pd.DataFrame(
                fits_s,
                columns=adata.var_names[gene_mask],
                index=adata.obs_names[indices],
            )
            df_u = pd.DataFrame(
                fits_u,
                columns=adata.var_names[gene_mask],
                index=adata.obs_names[indices],
            )
            return df_s, df_u
        else:
            return fits_s, fits_u

    @torch.inference_mode()
    def get_gene_likelihood(
        self,
        adata: AnnData | None = None,
        indices: Sequence[int] | None = None,
        gene_list: Sequence[str] | None = None,
        n_samples: int = 1,
        batch_size: int | None = None,
        return_mean: bool = True,
        return_numpy: bool | None = None,
    ) -> np.ndarray | pd.DataFrame:
        r"""Returns the likelihood per gene. Higher is better.

        This is denoted as :math:`\rho_n` in the scVI paper.

        Parameters
        ----------
        adata
            AnnData object with equivalent structure to initial AnnData. If ``None``, defaults to
            the AnnData object used to initialize the model.
        indices
            Indices of cells in adata to use. If ``None``, all cells are used.
        transform_batch
            Batch to condition on. One of the following:

            * ``None``: the real observed batch is used.
            * ``int``: batch transform_batch is used.
        gene_list
            Return frequencies of expression for a subset of genes. This can save memory when
            working with large datasets, and few genes are of interest.
        library_size
            Scale the expression frequencies to a common library size. This allows gene expression
            levels to be interpreted on a common scale of relevant magnitude. If set to
            ``"latent"``, use the latent library size.
        n_samples
            Number of posterior samples to use for estimation.
        batch_size
            Minibatch size for data loading into the model. Defaults to
            `scvi.settings.batch_size`.
        return_mean
            Whether to return the mean of the samples.
        return_numpy
            Return a :class:`~numpy.ndarray` instead of a :class:`~pandas.DataFrame`. DataFrame
            includes gene names as columns. If either ``n_samples=1`` or ``return_mean=True``,
            defaults to ``False``. Otherwise, it defaults to ``True``.

        Returns
        -------
        If ``n_samples`` > 1 and ``return_mean`` is ``False``, then the shape is
        ``(samples, cells, genes)``. Otherwise, the shape is ``(cells, genes)``. In this case,
        the return type is :class:`~pandas.DataFrame` unless ``return_numpy`` is ``True``.
        """
        adata = self._validate_anndata(adata)
        scdl = self._make_data_loader(adata=adata, indices=indices, batch_size=batch_size)

        if gene_list is None:
            gene_mask = slice(None)
        else:
            all_genes = adata.var_names
            gene_mask = [True if gene in gene_list else False for gene in all_genes]

        if n_samples > 1 and return_mean is False:
            if return_numpy is False:
                warnings.warn(
                    "return_numpy must be True if n_samples > 1 and return_mean is False, "
                    "returning np.ndarray",
                    UserWarning,
                    stacklevel=settings.warnings_stacklevel,
                )
            return_numpy = True
        if indices is None:
            indices = np.arange(adata.n_obs)

        rls = []
        for tensors in scdl:
            minibatch_samples = []
            spliced = tensors[VELOVI_REGISTRY_KEYS.X_KEY]
            unspliced = tensors[VELOVI_REGISTRY_KEYS.U_KEY]
            for _, generative_outputs, k in self._iter_posterior_samples(tensors, n_samples):
                # ``generative`` already evaluates ``get_px`` with the same arguments.
                mixture_dist_s = generative_outputs["mixture_dist_s"]
                mixture_dist_u = generative_outputs["mixture_dist_u"]
                device = generative_outputs["px_pi"].device
                reconst_loss_s = -mixture_dist_s.log_prob(spliced.to(device).repeat(k, 1))
                reconst_loss_u = -mixture_dist_u.log_prob(unspliced.to(device).repeat(k, 1))
                output = -(reconst_loss_s + reconst_loss_u)
                output = output[..., gene_mask]
                minibatch_samples.append(self._split_samples(output, k))
            # samples by cells by genes
            rls.append(np.concatenate(minibatch_samples, axis=0))
            if return_mean:
                rls[-1] = np.mean(rls[-1], axis=0)

        rls = np.concatenate(rls, axis=0)
        return rls

    @torch.inference_mode()
    def get_rates(self):
        """Return the learned splicing, degradation, and transcription rates.

        Returns
        -------
        dict with keys ``"beta"`` (splicing), ``"gamma"`` (degradation),
        ``"alpha"`` (transcription on-state), ``"alpha_1"`` (transcription off-state),
        and ``"lambda_alpha"`` (switching rate), each as a numpy array of shape
        ``(n_genes,)``.
        """
        gamma, beta, alpha, alpha_1, lambda_alpha = self.module._get_rates()

        return {
            "beta": beta.cpu().numpy(),
            "gamma": gamma.cpu().numpy(),
            "alpha": alpha.cpu().numpy(),
            "alpha_1": alpha_1.cpu().numpy(),
            "lambda_alpha": lambda_alpha.cpu().numpy(),
        }

    @classmethod
    @setup_anndata_dsp.dedent
    def setup_anndata(
        cls,
        adata: AnnData,
        spliced_layer: str,
        unspliced_layer: str,
        **kwargs,
    ) -> AnnData | None:
        """%(summary)s.

        Parameters
        ----------
        %(param_adata)s
        spliced_layer
            Layer in adata with spliced normalized expression.
        unspliced_layer
            Layer in adata with unspliced normalized expression.

        Returns
        -------
        %(returns)s
        """
        setup_method_args = cls._get_setup_method_args(**locals())
        anndata_fields = [
            LayerField(VELOVI_REGISTRY_KEYS.X_KEY, spliced_layer, is_count_data=False),
            LayerField(VELOVI_REGISTRY_KEYS.U_KEY, unspliced_layer, is_count_data=False),
        ]
        adata_manager = AnnDataManager(fields=anndata_fields, setup_method_args=setup_method_args)
        adata_manager.register_fields(adata, **kwargs)
        cls.register_manager(adata_manager)

    @torch.inference_mode()
    def get_directional_uncertainty(
        self,
        adata: AnnData | None = None,
        n_samples: int = 50,
        gene_list: Iterable[str] = None,
        n_jobs: int = -1,
    ):
        """Compute directional uncertainty of RNA velocity.

        Estimates the uncertainty of the velocity vector direction for each cell
        by sampling from the posterior and computing pairwise cosine similarities.

        Parameters
        ----------
        adata
            AnnData object. If ``None``, uses the AnnData passed during model initialization.
        n_samples
            Number of posterior samples for estimating uncertainty.
        gene_list
            List of genes to use. If ``None``, uses all genes.
        n_jobs
            Unused. Kept for backwards compatibility; the statistics are now computed with
            vectorized tensor operations, minibatch by minibatch, on the model device.

        Returns
        -------
        Tuple of (DataFrame of directional statistics per cell, cosine similarity matrix).
        """
        adata = self._validate_anndata(adata)

        # As before, velocities are sampled for the AnnData the model was set up with (the
        # equivalent of ``self.get_velocity(n_samples=n_samples, return_mean=False,
        # gene_list=gene_list)``), but statistics are computed per minibatch on the model
        # device instead of materializing all (n_samples, n_cells, n_genes) velocities on the
        # host.
        model_adata = self._validate_anndata(None)
        scdl = self._make_data_loader(adata=model_adata)
        if gene_list is None:
            gene_mask = slice(None)
        else:
            gene_mask = [gene in gene_list for gene in model_adata.var_names]

        logger.info("Sampling from model and computing the uncertainties...")
        stats = []
        for tensors, velo in self._iter_velocity_minibatches(
            scdl, n_samples, velo_statistic="mean", velo_mode="spliced", gene_mask=gene_mask
        ):
            # clip to minus spliced value, as ``get_velocity(clip=True)``
            spliced = tensors[VELOVI_REGISTRY_KEYS.X_KEY].to(velo.device)[..., gene_mask]
            velo = torch.maximum(velo, -spliced.to(velo.dtype))
            stats.append({k: v.cpu() for k, v in _directional_statistics(velo).items()})

        df, cosine_sims = _directional_statistics_to_frame(stats, n_cells=adata.n_obs)
        df.index = adata.obs_names

        return df, cosine_sims

    def get_permutation_scores(
        self, labels_key: str, adata: AnnData | None = None
    ) -> tuple[pd.DataFrame, AnnData]:
        """Compute permutation scores.

        Parameters
        ----------
        labels_key
            Key in ``adata.obs`` encoding cell types.
        adata
            AnnData object with equivalent structure to initial AnnData. If ``None``, defaults to
            the AnnData object used to initialize the model.

        Returns
        -------
        Tuple of DataFrame and AnnData. DataFrame is genes by cell types with the score
        per cell type. AnnData is the permutated version of the original AnnData.
        """
        adata = self._validate_anndata(adata)
        adata_manager = self.get_anndata_manager(adata)
        if labels_key not in adata.obs:
            raise ValueError(f"{labels_key} not found in adata.obs")

        # shuffle spliced then unspliced (a single copy of the AnnData)
        bdata = self._shuffle_layer_celltype(
            adata_manager,
            labels_key,
            (VELOVI_REGISTRY_KEYS.X_KEY, VELOVI_REGISTRY_KEYS.U_KEY),
        )
        bdata_manager = self.get_anndata_manager(bdata)

        ms_ = adata_manager.get_from_registry(VELOVI_REGISTRY_KEYS.X_KEY)
        mu_ = adata_manager.get_from_registry(VELOVI_REGISTRY_KEYS.U_KEY)

        ms_p = bdata_manager.get_from_registry(VELOVI_REGISTRY_KEYS.X_KEY)
        mu_p = bdata_manager.get_from_registry(VELOVI_REGISTRY_KEYS.U_KEY)

        spliced_, unspliced_ = self.get_expression_fit(adata, n_samples=10)
        root_squared_error = np.abs(spliced_ - ms_)
        root_squared_error += np.abs(unspliced_ - mu_)

        spliced_p, unspliced_p = self.get_expression_fit(bdata, n_samples=10)
        root_squared_error_p = np.abs(spliced_p - ms_p)
        root_squared_error_p += np.abs(unspliced_p - mu_p)

        celltypes = np.unique(adata.obs[labels_key])

        dynamical_df = pd.DataFrame(
            index=adata.var_names,
            columns=celltypes,
            data=np.zeros((adata.shape[1], len(celltypes))),
        )
        N = 200
        labels = adata.obs[labels_key].to_numpy()
        error_p = np.asarray(root_squared_error_p)
        error = np.asarray(root_squared_error)
        for ct in celltypes:
            mask = labels == ct
            # one t-test per gene, vectorized over genes
            dynamical_df.loc[:, ct] = ttest_ind(error_p[mask][:N], error[mask][:N], axis=0)[0]

        return dynamical_df, bdata

    def _shuffle_layer_celltype(
        self,
        adata_manager: AnnDataManager,
        labels_key: str,
        registry_key: str | Sequence[str],
    ) -> AnnData:
        """Shuffle cells within cell types for each gene.

        ``registry_key`` may be a sequence of keys; they are shuffled one after the other on a
        single copy of the AnnData (same random stream as shuffling them on successive copies).
        """
        from scvi.data._constants import _SCVI_UUID_KEY

        registry_keys = [registry_key] if isinstance(registry_key, str) else list(registry_key)

        bdata = adata_manager.adata.copy()
        labels = bdata.obs[labels_key]
        del bdata.uns[_SCVI_UUID_KEY]
        self._validate_anndata(bdata)
        bdata_manager = self.get_anndata_manager(bdata)

        for key in registry_keys:
            # get registry info to later set data back in bdata
            # in a way that doesn't require actual knowledge of location
            unspliced = bdata_manager.get_from_registry(key)
            u_registry = bdata_manager.data_registry[key]
            attr_name = u_registry.attr_name
            attr_key = u_registry.attr_key

            for lab in np.unique(labels):
                mask = np.asarray(labels == lab)
                unspliced_ct = unspliced[mask].copy()
                unspliced_ct = np.apply_along_axis(np.random.permutation, axis=0, arr=unspliced_ct)
                unspliced[mask] = unspliced_ct
            # e.g., if using adata.X
            if attr_key is None:
                setattr(bdata, attr_name, unspliced)
            # e.g., if using a layer
            elif attr_key is not None:
                attribute = getattr(bdata, attr_name)
                attribute[attr_key] = unspliced
                setattr(bdata, attr_name, attribute)

        return bdata


def _directional_statistics(velocities: torch.Tensor) -> dict[str, torch.Tensor]:
    """Directional statistics of posterior velocity samples, vectorized over cells.

    Parameters
    ----------
    velocities
        Tensor of shape ``(n_samples, n_cells, n_genes)``.

    Returns
    -------
    Dictionary of tensors: ``"cosine_sims"`` of shape ``(n_cells, n_samples)``, and per-cell
    ``"directional_cosine_sim_variance"``, ``"directional_cosine_sim_difference"``,
    ``"directional_variance"``, ``"directional_difference"`` and
    ``"directional_cosine_sim_mean"`` (each of shape ``(n_cells,)``). Same definitions as
    :func:`_directional_statistics_per_cell`.
    """

    def _centered_unit(v: torch.Tensor) -> torch.Tensor:
        v = v - v.mean(dim=-1, keepdim=True)
        return v / torch.linalg.vector_norm(v, dim=-1, keepdim=True)

    mean_velocity = _centered_unit(velocities.mean(dim=0))  # (n_cells, n_genes)
    samples = _centered_unit(velocities)  # (n_samples, n_cells, n_genes)
    cosine_sims = (samples * mean_velocity).sum(-1).clamp(-1.0, 1.0).T  # (n_cells, n_samples)
    angles = torch.arccos(cosine_sims)

    def _spread(x: torch.Tensor) -> torch.Tensor:
        q = torch.quantile(x, torch.tensor([0.05, 0.95], dtype=x.dtype, device=x.device), dim=1)
        return q[1] - q[0]

    return {
        "cosine_sims": cosine_sims,
        "directional_cosine_sim_variance": cosine_sims.var(dim=1, unbiased=False),
        "directional_cosine_sim_difference": _spread(cosine_sims),
        "directional_variance": angles.var(dim=1, unbiased=False),
        "directional_difference": _spread(angles),
        "directional_cosine_sim_mean": cosine_sims.mean(dim=1),
    }


def _directional_statistics_to_frame(
    stats: list[dict[str, torch.Tensor]], n_cells: int
) -> tuple[pd.DataFrame, np.ndarray]:
    """Concatenate per-minibatch :func:`_directional_statistics` outputs."""
    columns = [
        "directional_variance",
        "directional_difference",
        "directional_cosine_sim_variance",
        "directional_cosine_sim_difference",
        "directional_cosine_sim_mean",
    ]
    df = pd.DataFrame(index=np.arange(n_cells))
    for col in columns:
        df[col] = np.concatenate([st[col].numpy() for st in stats]).astype(np.float64)
    # cells by samples
    cosine_sims = np.concatenate([st["cosine_sims"].numpy() for st in stats], axis=0)
    return df, cosine_sims


def _directional_statistics_per_cell(
    tensor: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Directional statistics of one cell (reference implementation, not used internally).

    Parameters
    ----------
    tensor
        Shape of samples by genes for a given cell.
    """
    n_samples = tensor.shape[0]
    # over samples axis
    mean_velocity_of_cell = tensor.mean(0)
    cosine_sims = [_cosine_sim(tensor[i, :], mean_velocity_of_cell) for i in range(n_samples)]
    angle_samples = [np.arccos(el) for el in cosine_sims]
    return (
        cosine_sims,
        np.var(cosine_sims),
        np.percentile(cosine_sims, 95) - np.percentile(cosine_sims, 5),
        np.var(angle_samples),
        np.percentile(angle_samples, 95) - np.percentile(angle_samples, 5),
        np.mean(cosine_sims),
    )


def _centered_unit_vector(vector: np.ndarray) -> np.ndarray:
    """Returns the centered unit vector of the vector."""
    vector = vector - np.mean(vector)
    return vector / np.linalg.norm(vector)


def _cosine_sim(v1: np.ndarray, v2: np.ndarray) -> np.ndarray:
    """Returns cosine similarity of the vectors."""
    v1_u = _centered_unit_vector(v1)
    v2_u = _centered_unit_vector(v2)
    return np.clip(np.dot(v1_u, v2_u), -1.0, 1.0)
