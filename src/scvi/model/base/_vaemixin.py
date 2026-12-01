from __future__ import annotations

import logging
import warnings
from typing import TYPE_CHECKING

import torch

from scvi import settings
from scvi.data._utils import _validate_adata_dataloader_input
from scvi.utils import unsupported_if_adata_minified

if TYPE_CHECKING:
    from collections.abc import Iterator, Sequence

    import numpy.typing as npt
    from anndata import AnnData
    from torch import Tensor
    from torch.distributions import Distribution

    from scvi._types import AnnOrMuData


logger = logging.getLogger(__name__)

# Number of Monte Carlo samples per forward pass used by default for the marginal log-likelihood
# on CUDA devices (upper bound, see ``VAEMixin.get_marginal_ll``).
_MAX_MC_SAMPLES_PER_PASS_CUDA = 25


def _supports_multi_sample_marginal_ll(module) -> bool:
    """Whether ``module.marginal_ll`` is known to support ``n_mc_samples_per_pass > 1``.

    Only the :class:`~scvi.module.VAE` implementation is known to: subclasses that override
    parts of the computation (e.g., the generative model or the loss) may not handle a samples
    dimension, and keep the default of one sample per pass.
    """
    from scvi.module import VAE

    cls = type(module)
    return isinstance(module, VAE) and all(
        getattr(cls, name, None) is getattr(VAE, name)
        for name in ("marginal_ll", "forward", "inference", "generative", "loss")
    )


def _get_minibatch_size(tensors) -> int | None:
    """Number of observations in a minibatch of tensors, ``None`` if it cannot be determined."""
    if not isinstance(tensors, dict):
        return None
    for value in tensors.values():
        if isinstance(value, torch.Tensor) and value.ndim > 0:
            return int(value.shape[0])
    return None


class VAEMixin:
    """Universal variational auto-encoder (VAE) methods."""

    @torch.inference_mode()
    @unsupported_if_adata_minified
    def get_elbo(
        self,
        adata: AnnData | None = None,
        indices: Sequence[int] | None = None,
        batch_size: int | None = None,
        dataloader: Iterator[dict[str, Tensor | None]] | None = None,
        return_mean: bool = True,
        data_loader_kwargs: dict | None = None,
        **kwargs,
    ) -> float:
        """Compute the evidence lower bound (ELBO) on the data.

        The ELBO is the reconstruction error plus the Kullback-Leibler (KL) divergences between the
        variational distributions and the priors. It is different from the marginal log-likelihood;
        specifically, it is a lower bound on the marginal log-likelihood plus a term that is
        constant with respect to the variational distribution. It still gives good insights on the
        modeling of the data and is fast to compute.

        Parameters
        ----------
        adata
            :class:`~anndata.AnnData` object with :attr:`~anndata.AnnData.var_names` in the same
            order as the ones used to train the model. If ``None`` and ``dataloader`` is also
            ``None``, it defaults to the object used to initialize the model.
        indices
            Indices of observations in ``adata`` to use. If ``None``, defaults to all observations.
            Ignored if ``dataloader`` is not ``None``.
        batch_size
            Minibatch size for the forward pass. If ``None``, defaults to
            ``scvi.settings.batch_size``. Ignored if ``dataloader`` is not ``None``.
        dataloader
            An iterator over minibatches of data on which to compute the metric. The minibatches
            should be formatted as a dictionary of :class:`~torch.Tensor` with keys as expected by
            the model. If ``None``, a dataloader is created from ``adata``.
        return_mean
            Whether to return the mean of the ELBO or the ELBO for each observation.
        data_loader_kwargs
            Keyword args for data loader, in dict form.
        **kwargs
            Additional keyword arguments to pass into the forward method of the module.

        Returns
        -------
        Evidence lower bound (ELBO) of the data.

        Notes
        -----
        This is not the negative ELBO, so higher is better.
        """
        from scvi.model.base._log_likelihood import compute_elbo

        _validate_adata_dataloader_input(self, adata, dataloader)

        if dataloader is None:
            adata = self._validate_anndata(adata)
            data_loader_kwargs = data_loader_kwargs or {}
            dataloader = self._make_data_loader(
                adata=adata, indices=indices, batch_size=batch_size, **data_loader_kwargs
            )
        else:
            for param in [indices, batch_size]:
                if param is not None:
                    warnings.warn(
                        f"Using {param} after custom Dataloader was initialize is redundant, "
                        f"please re-initialize with selected {param}",
                        UserWarning,
                        stacklevel=settings.warnings_stacklevel,
                    )

        return -compute_elbo(self.module, dataloader, return_mean=return_mean, **kwargs)

    @torch.inference_mode()
    @unsupported_if_adata_minified
    def get_marginal_ll(
        self,
        adata: AnnData | None = None,
        indices: Sequence[int] | None = None,
        n_mc_samples: int = 1_000,
        batch_size: int | None = None,
        return_mean: bool = True,
        dataloader: Iterator[dict[str, Tensor | None]] = None,
        data_loader_kwargs: dict | None = None,
        **kwargs,
    ) -> float | Tensor:
        """Compute the marginal log-likehood of the data.

        The computation here is a biased estimator of the marginal log-likelihood of the data.

        Parameters
        ----------
        adata
            :class:`~anndata.AnnData` object with :attr:`~anndata.AnnData.var_names` in the same
            order as the ones used to train the model. If ``None`` and ``dataloader`` is also
            ``None``, it defaults to the object used to initialize the model.
        indices
            Indices of observations in ``adata`` to use. If ``None``, defaults to all observations.
            Ignored if ``dataloader`` is not ``None``.
        n_mc_samples
            Number of Monte Carlo samples to use for the estimator. Passed into the module's
            ``marginal_ll`` method.
        batch_size
            Minibatch size for the forward pass. If ``None``, defaults to
            ``scvi.settings.batch_size``. Ignored if ``dataloader`` is not ``None``.
        return_mean
            Whether to return the mean of the marginal log-likelihood or the marginal-log
            likelihood for each observation.
        dataloader
            An iterator over minibatches of data on which to compute the metric. The minibatches
            should be formatted as a dictionary of :class:`~torch.Tensor` with keys as expected by
            the model. If ``None``, a dataloader is created from ``adata``.
        data_loader_kwargs
            Keyword args for data loader, in dict form.
        **kwargs
            Additional keyword arguments to pass into the module's ``marginal_ll`` method.

        Returns
        -------
        If ``True``, returns the mean marginal log-likelihood. Otherwise returns a tensor of shape
        ``(n_obs,)`` with the marginal log-likelihood for each observation.

        Notes
        -----
        This is not the negative log-likelihood, so higher is better.
        """
        from numpy import average, mean

        if not hasattr(self.module, "marginal_ll"):
            raise NotImplementedError(
                "The model's module must implement `marginal_ll` to compute the marginal "
                "log-likelihood."
            )
        else:
            _validate_adata_dataloader_input(self, adata, dataloader)

        if dataloader is None:
            adata = self._validate_anndata(adata)
            data_loader_kwargs = data_loader_kwargs or {}
            dataloader = self._make_data_loader(
                adata=adata, indices=indices, batch_size=batch_size, **data_loader_kwargs
            )
        else:
            for param in [indices, batch_size]:
                if param is not None:
                    warnings.warn(
                        f"Using {param} after custom Dataloader was initialize is redundant, "
                        f"please re-initialize with selected {param}",
                        UserWarning,
                        stacklevel=settings.warnings_stacklevel,
                    )

        if (
            "n_mc_samples_per_pass" not in kwargs
            and getattr(self.device, "type", None) == "cuda"
            and _supports_multi_sample_marginal_ll(self.module)
        ):
            # A single Monte Carlo sample per forward pass is the fastest option on CPU, but is
            # much slower than batching the samples on a GPU. Only divisors of ``n_mc_samples``
            # are used so that exactly ``n_mc_samples`` samples are drawn.
            kwargs["n_mc_samples_per_pass"] = max(
                d for d in range(1, _MAX_MC_SAMPLES_PER_PASS_CUDA + 1) if n_mc_samples % d == 0
            )

        log_likelihoods: list[float | Tensor] = []
        n_obs_per_minibatch: list[int] = []
        for tensors in dataloader:
            log_likelihoods.append(
                self.module.marginal_ll(
                    tensors, n_mc_samples=n_mc_samples, return_mean=return_mean, **kwargs
                )
            )
            n_obs_per_minibatch.append(_get_minibatch_size(tensors))

        if return_mean:
            if any(n is None for n in n_obs_per_minibatch):
                return mean(log_likelihoods)
            # weight minibatch means by their size, the last minibatch is usually smaller
            try:
                values = [float(ll) for ll in log_likelihoods]
            except (TypeError, ValueError):
                return mean(log_likelihoods)
            return average(values, weights=n_obs_per_minibatch)
        else:
            return torch.cat(log_likelihoods, dim=0)

    @torch.inference_mode()
    @unsupported_if_adata_minified
    def get_reconstruction_error(
        self,
        adata: AnnData | None = None,
        indices: Sequence[int] | None = None,
        batch_size: int | None = None,
        dataloader: Iterator[dict[str, Tensor | None]] | None = None,
        return_mean: bool = True,
        data_loader_kwargs: dict | None = None,
        **kwargs,
    ) -> dict[str, float]:
        r"""Compute the reconstruction error on the data.

        The reconstruction error is the negative log likelihood of the data given the latent
        variables. It is different from the marginal log-likelihood, but still gives good insights
        on the modeling of the data and is fast to compute. This is typically written as
        :math:`p(x \mid z)`, the likelihood term given one posterior sample.

        Parameters
        ----------
        adata
            :class:`~anndata.AnnData` object with :attr:`~anndata.AnnData.var_names` in the same
            order as the ones used to train the model. If ``None`` and ``dataloader`` is also
            ``None``, it defaults to the object used to initialize the model.
        indices
            Indices of observations in ``adata`` to use. If ``None``, defaults to all observations.
            Ignored if ``dataloader`` is not ``None``
        batch_size
            Minibatch size for the forward pass. If ``None``, defaults to
            ``scvi.settings.batch_size``. Ignored if ``dataloader`` is not ``None``
        dataloader
            An iterator over minibatches of data on which to compute the metric. The minibatches
            should be formatted as a dictionary of :class:`~torch.Tensor` with keys as expected by
            the model. If ``None``, a dataloader is created from ``adata``.
        return_mean
            Whether to return the mean reconstruction loss or the reconstruction loss
            for each observation.
        data_loader_kwargs
            Keyword args for data loader, in dict form.
        **kwargs
            Additional keyword arguments to pass into the forward method of the module.

        Returns
        -------
        Reconstruction error for the data.

        Notes
        -----
        This is not the negative reconstruction error, so higher is better.
        """
        from scvi.model.base._log_likelihood import compute_reconstruction_error

        _validate_adata_dataloader_input(self, adata, dataloader)

        if dataloader is None:
            adata = self._validate_anndata(adata)
            data_loader_kwargs = data_loader_kwargs or {}
            dataloader = self._make_data_loader(
                adata=adata, indices=indices, batch_size=batch_size, **data_loader_kwargs
            )
        else:
            for param in [indices, batch_size]:
                if param is not None:
                    warnings.warn(
                        f"Using {param} after custom Dataloader was initialize is redundant, "
                        f"please re-initialize with selected {param}",
                        UserWarning,
                        stacklevel=settings.warnings_stacklevel,
                    )

        return compute_reconstruction_error(
            self.module, dataloader, return_mean=return_mean, **kwargs
        )

    @torch.inference_mode()
    def get_latent_representation(
        self,
        adata: AnnData | None = None,
        indices: Sequence[int] | None = None,
        give_mean: bool = True,
        mc_samples: int = 5_000,
        batch_size: int | None = None,
        return_dist: bool = False,
        dataloader: Iterator[dict[str, Tensor | None]] = None,
        **data_loader_kwargs,
    ) -> npt.NDArray | tuple[npt.NDArray, npt.NDArray]:
        """Compute the latent representation of the data.

        This is typically denoted as :math:`z_n`.

        Parameters
        ----------
        adata
            :class:`~anndata.AnnData` object with :attr:`~anndata.AnnData.var_names` in the same
            order as the ones used to train the model. If ``None`` and ``dataloader`` is also
            ``None``, it defaults to the object used to initialize the model.
        indices
            Indices of observations in ``adata`` to use. If ``None``, defaults to all observations.
            Ignored if ``dataloader`` is not ``None``
        give_mean
            If ``True``, returns the mean of the latent distribution. If ``False``, returns an
            estimate of the mean using ``mc_samples`` Monte Carlo samples.
        mc_samples
            Number of Monte Carlo samples to use for the estimator for distributions with no
            closed-form mean (e.g., the logistic normal distribution). Not used if ``give_mean`` is
            ``True`` or if ``return_dist`` is ``True``.
        batch_size
            Minibatch size for the forward pass. If ``None``, defaults to
            ``scvi.settings.batch_size``. Ignored if ``dataloader`` is not ``None``
        return_dist
            If ``True``, returns the mean and variance of the latent distribution. Otherwise,
            returns the mean of the latent distribution.
        dataloader
            An iterator over minibatches of data on which to compute the metric. The minibatches
            should be formatted as a dictionary of :class:`~torch.Tensor` with keys as expected by
            the model. If ``None``, a dataloader is created from ``adata``.
        **data_loader_kwargs
            Keyword args for data loader.

        Returns
        -------
        An array of shape ``(n_obs, n_latent)`` if ``return_dist`` is ``False``. Otherwise, returns
        a tuple of arrays ``(n_obs, n_latent)`` with the mean and variance of the latent
        distribution.
        """
        from torch.distributions import Normal
        from torch.nn.functional import softmax

        from scvi.module._constants import MODULE_KEYS

        self._check_if_trained(warn=False)
        _validate_adata_dataloader_input(self, adata, dataloader)

        if dataloader is None:
            adata = self._validate_anndata(adata)
            dataloader = self._make_data_loader(
                adata=adata, indices=indices, batch_size=batch_size, **data_loader_kwargs
            )
        else:
            for param in [indices, batch_size]:
                if param is not None:
                    warnings.warn(
                        f"Using {param} after custom Dataloader was initialize is redundant, "
                        f"please re-initialize with selected {param}",
                        UserWarning,
                        stacklevel=settings.warnings_stacklevel,
                    )

        zs: list[Tensor] = []
        qz_means: list[Tensor] = []
        qz_vars: list[Tensor] = []
        for tensors in dataloader:
            outputs: dict[str, Tensor | Distribution | None] = self.module.inference(
                **self.module._get_inference_input(tensors)
            )

            if MODULE_KEYS.QZ_KEY in outputs:
                qz: Distribution = outputs.get(MODULE_KEYS.QZ_KEY)
                qzm: Tensor = qz.loc
                qzv: Tensor = qz.scale.square()
            else:
                qzm: Tensor = outputs.get(MODULE_KEYS.QZM_KEY)
                qzv: Tensor = outputs.get(MODULE_KEYS.QZV_KEY)
                qz: Distribution = Normal(qzm, qzv.sqrt())

            if return_dist:
                qz_means.append(qzm.cpu())
                qz_vars.append(qzv.cpu())
                continue

            z: Tensor = qzm if give_mean else outputs.get(MODULE_KEYS.Z_KEY)

            if give_mean and getattr(self.module, "latent_distribution", None) == "ln":
                samples = qz.sample([mc_samples])
                z = softmax(samples, dim=-1).mean(dim=0)

            zs.append(z.cpu())

        if return_dist:
            return torch.cat(qz_means).numpy(), torch.cat(qz_vars).numpy()
        else:
            return torch.cat(zs).numpy()

    @torch.inference_mode()
    def get_aggregated_posterior(
        self,
        adata: AnnOrMuData | None = None,
        indices: Sequence[int] | None = None,
        batch_size: int | None = None,
        dof: float | None = 3.0,
    ) -> torch.distributions.Distribution:
        """Compute the aggregated posterior over the ``u`` latent representations.

        Parameters
        ----------
        adata
            AnnData object to use. Defaults to the AnnData object used to initialize the model.
        indices
            Indices of cells to use.
        batch_size
            Batch size to use for computing the latent representation.
        dof
            Degrees of freedom for the Student's t-distribution components.
            If ``None``, components are Normal.

        Returns
        -------
        A mixture distribution of the aggregated posterior.
        """
        import numpy as np
        import torch.distributions as dist

        self._check_if_trained(warn=False)
        adata = self._validate_anndata(adata)

        if indices is None or indices.shape[0] == 0:
            indices = np.arange(adata.n_obs)

        dataloader = self._make_data_loader(adata=adata, indices=indices, batch_size=batch_size)
        qu_loc, qu_var = self.get_latent_representation(
            batch_size=batch_size, return_dist=True, dataloader=dataloader, give_mean=True
        )

        qu_loc = torch.tensor(qu_loc, device=self.device)  # (n_cells, n_latent_u)
        qu_var = torch.tensor(qu_var, device=self.device)
        qu_scale = torch.sqrt(qu_var)

        if dof is None:
            components = dist.Normal(qu_loc, qu_scale)
        else:
            components = dist.StudentT(dof, qu_loc, qu_scale)
        return dist.MixtureSameFamily(
            dist.Categorical(logits=torch.ones(qu_loc.shape[0], device=self.device)),
            dist.Independent(components, 1),
        )

    @torch.inference_mode()
    def differential_abundance(
        self,
        adata: AnnOrMuData | None = None,
        adata_sub: AnnOrMuData | None = None,
        sample_key: str | None = None,
        batch_size: int = 128,
        num_cells_posterior: int | None = None,
        dof: float | None = None,
        dataloader: Iterator[dict[str, Tensor | None]] | None = None,
    ):
        """Compute the differential abundance between samples.

        Computes the log probabilities of each sample conditioned on the estimated
        aggregate posterior distribution of each cell.

        Parameters
        ----------
        adata
            The full data object used to compute each aggregated posterior.
            Defaults to the AnnData object used to initialize the model.
        adata_sub
            The data object to compute the differential abundance for.
            For very large datasets, this should be used to pass in a subset of the full data
            object. The aggregated posteriors are still computed from the full data object.
            The resulting log_probs matrix is stored in adata_sub.obsm
        sample_key
            Key for the sample covariate.
        batch_size
            Minibatch size for computing the differential abundance.
        num_cells_posterior
            Maximum number of cells used to compute aggregated posterior for each sample.
        dof
            Degrees of freedom for the Student's t-distribution components for aggregated
            posterior. If ``None``, components are Normal.
        dataloader
            Inference dataloader to materialize when the model was initialized without AnnData.
        """
        import numpy as np
        import pandas as pd
        from tqdm import tqdm

        if adata is None and self.adata is None:
            if dataloader is None:
                raise ValueError("Pass `adata` or an inference dataloader.")
            obs = self._collect_obs_from_dataloader(dataloader)
            if sample_key is None:
                raise ValueError("`sample_key` must be provided when using a dataloader.")

            us = self.get_latent_representation(dataloader=dataloader, batch_size=batch_size)
            unique_samples = obs[sample_key].unique()
            log_probs = []
            for sample_name in tqdm(unique_samples):
                indices = np.where(obs[sample_key] == sample_name)[0]
                if num_cells_posterior is not None and num_cells_posterior < indices.shape[0]:
                    indices = np.random.choice(indices, num_cells_posterior, replace=False)
                sample_u = us[indices]
                mean = torch.tensor(sample_u.mean(axis=0), device=self.device, dtype=torch.float32)
                scale = torch.tensor(
                    sample_u.std(axis=0) + 1e-3,
                    device=self.device,
                    dtype=torch.float32,
                )
                ap = torch.distributions.Independent(torch.distributions.Normal(mean, scale), 1)
                log_probs.append(
                    ap.log_prob(torch.tensor(us, device=self.device)).detach().cpu().numpy()
                )

            log_probs = np.array(log_probs).T
            log_probs_df = pd.DataFrame(
                data=log_probs,
                index=np.arange(us.shape[0]),
                columns=unique_samples,
            )
            self._da_log_probs = log_probs_df
            return log_probs_df

        adata = self._validate_anndata(adata)
        if adata_sub is None:
            adata_sub = adata
        else:
            adata_sub = self._validate_anndata(adata_sub)

        adata_dataloader = self._make_data_loader(adata=adata_sub, batch_size=batch_size)
        us = self.get_latent_representation(
            batch_size=batch_size, dataloader=adata_dataloader, give_mean=True
        )
        dataloader = torch.utils.data.DataLoader(us, batch_size=batch_size)
        unique_samples = adata_sub.obs[sample_key].unique()

        log_probs = []
        for sample_name in tqdm(unique_samples):
            indices = np.where(adata.obs[sample_key] == sample_name)[0]
            if num_cells_posterior is not None and num_cells_posterior < indices.shape[0]:
                indices = np.random.choice(indices, num_cells_posterior, replace=False)

            ap = self.get_aggregated_posterior(
                adata=adata, indices=indices, dof=dof, batch_size=batch_size
            )
            log_probs_ = []
            for u_rep in dataloader:
                u_rep = u_rep.to(self.device)
                log_probs_.append(ap.log_prob(u_rep))
            log_probs.append(torch.cat(log_probs_, axis=0).cpu().numpy())

        log_probs = np.array(log_probs).T
        log_probs_df = pd.DataFrame(
            data=log_probs, index=adata_sub.obs_names, columns=unique_samples
        )
        adata_sub.obsm["da_log_probs"] = log_probs_df
