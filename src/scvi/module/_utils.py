import torch
from torch.distributions import Distribution, kl_divergence
from torch.distributions import Normal as _TorchNormal

from scvi.distributions._normal import Normal as _ScviNormal

_NORMAL_TYPES = (_TorchNormal, _ScviNormal)


def _kl_divergence(q: Distribution, p: Distribution) -> torch.Tensor:
    """:func:`~torch.distributions.kl_divergence` with the Normal / Normal case written out.

    ``kl_divergence`` looks its implementation up by the types of the two distributions, and
    the first lookup for a pair of types runs a dispatch routine that ``torch.compile`` cannot
    trace, which splits a compiled module in two at the loss. For two (diagonal) Normals the
    closed form is evaluated here directly, with the operations ``torch`` itself uses, so the
    value is the same. Every other pair of distributions goes through ``kl_divergence``
    unchanged.
    """
    if type(q) in _NORMAL_TYPES and type(p) in _NORMAL_TYPES:
        var_ratio = (q.scale / p.scale).pow(2)
        t1 = ((q.loc - p.loc) / p.scale).pow(2)
        return 0.5 * (var_ratio + t1 - 1 - var_ratio.log())
    return kl_divergence(q, p)


def broadcast_labels(o, n_broadcast=-1):
    """Utility for the semi-supervised setting.

    If y is defined(labelled batch) then one-hot encode the labels (no broadcasting needed)
    If y is undefined (unlabelled batch) then generate all possible labels (and broadcast other
    arguments if not None)
    """
    ys_ = torch.nn.functional.one_hot(
        torch.arange(n_broadcast, device=o.device, dtype=torch.long), n_broadcast
    )
    ys = ys_.repeat_interleave(o.size(-2), dim=0)
    if o.ndim == 2:
        new_o = o.repeat(n_broadcast, 1)
    elif o.ndim == 3:
        new_o = o.repeat(1, n_broadcast, 1)
    return ys, new_o


def masked_softmax(weights, mask, dim=-1, eps=1e-30):
    """Computes a softmax of ``weights`` along ``dim`` where ``mask is True``.

    Adds a small ``eps`` term in the numerator and denominator to avoid zero division.
    Taken from: https://discuss.pytorch.org/t/apply-mask-softmax/14212/15.
    Pytorch issue tracked at: https://github.com/pytorch/pytorch/issues/55056.
    """
    weight_exps = torch.exp(weights)
    masked_exps = weight_exps.masked_fill(mask == 0, eps)
    masked_sums = masked_exps.sum(dim, keepdim=True) + eps
    return masked_exps / masked_sums
