import pytest
import torch

from scvi.distributions import (
    NegativeBinomial,
    NegativeBinomialMixture,
    ZeroInflatedNegativeBinomial,
)
from scvi.distributions import _negative_binomial as nb_module
from scvi.distributions import _utils as dist_utils
from scvi.distributions._negative_binomial import (
    _gamma,
    log_mixture_nb,
    log_nb_positive,
    log_zinb_positive,
)
from scvi.distributions._utils import (
    _mps_supports,
    _mps_supports_lgamma_on_noncontiguous,
    _needs_cpu_detour,
)


def test_zinb_distribution():
    theta = 100.0 + torch.rand(size=(2,))
    mu = 15.0 * torch.ones_like(theta)
    pi = torch.randn_like(theta)
    x = torch.randint_like(mu, high=20)
    log_p_ref = log_zinb_positive(x, mu, theta, pi)

    dist = ZeroInflatedNegativeBinomial(mu=mu, theta=theta, zi_logits=pi)
    log_p_zinb = dist.log_prob(x)
    assert (log_p_ref - log_p_zinb).abs().max().item() <= 1e-8

    torch.manual_seed(0)
    s1 = dist.sample((100,))
    assert s1.shape == (100, 2)
    s2 = dist.sample(sample_shape=(4, 3))
    assert s2.shape == (4, 3, 2)

    log_p_ref = log_nb_positive(x, mu, theta)
    dist = NegativeBinomial(mu=mu, theta=theta)
    log_p_nb = dist.log_prob(x)
    assert (log_p_ref - log_p_nb).abs().max().item() <= 1e-8

    s1 = dist.sample((1000,))
    assert s1.shape == (1000, 2)
    assert (s1.mean(0) - mu).abs().mean() <= 1e0
    assert (s1.std(0) - (mu + mu * mu / theta) ** 0.5).abs().mean() <= 1e0

    size = (50, 3)
    theta = 100.0 + torch.rand(size=size)
    mu = 15.0 * torch.ones_like(theta)
    scales = mu / mu.sum(-1, keepdim=True)
    pi = torch.randn_like(theta)
    x = torch.randint_like(mu, high=20)
    dist1 = ZeroInflatedNegativeBinomial(
        mu=mu, theta=theta, zi_logits=pi, scale=scales, validate_args=True
    )
    dist2 = NegativeBinomial(mu=mu, theta=theta, scale=scales, validate_args=True)
    assert dist1.log_prob(x).shape == size
    assert dist2.log_prob(x).shape == size

    with pytest.raises(ValueError):
        ZeroInflatedNegativeBinomial(
            mu=-mu, theta=theta, zi_logits=pi, scale=scales, validate_args=True
        )
    with pytest.warns(UserWarning, match="The value argument must be within the support"):
        dist1.log_prob(-x)  # ensures neg values raise warning
    with pytest.warns(UserWarning, match="The value argument must be within the support"):
        dist2.log_prob(0.5 * x)  # ensures float values raise warning

    # test with no scale
    dist1 = ZeroInflatedNegativeBinomial(mu=mu, theta=theta, zi_logits=pi, validate_args=True)
    dist2 = NegativeBinomial(mu=mu, theta=theta, validate_args=True)
    dist1.__repr__()
    dist2.__repr__()
    assert dist1.log_prob(x).shape == size
    assert dist2.log_prob(x).shape == size

    with pytest.warns(UserWarning, match="The value argument must be within the support"):
        dist1.log_prob(-x)
    with pytest.warns(UserWarning, match="The value argument must be within the support"):
        dist2.log_prob(0.5 * x)


@pytest.mark.skipif(not torch.backends.mps.is_available(), reason="requires an MPS device")
def test_sampling_stays_on_mps():
    theta = 100.0 + torch.rand(size=(64, 8), device="mps")
    mu = 15.0 * torch.ones_like(theta)
    dists = [
        NegativeBinomial(mu=mu, theta=theta),
        ZeroInflatedNegativeBinomial(mu=mu, theta=theta, zi_logits=torch.randn_like(theta)),
        NegativeBinomialMixture(
            mu1=mu, mu2=2.0 * mu, theta1=theta, mixture_logits=torch.zeros_like(theta)
        ),
    ]
    for dist in dists:
        samples = dist.sample((16,))
        assert samples.device.type == "mps"
        assert samples.shape == (16, 64, 8)
        assert (samples >= 0).all()


@pytest.mark.skipif(not torch.backends.mps.is_available(), reason="requires an MPS device")
def test_gamma_stays_on_mps_when_the_kernel_exists():
    # The CPU detour is conditional on the running torch build, not hardcoded,
    # so assert against the same probe rather than against a version.
    theta = 100.0 + torch.rand(size=(4,), device="mps")
    mu = 15.0 * torch.ones_like(theta)
    expected = "mps" if _mps_supports(torch._standard_gamma) else "cpu"
    assert _gamma(theta, mu, on_mps=True).concentration.device.type == expected


@pytest.mark.parametrize(
    ("on_mps", "kernel_present", "expected"),
    [(False, False, False), (False, True, False), (True, True, False), (True, False, True)],
)
def test_cpu_detour_is_taken_only_for_mps_without_a_kernel(
    monkeypatch, on_mps, kernel_present, expected
):
    monkeypatch.setattr(dist_utils, "_mps_supports", lambda op: kernel_present)
    assert _needs_cpu_detour(on_mps, torch.poisson) is expected


def test_mps_support_probe_answers_without_a_device():
    # The probe builds its own mps tensor inside the try, so a machine with no MPS
    # gets False from the same code path rather than an exception.
    supported = _mps_supports(torch.poisson)
    assert isinstance(supported, bool)
    if not torch.backends.mps.is_available():
        assert supported is False


def test_sampling_returns_the_device_it_was_given():
    theta = 100.0 + torch.rand(size=(8, 3))
    mu = 15.0 * torch.ones_like(theta)
    for dist in (
        NegativeBinomial(mu=mu, theta=theta),
        NegativeBinomialMixture(
            mu1=mu, mu2=2.0 * mu, theta1=theta, mixture_logits=torch.zeros_like(theta)
        ),
    ):
        assert dist.sample((4,)).device == mu.device


def test_cpu_detour_path_still_samples_correctly(monkeypatch):
    # Force the fallback the way a torch without the kernels would, so the detour
    # itself is exercised on any machine rather than only on Apple silicon.
    monkeypatch.setattr(nb_module, "_needs_cpu_detour", lambda on_mps, op: True)
    theta = 100.0 + torch.rand(size=(2,))
    mu = 15.0 * torch.ones_like(theta)
    samples = NegativeBinomial(mu=mu, theta=theta).sample((1000,))
    assert samples.shape == (1000, 2)
    assert samples.device == mu.device
    assert (samples.mean(0) - mu).abs().mean() <= 1e0
    assert _gamma(theta, mu, on_mps=True).concentration.device.type == "cpu"


@pytest.mark.skipif(not torch.backends.mps.is_available(), reason="requires an MPS device")
def test_lgamma_noncontiguous_probe_compares_values_not_just_exceptions():
    # The failure mode the detour exists for is a wrong value, not an exception: on the torch
    # builds that need it, lgamma on a stride-0 expanded mps tensor returns the right numbers
    # for the first row and inf for the replicated ones. A probe that only catches exceptions
    # would report support that is not there.
    if not _mps_supports_lgamma_on_noncontiguous():
        pytest.skip("this build has no non-contiguous mps lgamma, nothing to check")
    expanded = (torch.arange(1, 5, device="mps", dtype=torch.float32) / 2).expand(4, 4)
    assert torch.allclose(torch.lgamma(expanded), torch.lgamma(expanded.contiguous()))


@pytest.mark.skipif(not torch.backends.mps.is_available(), reason="requires an MPS device")
def test_mixture_log_prob_is_finite_for_a_broadcast_theta_on_mps():
    # NegativeBinomialMixture does not copy its parameters contiguously the way
    # NegativeBinomial does, so `broadcast_all` leaves a per-gene theta as a stride-0
    # expanded view that reaches lgamma directly. This is the shape totalVI uses.
    mu1 = 15.0 * torch.ones(4, 6)
    mu2 = 30.0 * torch.ones(4, 6)
    theta1 = 100.0 + torch.rand(6)
    logits = torch.zeros(4, 6)
    x = torch.randint(0, 20, (4, 6)).float()

    def log_prob_on(device):
        dist = NegativeBinomialMixture(
            mu1=mu1.to(device),
            mu2=mu2.to(device),
            theta1=theta1.to(device),
            mixture_logits=logits.to(device),
        )
        return dist.log_prob(x.to(device))

    on_mps = log_prob_on("mps")
    assert torch.isfinite(on_mps).all()
    assert torch.allclose(on_mps.cpu(), log_prob_on("cpu"), atol=1e-4)


def test_lgamma_noncontiguous_support_probe_answers_without_a_device():
    supported = _mps_supports_lgamma_on_noncontiguous()
    assert isinstance(supported, bool)
    if not torch.backends.mps.is_available():
        assert supported is False


@pytest.mark.parametrize(
    ("on_mps", "supports_noncontiguous", "expected_is_plain_lgamma"),
    [(False, False, True), (False, True, True), (True, True, True), (True, False, False)],
)
def test_lgamma_fn_uses_the_contiguous_wrapper_only_when_mps_needs_it(
    monkeypatch, on_mps, supports_noncontiguous, expected_is_plain_lgamma
):
    monkeypatch.setattr(
        nb_module, "_mps_supports_lgamma_on_noncontiguous", lambda: supports_noncontiguous
    )
    fn = nb_module._lgamma_fn(on_mps)
    assert (fn is torch.lgamma) == expected_is_plain_lgamma
    assert (fn is nb_module.torch_lgamma_mps) == (not expected_is_plain_lgamma)


@pytest.mark.skipif(not torch.backends.mps.is_available(), reason="requires an MPS device")
def test_log_prob_matches_with_and_without_the_lgamma_contiguous_detour(monkeypatch):
    """The contiguous-copy detour changes nothing numerically once lgamma supports it."""
    theta = 100.0 + torch.rand(8, device="mps")
    mu = 15.0 * torch.ones(64, 8, device="mps")
    x = torch.randint(0, 20, (64, 8), device="mps").float()
    dist = NegativeBinomial(mu=mu, theta=theta)

    lp_with_detour = dist.log_prob(x)
    monkeypatch.setattr(nb_module, "_mps_supports_lgamma_on_noncontiguous", lambda: True)
    lp_without_detour = dist.log_prob(x)

    assert torch.equal(lp_with_detour, lp_without_detour)


_NB_LOG_PROBS = {
    "nb": log_nb_positive,
    "zinb": lambda x, mu, theta: log_zinb_positive(x, mu, theta, torch.zeros_like(mu)),
    "mixture": lambda x, mu, theta: log_mixture_nb(
        x, mu, 2.0 * mu, theta, None, torch.zeros_like(mu)
    ),
}


@pytest.mark.parametrize("name", list(_NB_LOG_PROBS))
def test_float32_mu_gradient_survives_large_counts_over_theta(name):
    """Regression for #4086: d log_prob / d mu used to lose 6-100% in float32 when x/theta >= 1e5."""
    log_prob = _NB_LOG_PROBS[name]
    counts = torch.tensor([1e2, 1e4, 1e5, 1e6, 5e6], dtype=torch.float64)
    grads = {}
    for dtype in (torch.float32, torch.float64):
        for theta_value in (0.1, 1.0, 10.0):
            # mu is off the mode (mu == x), where the gradient would be ~0
            mu = (1.1 * counts).to(dtype).requires_grad_(True)
            theta = torch.full_like(mu, theta_value)
            (grad,) = torch.autograd.grad(log_prob(counts.to(dtype), mu, theta).sum(), mu)
            assert torch.isfinite(grad).all()
            grads[dtype, theta_value] = grad.double()

    for theta_value in (0.1, 1.0, 10.0):
        ref = grads[torch.float64, theta_value]
        rel_err = (grads[torch.float32, theta_value] - ref).abs() / ref.abs()
        assert rel_err.max() < 1e-2, (theta_value, rel_err)


def test_log_nb_positive_matches_closed_form_in_float64():
    """The logsigmoid rate terms must not change the value of the log-likelihood."""
    x = torch.tensor([0.0, 1.0, 7.0, 150.0, 1e4], dtype=torch.float64)
    mu = torch.tensor([0.5, 3.0, 7.0, 90.0, 2e4], dtype=torch.float64)
    theta = torch.tensor([0.1, 1.0, 10.0, 2.5, 0.3], dtype=torch.float64)
    expected = (
        theta * (torch.log(theta) - torch.log(theta + mu))
        + x * (torch.log(mu) - torch.log(theta + mu))
        + torch.lgamma(x + theta)
        - torch.lgamma(theta)
        - torch.lgamma(x + 1)
    )
    torch.testing.assert_close(log_nb_positive(x, mu, theta), expected, rtol=1e-6, atol=1e-6)


@pytest.mark.parametrize(("theta_value", "mu_value"), [(1e-10, 1.0), (1.0, 1e-10)])
def test_log_nb_positive_matches_eps_stabilised_formula_below_eps(theta_value, mu_value):
    """eps on one rate's numerator must not leak into the other when theta or mu is below eps."""
    eps = 1e-8
    x = torch.tensor([0.0, 3.0, 1e6], dtype=torch.float64)
    mu = torch.full_like(x, mu_value, requires_grad=True)
    theta = torch.full_like(x, theta_value)
    log_theta_mu_eps = torch.log(theta + mu + eps)
    expected = (
        theta * (torch.log(theta + eps) - log_theta_mu_eps)
        + x * (torch.log(mu + eps) - log_theta_mu_eps)
        + torch.lgamma(x + theta)
        - torch.lgamma(theta)
        - torch.lgamma(x + 1)
    )
    actual = log_nb_positive(x, mu, theta, eps=eps)
    torch.testing.assert_close(actual, expected, rtol=1e-9, atol=1e-9)
    (grad_actual,) = torch.autograd.grad(actual.sum(), mu)
    (grad_expected,) = torch.autograd.grad(expected.sum(), mu)
    torch.testing.assert_close(grad_actual, grad_expected, rtol=1e-6, atol=1e-12)


@pytest.mark.parametrize("fn", ["zinb", "nb", "mixture"])
def test_log_fn_has_no_effect_and_warns(fn):
    import warnings

    from scvi.distributions._negative_binomial import log_zinb_positive

    torch.manual_seed(0)
    x = torch.randint(0, 10, (4, 3)).float()
    mu = torch.rand(4, 3) + 0.5
    theta = torch.rand(4, 3) + 0.5
    pi = torch.randn(4, 3)
    calls = {
        "zinb": lambda **kw: log_zinb_positive(x, mu, theta, pi, **kw),
        "nb": lambda **kw: log_nb_positive(x, mu, theta, **kw),
        "mixture": lambda **kw: log_mixture_nb(x, mu, mu + 1, theta, theta, pi, **kw),
    }
    with warnings.catch_warnings():
        warnings.simplefilter("error", FutureWarning)
        expected = calls[fn]()
    with pytest.warns(FutureWarning, match="`log_fn` has no effect"):
        result = calls[fn](log_fn=torch.log2)
    torch.testing.assert_close(result, expected)
