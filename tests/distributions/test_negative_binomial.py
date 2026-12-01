import pytest
import torch
import torch.nn.functional as F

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


def _reference_log_zinb(x, mu, theta, pi, eps=1e-8):
    """``log_zinb_positive`` as it was written with float masks and a per-cell ``theta``."""
    softplus_pi = F.softplus(-pi)
    log_theta_rate = -torch.log1p(mu / (theta + eps))
    log_mu_rate = -torch.log1p(theta / (mu + eps))
    pi_theta_log = -pi + theta * log_theta_rate
    case_zero = F.softplus(pi_theta_log) - softplus_pi
    mul_case_zero = torch.mul((x < eps).type(torch.float32), case_zero)
    case_non_zero = (
        -softplus_pi
        + pi_theta_log
        + x * log_mu_rate
        + torch.lgamma(x + theta)
        - torch.lgamma(theta)
        - torch.lgamma(x + 1)
    )
    mul_case_non_zero = torch.mul((x > eps).type(torch.float32), case_non_zero)
    return mul_case_zero + mul_case_non_zero


def _reference_log_nb(x, mu, theta, eps=1e-8):
    log_theta_rate = -torch.log1p(mu / (theta + eps))
    log_mu_rate = -torch.log1p(theta / (mu + eps))
    return (
        theta * log_theta_rate
        + x * log_mu_rate
        + torch.lgamma(x + theta)
        - torch.lgamma(theta)
        - torch.lgamma(x + 1)
    )


def _count_minibatch(shape, seed=0):
    generator = torch.Generator().manual_seed(seed)
    n_genes = shape[-1]
    x = torch.poisson(3.0 * torch.rand(shape, generator=generator))
    x = x * (torch.rand(shape, generator=generator) < 0.4)  # mostly zeros, like counts
    mu = torch.rand(shape, generator=generator) * 20 + 1e-3
    theta_gene = torch.rand(n_genes, generator=generator) * 5 + 0.05
    pi = torch.randn(shape, generator=generator)
    return x, mu, theta_gene, pi


@pytest.mark.parametrize("shape", [(7, 11), (3, 7, 11)])
def test_log_likelihoods_match_the_masked_per_cell_formulas_exactly(shape):
    """The select and the un-expanded ``theta`` are optimisations, not a change of values."""
    x, mu, theta_gene, pi = _count_minibatch(shape)
    assert (x == 0).any()
    assert (x > 0).any()
    theta_full = theta_gene.expand(shape).contiguous()  # what the old code effectively saw

    zinb = ZeroInflatedNegativeBinomial(mu=mu, theta=theta_gene, zi_logits=pi)
    assert zinb.theta.shape == shape
    assert zinb.mu.shape == shape
    torch.testing.assert_close(
        zinb.log_prob(x), _reference_log_zinb(x, mu, theta_full, pi), rtol=0, atol=0
    )
    nb = NegativeBinomial(mu=mu, theta=theta_gene)
    assert nb.theta.shape == shape
    torch.testing.assert_close(
        nb.log_prob(x), _reference_log_nb(x, mu, theta_full), rtol=0, atol=0
    )
    # functional entry points, with a 1-D, an expanded and a materialised theta
    for theta in (theta_gene, theta_gene.expand(shape), theta_full):
        torch.testing.assert_close(
            log_zinb_positive(x, mu, theta, pi),
            _reference_log_zinb(x, mu, theta_full, pi),
            rtol=0,
            atol=0,
        )
        torch.testing.assert_close(
            log_nb_positive(x, mu, theta), _reference_log_nb(x, mu, theta_full), rtol=0, atol=0
        )
        assert log_nb_positive(x, mu, theta).shape == shape

    # mixture with a shared theta: both components reduce to the NB when the means agree
    mixture = NegativeBinomialMixture(
        mu1=mu, mu2=mu, theta1=theta_gene, mixture_logits=torch.zeros(shape)
    )
    assert mixture.theta1.shape == shape
    torch.testing.assert_close(
        mixture.log_prob(x), _reference_log_nb(x, mu, theta_full), rtol=1e-5, atol=1e-5
    )


def test_log_likelihood_gradients_match_the_per_cell_theta_formulas():
    shape = (9, 6)
    x, mu0, theta0, pi0 = _count_minibatch(shape, seed=1)

    def grads(fn, expand_theta):
        mu = mu0.double().requires_grad_()
        theta = theta0.double().requires_grad_()
        pi = pi0.double().requires_grad_()
        theta_in = theta.expand(shape).contiguous() if expand_theta else theta.expand(shape)
        fn(x.double(), mu, theta_in, pi).sum().backward()
        return mu.grad, theta.grad, pi.grad

    for new, old in zip(
        grads(log_zinb_positive, expand_theta=False),
        grads(_reference_log_zinb, expand_theta=True),
        strict=True,
    ):
        torch.testing.assert_close(new, old, rtol=1e-10, atol=1e-10)

    def nb_new(x, mu, theta, pi):
        return log_nb_positive(x, mu, theta) + 0 * pi

    def nb_old(x, mu, theta, pi):
        return _reference_log_nb(x, mu, theta) + 0 * pi

    for new, old in zip(
        grads(nb_new, expand_theta=False), grads(nb_old, expand_theta=True), strict=True
    ):
        torch.testing.assert_close(new, old, rtol=1e-10, atol=1e-10)


def test_collapse_expanded_only_drops_broadcast_dimensions():
    from scvi.distributions._negative_binomial import _collapse_expanded

    theta = torch.rand(5)
    full = torch.rand(4, 5)
    assert _collapse_expanded(theta.expand(4, 5), full).shape == (1, 5)
    assert _collapse_expanded(theta.expand(3, 4, 5), torch.rand(3, 4, 5)).shape == (1, 1, 5)
    # a genuinely per-cell tensor, a 0-d tensor and a size-1 dimension are left alone
    assert _collapse_expanded(full, full) is full
    scalar = torch.tensor(2.0)
    assert _collapse_expanded(scalar, full) is scalar
    assert _collapse_expanded(theta.view(1, 5), full).shape == (1, 5)
    # never collapse when nothing else would broadcast the result back to full size
    assert _collapse_expanded(theta.expand(4, 5), theta).shape == (4, 5)
    assert log_nb_positive(theta, theta, theta.expand(4, 5)).shape == (4, 5)


@pytest.mark.parametrize("validate_args", [False, True])
def test_zinb_and_mixture_validate_the_sample_only_when_asked(validate_args, monkeypatch):
    """Validation costs a pass over the minibatch and a device sync, so it is opt-in."""
    shape = (4, 3)
    mu = torch.rand(shape) + 1
    theta = torch.rand(shape) + 1
    logits = torch.randn(shape)
    x = torch.ones(shape)
    dists = [
        ZeroInflatedNegativeBinomial(
            mu=mu, theta=theta, zi_logits=logits, validate_args=validate_args
        ),
        NegativeBinomialMixture(
            mu1=mu, mu2=mu + 1, theta1=theta, mixture_logits=logits, validate_args=validate_args
        ),
        NegativeBinomial(mu=mu, theta=theta, validate_args=validate_args),
    ]
    calls = []
    original = torch.distributions.Distribution._validate_sample

    def spy(self, value):
        calls.append(type(self).__name__)
        return original(self, value)

    monkeypatch.setattr(torch.distributions.Distribution, "_validate_sample", spy)
    for dist in dists:
        dist.log_prob(x)
    assert len(calls) == (len(dists) if validate_args else 0)

    import warnings as _warnings

    for dist in dists:
        if validate_args:
            with pytest.warns(UserWarning, match="within the support"):
                dist.log_prob(-x)
        else:
            with _warnings.catch_warnings():
                _warnings.simplefilter("error")
                dist.log_prob(-x)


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
