from __future__ import annotations

import pytest
import torch
from torch import nn

import scvi.nn._base_components as base_components_module
from scvi.nn import FCLayers

# ---------------------------------------------------------------------------
# Basic forward behaviour
# ---------------------------------------------------------------------------


def test_forward_2d_output_shape():
    fc = FCLayers(n_in=10, n_out=5, n_layers=2, n_hidden=20)
    x = torch.randn(8, 10)
    assert fc(x).shape == (8, 5)


def test_forward_with_categorical_covariates():
    n_cats = 4
    fc = FCLayers(n_in=10, n_out=5, n_cat_list=[n_cats], use_batch_norm=False, dropout_rate=0.0)
    x = torch.randn(8, 10)
    cat = torch.randint(0, n_cats, (8, 1))
    assert fc(x, cat).shape == (8, 5)


def test_forward_3d_input_with_batch_norm():
    """3D input (n_samples, n_obs, n_in) is handled correctly by the slice-and-cat path."""
    fc = FCLayers(n_in=10, n_out=5, use_batch_norm=True, dropout_rate=0.0)
    fc.eval()
    x = torch.randn(3, 8, 10)
    assert fc(x).shape == (3, 8, 5)


# ---------------------------------------------------------------------------
# _apply_batch_norm: 3D slicing is equivalent to per-sample application
# ---------------------------------------------------------------------------


def test_apply_batch_norm_3d_matches_manual_slicing():
    n_features = 16
    bn = nn.BatchNorm1d(n_features)
    bn.eval()

    fc = FCLayers(n_in=n_features, n_out=n_features, use_batch_norm=True, dropout_rate=0.0)

    x = torch.randn(4, 8, n_features)
    out = fc._apply_batch_norm(bn, x)

    expected = torch.cat([bn(x[i]).unsqueeze(0) for i in range(x.size(0))], dim=0)
    assert out.shape == (4, 8, n_features)
    assert torch.allclose(out, expected)


def test_apply_batch_norm_2d_passthrough():
    n_features = 16
    bn = nn.BatchNorm1d(n_features)
    bn.eval()

    fc = FCLayers(n_in=n_features, n_out=n_features, use_batch_norm=True, dropout_rate=0.0)
    x = torch.randn(8, n_features)
    out = fc._apply_batch_norm(bn, x)

    assert out.shape == (8, n_features)
    assert torch.allclose(out, bn(x))


def test_batchnorm_slice_probe_returns_bool():
    """The probe is cached and answers with a bool on any machine, mps or not."""
    result = base_components_module._mps_supports_batchnorm_slice()
    assert isinstance(result, bool)
    if not torch.backends.mps.is_available():
        assert result is False


@pytest.mark.skipif(not torch.backends.mps.is_available(), reason="requires an MPS device")
def test_apply_batch_norm_3d_on_mps_matches_manual_slicing():
    n_features = 16
    bn = nn.BatchNorm1d(n_features).to("mps")
    bn.eval()

    fc = FCLayers(n_in=n_features, n_out=n_features, use_batch_norm=True, dropout_rate=0.0).to(
        "mps"
    )
    x = torch.randn(4, 8, n_features, device="mps")
    out = fc._apply_batch_norm(bn, x)

    expected = torch.cat([bn(x[i]).unsqueeze(0) for i in range(x.size(0))], dim=0)
    assert out.shape == (4, 8, n_features)
    assert torch.allclose(out, expected)


@pytest.mark.skipif(not torch.backends.mps.is_available(), reason="requires an MPS device")
def test_apply_batch_norm_3d_clones_when_mps_lacks_slicing_support(monkeypatch):
    """Forces the legacy clone-based fallback and checks it still gives the right answer."""
    monkeypatch.setattr(base_components_module, "_mps_supports_batchnorm_slice", lambda: False)

    n_features = 16
    bn = nn.BatchNorm1d(n_features).to("mps")
    bn.eval()

    fc = FCLayers(n_in=n_features, n_out=n_features, use_batch_norm=True, dropout_rate=0.0).to(
        "mps"
    )
    x = torch.randn(4, 8, n_features, device="mps")
    out = fc._apply_batch_norm(bn, x)

    expected = torch.cat([bn(x[i].clone()).unsqueeze(0) for i in range(x.size(0))], dim=0)
    assert out.shape == (4, 8, n_features)
    assert torch.allclose(out, expected)


# ---------------------------------------------------------------------------
# Subclassing seam: _build_layer
# ---------------------------------------------------------------------------


def test_subclass_build_layer_replaces_layer_factory():
    """Overriding _build_layer lets a subclass insert its own layer structure."""

    class CustomFCLayers(FCLayers):
        def _build_layer(self, n_in: int, n_out: int, layer_num: int) -> nn.Sequential:
            return nn.Sequential(
                nn.Linear(n_in + self.n_cov * self.inject_into_layer(layer_num), n_out),
                nn.Tanh(),
            )

    # use_batch_norm and dropout_rate are ignored by the custom factory
    fc = CustomFCLayers(n_in=10, n_out=5, use_batch_norm=True, dropout_rate=0.3)
    layer_types = [type(l) for l in fc.fc_layers[0] if l is not None]

    assert nn.BatchNorm1d not in layer_types
    assert nn.Dropout not in layer_types
    assert nn.Tanh in layer_types

    assert fc(torch.randn(8, 10)).shape == (8, 5)


def test_subclass_build_layer_receives_correct_dims_with_covariates():
    """_build_layer is called with dimensions that already account for covariates on layer 0."""

    recorded = {}

    class CaptureFCLayers(FCLayers):
        def _build_layer(self, n_in: int, n_out: int, layer_num: int) -> nn.Sequential:
            recorded[layer_num] = (n_in, n_out)
            return super()._build_layer(n_in, n_out, layer_num)

    n_cats = 3
    CaptureFCLayers(
        n_in=10,
        n_out=5,
        n_cat_list=[n_cats],
        n_layers=2,
        n_hidden=20,
        use_batch_norm=False,
        dropout_rate=0.0,
    )

    # layer 0: n_in passed is the raw n_in; _build_layer adds n_cov internally
    assert recorded[0] == (10, 20)
    assert recorded[1] == (20, 5)


# ---------------------------------------------------------------------------
# Subclassing seam: _is_linear_layer
# ---------------------------------------------------------------------------


def test_subclass_is_linear_layer_gates_covariate_injection():
    """When _is_linear_layer returns False for a layer, covariates are NOT injected."""

    class NonInjectingFCLayers(FCLayers):
        def _is_linear_layer(self, layer: nn.Module) -> bool:
            return False  # never inject

        def _build_layer(self, n_in: int, n_out: int, layer_num: int) -> nn.Sequential:
            # build without enlarging n_in for covariates so sizes are consistent
            return nn.Sequential(nn.Linear(n_in, n_out))

    n_cats = 4
    fc = NonInjectingFCLayers(
        n_in=10, n_out=5, n_cat_list=[n_cats], use_batch_norm=False, dropout_rate=0.0
    )
    x = torch.randn(8, 10)
    cat = torch.randint(0, n_cats, (8, 1))
    # should not raise: cat tensor is ignored because _is_linear_layer → False
    assert fc(x, cat).shape == (8, 5)


def test_subclass_is_linear_layer_used_by_set_online_update_hooks():
    """set_online_update_hooks registers hooks only on layers identified by _is_linear_layer."""

    class CustomLinear(nn.Linear):
        pass

    class CustomFCLayers(FCLayers):
        def _is_linear_layer(self, layer: nn.Module) -> bool:
            return isinstance(layer, CustomLinear)

        def _build_layer(self, n_in: int, n_out: int, layer_num: int) -> nn.Sequential:
            return nn.Sequential(
                CustomLinear(n_in + self.n_cov * self.inject_into_layer(layer_num), n_out)
            )

    n_cats = 3
    fc = CustomFCLayers(
        n_in=10, n_out=5, n_cat_list=[n_cats], use_batch_norm=False, dropout_rate=0.0
    )
    fc.set_online_update_hooks()
    assert len(fc.hooks) > 0


# ---------------------------------------------------------------------------
# Gradient hook correctness (tests the [... , ] fix for 3-D grad tensors)
# ---------------------------------------------------------------------------


def test_gradient_hook_preserves_categorical_grad_only():
    """After set_online_update_hooks, only categorical weight gradients are non-zero."""
    n_cats = 3
    fc = FCLayers(
        n_in=10,
        n_out=5,
        n_cat_list=[n_cats],
        n_layers=1,
        use_batch_norm=False,
        use_activation=False,
        dropout_rate=0.0,
    )
    fc.set_online_update_hooks()

    x = torch.randn(8, 10)
    cat = torch.randint(0, n_cats, (8, 1))
    fc(x, cat).sum().backward()

    linear = fc.fc_layers[0][0]  # first (only) layer, first sub-module
    grad = linear.weight.grad  # shape: (n_out, n_in + n_cats) = (5, 13)

    # non-categorical columns should be zeroed out by the hook
    assert torch.all(grad[:, :-n_cats] == 0), "non-categorical weight grad should be zero"
    # categorical columns should have non-zero grad (with high probability)
    assert not torch.all(grad[:, -n_cats:] == 0), "categorical weight grad should be non-zero"


# ---------------------------------------------------------------------------
# Residual skip connections
# ---------------------------------------------------------------------------


def test_residual_matches_manual_skip_connections():
    """residual=True adds the block input back on every hidden block that keeps its width."""
    torch.manual_seed(0)
    n_hidden = 20
    fc = FCLayers(
        n_in=10,
        n_out=n_hidden,
        n_layers=4,
        n_hidden=n_hidden,
        use_batch_norm=True,
        dropout_rate=0.0,
        residual=True,
    )
    fc.eval()
    x = torch.randn(8, 10)

    # for 2D input without covariates each block reduces to a plain Sequential, so the whole
    # forward is reproducible by hand
    h = x
    for i, layers in enumerate(fc.fc_layers):
        block = nn.Sequential(*[layer for layer in layers if layer is not None])
        out = block(h)
        # block 0 maps n_in -> n_hidden and is excluded by both guards
        if i > 0 and out.shape == h.shape:
            out = out + h
        h = out

    assert torch.allclose(fc(x), h, atol=1e-6)


# ---------------------------------------------------------------------------
# _apply_batch_norm: eval mode normalises all samples in one call
# ---------------------------------------------------------------------------


def _randomised_batch_norm(n_features):
    bn = nn.BatchNorm1d(n_features, momentum=0.01, eps=0.001)
    with torch.no_grad():
        bn.running_mean.normal_()
        bn.running_var.uniform_(0.5, 2.0)
        bn.weight.normal_()
        bn.bias.normal_()
    return bn


def test_apply_batch_norm_3d_eval_is_one_call_with_per_sample_values():
    """Running statistics make BN elementwise, so flattening the samples changes nothing."""
    n_samples, n_obs, n_features = 6, 5, 4
    fc = FCLayers(n_in=3, n_out=n_features, use_batch_norm=True, dropout_rate=0.0)
    bn = _randomised_batch_norm(n_features).eval()
    x = torch.randn(n_samples, n_obs, n_features)

    calls = []
    handle = bn.register_forward_hook(lambda mod, args, out: calls.append(args[0].shape))
    result = fc._apply_batch_norm(bn, x)
    handle.remove()

    assert calls == [torch.Size([n_samples * n_obs, n_features])]
    expected = torch.cat([bn(s).unsqueeze(0) for s in x], dim=0)
    assert result.shape == x.shape
    torch.testing.assert_close(result, expected, rtol=0, atol=1e-6)
    # non-contiguous input (e.g. a permuted or expanded tensor) is handled too
    x_nc = torch.randn(n_obs, n_samples, n_features).transpose(0, 1)
    assert not x_nc.is_contiguous()
    torch.testing.assert_close(
        fc._apply_batch_norm(bn, x_nc),
        torch.cat([bn(s).unsqueeze(0) for s in x_nc], dim=0),
        rtol=0,
        atol=1e-6,
    )


def test_apply_batch_norm_3d_train_keeps_per_sample_statistics():
    """In training mode each sample is normalised with its own batch statistics."""
    n_samples, n_obs, n_features = 3, 8, 4
    fc = FCLayers(n_in=3, n_out=n_features, use_batch_norm=True, dropout_rate=0.0)
    x = torch.randn(n_samples, n_obs, n_features) * torch.tensor([1.0, 5.0, 25.0]).view(3, 1, 1)

    torch.manual_seed(0)
    bn = _randomised_batch_norm(n_features).train()
    reference = _randomised_batch_norm(n_features).train()
    reference.load_state_dict(bn.state_dict())

    calls = []
    handle = bn.register_forward_hook(lambda mod, args, out: calls.append(args[0].shape))
    result = fc._apply_batch_norm(bn, x)
    handle.remove()

    assert calls == [torch.Size([n_obs, n_features])] * n_samples
    expected = torch.cat([reference(s).unsqueeze(0) for s in x], dim=0)
    torch.testing.assert_close(result, expected)
    torch.testing.assert_close(bn.running_mean, reference.running_mean)
    assert bn.num_batches_tracked == n_samples
    # pooled statistics would give a different answer, so the loop is not interchangeable
    pooled = _randomised_batch_norm(n_features).train()
    pooled.load_state_dict(reference.state_dict())
    assert not torch.allclose(result, pooled(x.reshape(-1, n_features)).reshape(x.shape))


def test_apply_batch_norm_3d_eval_without_running_stats_keeps_the_loop():
    n_samples, n_obs, n_features = 3, 8, 4
    fc = FCLayers(n_in=3, n_out=n_features, use_batch_norm=True, dropout_rate=0.0)
    bn = nn.BatchNorm1d(n_features, track_running_stats=False).eval()
    x = torch.randn(n_samples, n_obs, n_features) * torch.tensor([1.0, 5.0, 25.0]).view(3, 1, 1)
    expected = torch.cat([bn(s).unsqueeze(0) for s in x], dim=0)
    torch.testing.assert_close(fc._apply_batch_norm(bn, x), expected)


def test_forward_3d_eval_matches_per_sample_forward():
    fc = FCLayers(n_in=10, n_out=6, n_cat_list=[3], n_layers=2, n_hidden=7, dropout_rate=0.0)
    for layers in fc.fc_layers:
        for layer in layers:
            if isinstance(layer, nn.BatchNorm1d):
                layer.load_state_dict(_randomised_batch_norm(layer.num_features).state_dict())
    fc.eval()
    x = torch.randn(4, 9, 10)
    cat = torch.randint(0, 3, (9, 1))
    with torch.no_grad():
        out = fc(x, cat)
        expected = torch.stack([fc(x_i, cat) for x_i in x])
    torch.testing.assert_close(out, expected, rtol=0, atol=1e-6)
