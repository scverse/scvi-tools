"""Compatibility shims that must run before anything imports pyro.

Imported first by :mod:`scvi`.
"""

from __future__ import annotations

import torch

# torch 2.16 removed `torch.jit.script`, but every released pyro reads it at import time
# (`pyro.distributions.util` uses it as a lazy decorator default), so `import pyro`, and with
# it scvi-tools, fails with an AttributeError. Restore it as a no-op: scvi-tools does not use
# pyro's JIT. This patches a torch attribute globally, so user code that calls
# `torch.jit.script` gets the function back uncompiled instead of an AttributeError.
# TODO: remove once a pyro release supports torch 2.16 (see also ci/constraints.txt).
if not hasattr(torch.jit, "script"):

    def _script_noop(obj=None, *args, **kwargs):
        return obj

    torch.jit.script = _script_noop
