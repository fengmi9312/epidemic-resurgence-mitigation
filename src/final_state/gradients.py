"""Autodiff helpers for externally assembled final-state objectives."""

from __future__ import annotations

import numpy as np

from ..support.tensors import require_torch, resolve_torch_device_dtype, to_torch_tensor


def final_state_value_and_gradient(parameter, value_function, *, return_value: bool = False, return_torch: bool = False, device=None, dtype=None):
    """Differentiate any scalar objective assembled from final-state predictions.

    ``value_function`` receives a differentiable Torch tensor. Experiments are
    responsible for assembling the epidemic state, phase parameters, strategy
    transformation, prediction sequence, and scalar summary.
    """

    torch = require_torch()
    device, dtype = resolve_torch_device_dtype(parameter, device=device, dtype=dtype)
    parameter_t = to_torch_tensor(parameter, device=device, dtype=dtype).clone().detach().requires_grad_(True)
    value_t = value_function(parameter_t)
    if not torch.is_tensor(value_t) or value_t.ndim != 0:
        raise TypeError("value_function must return a scalar Torch tensor")
    gradient_t = torch.autograd.grad(value_t, parameter_t)[0]
    if return_value:
        if return_torch:
            return gradient_t, value_t
        return gradient_t.detach().cpu().numpy(), np.float64(value_t.detach().cpu().item())
    if return_torch:
        return gradient_t
    return gradient_t.detach().cpu().numpy()


__all__ = ["final_state_value_and_gradient"]
