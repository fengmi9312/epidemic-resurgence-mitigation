"""Numerical optimizers independent of scientific objectives."""

from .specification import OptimizationConstraint, OptimizationProblem, Optimizer, OptimizerResult

_BACKEND_EXPORTS = {"IRpropPlusResult", "MultiStartResult", "OptimizationRun", "minimize_irprop_plus", "minimize_multistart", "minimize_problem"}

__all__ = ["OptimizationConstraint", "OptimizationProblem", "Optimizer", "OptimizerResult", *_BACKEND_EXPORTS]


def __getattr__(name: str):
    """Load numerical backends only when an optimizer name is requested."""
    if name in {"IRpropPlusResult", "minimize_irprop_plus"}:
        from .irprop_plus import IRpropPlusResult, minimize_irprop_plus

        return {"IRpropPlusResult": IRpropPlusResult, "minimize_irprop_plus": minimize_irprop_plus}[name]
    if name in {"MultiStartResult", "OptimizationRun", "minimize_multistart"}:
        from .multistart import MultiStartResult, OptimizationRun, minimize_multistart

        return {"MultiStartResult": MultiStartResult, "OptimizationRun": OptimizationRun, "minimize_multistart": minimize_multistart}[name]
    if name == "minimize_problem":
        from .scipy_backend import minimize_problem

        return minimize_problem
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
