"""Pre-vaccination calculations and optimization problem construction."""

from .calculations import prevaccination_coverage_upper_bounds, reproduction_number_after_prevaccination, susceptible_after_prevaccination, total_prevaccination

_PROBLEM_EXPORTS = {"build_fixed_supply_prevaccination_problem", "build_rt_target_prevaccination_problem"}

__all__ = [*_PROBLEM_EXPORTS, "prevaccination_coverage_upper_bounds", "reproduction_number_after_prevaccination", "susceptible_after_prevaccination", "total_prevaccination"]


def __getattr__(name: str):
    """Load problem builders only when an optimization problem is requested."""
    if name in _PROBLEM_EXPORTS:
        from .problems import build_fixed_supply_prevaccination_problem, build_rt_target_prevaccination_problem

        return {"build_fixed_supply_prevaccination_problem": build_fixed_supply_prevaccination_problem, "build_rt_target_prevaccination_problem": build_rt_target_prevaccination_problem}[name]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
