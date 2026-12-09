from __future__ import annotations


def milp_failure_reason(status: int | None, message: str) -> str:
    """Classify a failed MILP attempt without treating a limit as proof."""
    if status == 2:
        return "infeasible"
    if status == 1:
        return "solver_timeout" if "time limit" in message.lower() else "solver_limit"
    if status in (None, 0):
        return "no_solution"
    return "solver_error"
