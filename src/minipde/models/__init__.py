"""Modelos físicos de MiniPDE."""
from minipde.models.diffusion_stationary import (
    BalanceResult,
    DiffusionProblem,
    DiffusionSolution,
    global_balance,
    solve_diffusion,
)

__all__ = [
    "BalanceResult",
    "DiffusionProblem",
    "DiffusionSolution",
    "global_balance",
    "solve_diffusion",
]
