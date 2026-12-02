"""Difusión estacionaria 1D con conductividad variable (Actividad 1).

Problema:
    -(k(x) u')' = q(x),  0 < x < L
    u(0) = u0,           -k(L) u'(L) = h [u(L) - u_inf]

Flujo de trabajo: malla -> k en interfaces -> ensamblaje interior ->
Dirichlet -> Robin -> solver lineal. Ver docs/formulacion.md y docs/discretizacion.md.
"""
from dataclasses import dataclass
from typing import Callable

import numpy as np

from minipde.boundary_conditions import apply_dirichlet, apply_robin
from minipde.linear_solvers import TridiagonalSystem, solve_linear_system
from minipde.mesh import uniform_grid
from minipde.operators import assemble_diffusion_interior, interface_conductivity

_METHODS = ("thomas", "sparse_direct", "dense_direct")


@dataclass(frozen=True)
class DiffusionProblem:
    """Datos del problema. Ningún parámetro queda fijado dentro del solver.

    k y q son funciones de x que aceptan un array y devuelven un array
    (o un escalar, que se interpreta como valor constante).
    """
    L: float
    k: Callable[[np.ndarray], np.ndarray]
    q: Callable[[np.ndarray], np.ndarray]
    u0: float
    h: float
    u_inf: float

    def __post_init__(self):
        for name in ("L", "u0", "h", "u_inf"):
            if not np.isfinite(float(getattr(self, name))):
                raise ValueError(f"{name} must be finite")
        if self.L <= 0:
            raise ValueError("L must be strictly positive")
        if self.h <= 0:
            raise ValueError("h must be strictly positive")
        if not callable(self.k) or not callable(self.q):
            raise TypeError("k and q must be callables k(x), q(x)")


@dataclass
class DiffusionSolution:
    """Resultado de ``solve_diffusion``."""
    x: np.ndarray
    u: np.ndarray
    dx: float
    k_half: np.ndarray
    q_nodes: np.ndarray
    system: TridiagonalSystem
    method: str
    mean: str

    def residual(self) -> float:
        """Norma 2 del residuo algebraico ||A u - b||."""
        return float(np.linalg.norm(self.system.to_sparse() @ self.u - self.system.b))


@dataclass(frozen=True)
class BalanceResult:
    """Balance global de energía (docs/discretizacion.md, §7)."""
    flux_left: float          # F_0: calor que sale por x = 0
    flux_right: float         # F_L: calor que sale por x = L
    source_discrete: float    # Q_h: fuente integrada con la regla del trapecio
    discrete_defect: float    # |F_0 + F_L - Q_h|       -> ~ redondeo
    exact_defect: float | None  # |F_0 + F_L - ∫q dx|   -> O(dx^2), si se conoce ∫q


def _evaluate(func, x, name):
    """Evalúa k(x) o q(x) en los nodos y admite funciones que devuelven un escalar."""
    values = np.broadcast_to(np.asarray(func(x), dtype=float), x.shape).copy()
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{name}(x) returned non-finite values")
    return values


def solve_diffusion(problem: DiffusionProblem, n: int, mean: str = "harmonic",
                    method: str = "thomas") -> DiffusionSolution:
    """Resuelve el problema en una malla uniforme de n nodos.

    Parámetros
    ----------
    problem : DiffusionProblem
    n : int
        Número de nodos (>= 3).
    mean : {"harmonic", "arithmetic"}
        Media para k en las interfaces.
    method : {"thomas", "sparse_direct", "dense_direct"}
        "thomas": solver propio de MiniPDE (O(n)).
        "sparse_direct": scipy.sparse.linalg.spsolve.
        "dense_direct": numpy.linalg.solve.
    """
    if method not in _METHODS:
        raise ValueError(f"unknown method {method!r}; use one of {_METHODS}")
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 3:
        raise ValueError("n must be an integer >= 3")

    x = uniform_grid(0.0, problem.L, n)
    dx = float(x[1] - x[0])
    k_nodes = _evaluate(problem.k, x, "k")
    q_nodes = _evaluate(problem.q, x, "q")

    k_half = interface_conductivity(k_nodes, mean=mean)   # valida k > 0
    system = assemble_diffusion_interior(x, k_half, q_nodes)
    apply_dirichlet(system, problem.u0)
    apply_robin(system, k_half, dx, problem.h, problem.u_inf, q_nodes[-1])

    if method == "thomas":
        u = system.solve_thomas()
    else:
        A = system.to_sparse()
        A = A if method == "sparse_direct" else A.toarray()
        u = solve_linear_system(A, system.b, method=method).x

    return DiffusionSolution(x, np.asarray(u, float), dx, k_half, q_nodes, system, method, mean)


def global_balance(solution: DiffusionSolution, problem: DiffusionProblem,
                   q_integral: float | None = None) -> BalanceResult:
    """Calcula el balance global discreto y, si se da ∫q dx, el defecto exacto.

    F_0 = (k_{1/2}/dx)(u_1 - u_0) + (dx/2) q_0   (balance en el medio volumen [0, dx/2])
    F_L = h (u_{N-1} - u_inf)                     (condición Robin)
    Q_h = dx [q_0/2 + q_1 + ... + q_{N-2} + q_{N-1}/2]
    """
    u, q, dx = solution.u, solution.q_nodes, solution.dx
    flux_left = solution.k_half[0] / dx * (u[1] - u[0]) + 0.5 * dx * q[0]
    flux_right = problem.h * (u[-1] - problem.u_inf)
    source = dx * (np.sum(q) - 0.5 * (q[0] + q[-1]))
    total_out = flux_left + flux_right
    exact = None if q_integral is None else abs(total_out - float(q_integral))
    return BalanceResult(float(flux_left), float(flux_right), float(source),
                         float(abs(total_out - source)), exact)
