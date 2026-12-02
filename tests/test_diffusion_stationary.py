"""Tests del modelo completo de difusión estacionaria (Actividad 1, paso 5)."""
import numpy as np
import pytest

from minipde.models.diffusion_stationary import (
    DiffusionProblem,
    global_balance,
    solve_diffusion,
)
from minipde.verification import l2_error, max_error, observed_order


# Caso manufacturado (docs/formulacion.md, §6)
def u_exact(x):
    return 1.0 + np.sin(np.pi * x)


MANUFACTURED = DiffusionProblem(
    L=1.0,
    k=lambda x: 1.0 + x,
    q=lambda x: (1.0 + x) * np.pi**2 * np.sin(np.pi * x) - np.pi * np.cos(np.pi * x),
    u0=1.0,
    h=1.0,
    u_inf=1.0 - 2.0 * np.pi,
)
Q_INTEGRAL = 3.0 * np.pi   # ∫_0^1 q dx


def test_manufactured_solution_is_accurate():
    sol = solve_diffusion(MANUFACTURED, 41)
    assert max_error(sol.u, u_exact(sol.x)) < 2e-3
    assert sol.u[0] == pytest.approx(1.0)          # Dirichlet impuesto exactamente


def test_manufactured_second_order():
    # Se usan mallas dentro del régimen asintótico: con N = 21 el orden L2 todavía
    # sale ~2.06 (efecto preasintótico), aunque tiende a 2 al refinar.
    ns = [41, 81, 161]
    h, e_inf, e_l2 = [], [], []
    for n in ns:
        sol = solve_diffusion(MANUFACTURED, n)
        h.append(sol.dx)
        e_inf.append(max_error(sol.u, u_exact(sol.x)))
        e_l2.append(l2_error(sol.u, u_exact(sol.x), sol.dx))
    np.testing.assert_allclose(observed_order(h, e_inf), 2.0, atol=0.05)
    np.testing.assert_allclose(observed_order(h, e_l2), 2.0, atol=0.05)


@pytest.mark.parametrize("method", ["sparse_direct", "dense_direct"])
def test_thomas_matches_library_solvers(method):
    ref = solve_diffusion(MANUFACTURED, 81, method="thomas")
    other = solve_diffusion(MANUFACTURED, 81, method=method)
    np.testing.assert_allclose(other.u, ref.u, rtol=1e-12, atol=1e-12)


def test_residual_and_balance():
    sol = solve_diffusion(MANUFACTURED, 81)
    assert sol.residual() < 1e-10
    bal = global_balance(sol, MANUFACTURED, q_integral=Q_INTEGRAL)
    assert bal.discrete_defect < 1e-10 * bal.source_discrete   # conservación discreta
    assert bal.exact_defect < 5e-3                             # O(dx^2) frente a 3π


def test_scalar_functions_are_broadcast():
    # k y q constantes escritos como funciones que devuelven un escalar.
    prob = DiffusionProblem(L=0.2, k=lambda x: 50.0, q=lambda x: 1e5,
                            u0=373.15, h=25.0, u_inf=298.15)
    sol = solve_diffusion(prob, 11)
    assert sol.u.shape == (11,) and np.all(np.isfinite(sol.u))


@pytest.mark.parametrize(
    "kwargs",
    [dict(L=0.0), dict(L=-1.0), dict(h=0.0), dict(u0=np.nan), dict(u_inf=np.inf)],
)
def test_invalid_problem_raises(kwargs):
    data = dict(L=1.0, k=lambda x: 1.0, q=lambda x: 0.0, u0=0.0, h=1.0, u_inf=0.0)
    data.update(kwargs)
    with pytest.raises(ValueError):
        DiffusionProblem(**data)


def test_nonpositive_k_and_bad_arguments_raise():
    bad_k = DiffusionProblem(L=1.0, k=lambda x: 1.0 - 2.0 * x, q=lambda x: 0.0,
                             u0=0.0, h=1.0, u_inf=0.0)
    with pytest.raises(ValueError):
        solve_diffusion(bad_k, 11)                         # k(x) < 0 en parte del dominio
    with pytest.raises(ValueError):
        solve_diffusion(MANUFACTURED, 2)                   # n < 3
    with pytest.raises(ValueError):
        solve_diffusion(MANUFACTURED, 11, method="lu")     # método desconocido


def test_l2_error_known_value():
    # Error constante c en N nodos: sqrt(dx * N * c^2)
    assert l2_error([1.0, 1.0, 1.0, 1.0], [0.0, 0.0, 0.0, 0.0], 0.5) == pytest.approx(np.sqrt(2.0))
