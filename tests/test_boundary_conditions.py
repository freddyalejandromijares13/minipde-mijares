"""Tests de las condiciones de contorno (Actividad 1, paso 4)."""
import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

from minipde.boundary_conditions import apply_dirichlet, apply_robin
from minipde.mesh import uniform_grid
from minipde.operators import assemble_diffusion_interior, interface_conductivity


def _build(x, k_nodes, q_nodes, u0, h, u_inf):
    """Ensambla el sistema completo: interior + Dirichlet + Robin."""
    dx = x[1] - x[0]
    k_half = interface_conductivity(k_nodes)
    s = assemble_diffusion_interior(x, k_half, q_nodes)
    apply_dirichlet(s, u0)
    apply_robin(s, k_half, dx, h, u_inf, q_nodes[-1])
    return s, k_half, dx


def test_dirichlet_rows():
    n, u0 = 6, 3.0
    x = uniform_grid(0.0, 1.0, n)
    q = np.linspace(1.0, 2.0, n)
    k_half = interface_conductivity(1.0 + x)
    dx = x[1] - x[0]
    s = apply_dirichlet(assemble_diffusion_interior(x, k_half, q), u0)
    A = s.to_sparse().toarray()
    np.testing.assert_array_equal(A[0], np.eye(n)[0])     # fila 0 = [1, 0, ..., 0]
    assert s.b[0] == u0
    assert A[1, 0] == 0.0                                  # término llevado a b
    assert s.b[1] == pytest.approx(dx * q[1] + k_half[0] / dx * u0)


def test_robin_row_uses_half_volume():
    # Valores sencillos para comprobar la fórmula a mano.
    n = 5
    x = uniform_grid(0.0, 1.0, n)                          # dx = 0.25
    k_half = np.full(n - 1, 2.0)                           # k/dx = 8
    s = assemble_diffusion_interior(x, k_half, np.zeros(n))
    apply_robin(s, k_half, dx=0.25, h=3.0, u_inf=10.0, q_last=4.0)
    A = s.to_sparse().toarray()
    np.testing.assert_allclose(A[-1, -2:], [-8.0, 8.0 + 3.0])
    # b = (dx/2) q + h u_inf = 0.125*4 + 30 = 30.5  (con dx*q daría 31: error típico)
    assert s.b[-1] == pytest.approx(30.5)


def test_full_matrix_is_symmetric():
    n = 9
    x = uniform_grid(0.0, 2.0, n)
    s, _, _ = _build(x, 1.0 + x**2, np.ones(n), u0=1.0, h=5.0, u_inf=0.0)
    A = s.to_sparse().toarray()
    np.testing.assert_allclose(A, A.T)


@pytest.mark.parametrize("solver", ["thomas", "spsolve"])
def test_reference_case_linear_solution_is_exact(solver):
    # Caso de referencia: k constante y q = 0  =>  u(x) = u0 + s x, con
    # -k s = h (u0 + s L - u_inf)  =>  s = -h (u0 - u_inf) / (k + h L).
    # El esquema es exacto para polinomios de grado 1, así que el error debe ser ~ redondeo.
    L, k, h, u0, u_inf, n = 0.2, 50.0, 25.0, 373.15, 298.15, 11
    x = uniform_grid(0.0, L, n)
    s, _, _ = _build(x, np.full(n, k), np.zeros(n), u0, h, u_inf)
    u = s.solve_thomas() if solver == "thomas" else spsolve(s.to_sparse(), s.b)
    slope = -h * (u0 - u_inf) / (k + h * L)
    np.testing.assert_allclose(u, u0 + slope * x, rtol=0, atol=1e-10)


def test_invalid_parameters_raise():
    n = 5
    x = uniform_grid(0.0, 1.0, n)
    k_half = np.ones(n - 1)
    s = assemble_diffusion_interior(x, k_half, np.zeros(n))
    with pytest.raises(ValueError):
        apply_robin(s, k_half, dx=0.25, h=0.0, u_inf=0.0, q_last=0.0)      # h = 0
    with pytest.raises(ValueError):
        apply_robin(s, k_half, dx=-0.25, h=1.0, u_inf=0.0, q_last=0.0)     # dx < 0
    with pytest.raises(ValueError):
        apply_robin(s, np.ones(3), dx=0.25, h=1.0, u_inf=0.0, q_last=0.0)  # longitud
    with pytest.raises(ValueError):
        apply_dirichlet(s, np.nan)
