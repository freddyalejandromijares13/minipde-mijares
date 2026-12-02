"""Tests del sistema tridiagonal y del ensamblaje interior (Actividad 1, paso 3b)."""
import numpy as np
import pytest

from minipde.linear_solvers import TridiagonalSystem
from minipde.mesh import uniform_grid
from minipde.operators import assemble_diffusion_interior, interface_conductivity


# ---------- TridiagonalSystem ----------

def _random_system(n, seed=0):
    # Sistema aleatorio estrictamente diagonal dominante (Thomas estable).
    rng = np.random.default_rng(seed)
    lower, upper = rng.uniform(-1, 1, n - 1), rng.uniform(-1, 1, n - 1)
    diag = 3.0 + rng.uniform(0, 1, n)
    return TridiagonalSystem(lower, diag, upper, rng.uniform(-1, 1, n))


def test_to_sparse_places_diagonals_correctly():
    s = TridiagonalSystem([1.0, 2.0], [4.0, 5.0, 6.0], [7.0, 8.0], [0.0, 0.0, 0.0])
    expected = np.array([[4.0, 7.0, 0.0],
                         [1.0, 5.0, 8.0],
                         [0.0, 2.0, 6.0]])
    np.testing.assert_array_equal(s.to_sparse().toarray(), expected)


def test_solve_thomas_matches_numpy():
    s = _random_system(12)
    u_ref = np.linalg.solve(s.to_sparse().toarray(), s.b)
    np.testing.assert_allclose(s.solve_thomas(), u_ref, rtol=1e-12, atol=1e-12)


def test_invalid_shapes_raise():
    with pytest.raises(ValueError):
        TridiagonalSystem([1.0], [1.0, 2.0, 3.0], [1.0, 1.0], [0.0, 0.0, 0.0])
    with pytest.raises(ValueError):
        TridiagonalSystem([1.0, 1.0], [1.0, 2.0, 3.0], [1.0, 1.0], [0.0, 0.0])


# ---------- Ensamblaje interior ----------

def test_constant_k_gives_classic_stencil():
    # Con k = 1 las filas interiores deben ser (-1, 2, -1)/h y b_i = h q_i.
    n = 6
    x = uniform_grid(0.0, 1.0, n)
    h = x[1] - x[0]
    q = np.arange(n, dtype=float)
    s = assemble_diffusion_interior(x, np.ones(n - 1), q)
    A = s.to_sparse().toarray()
    for i in range(1, n - 1):
        np.testing.assert_allclose(A[i, i - 1:i + 2], np.array([-1.0, 2.0, -1.0]) / h)
        assert s.b[i] == pytest.approx(h * q[i])


def test_boundary_rows_left_empty():
    n = 5
    x = uniform_grid(0.0, 2.0, n)
    s = assemble_diffusion_interior(x, np.full(n - 1, 3.0), np.ones(n))
    A = s.to_sparse().toarray()
    assert np.all(A[0] == 0) and np.all(A[-1] == 0)
    assert s.b[0] == 0 and s.b[-1] == 0


def test_interior_block_symmetric_and_conservative():
    # Con k variable: A[i, i+1] = A[i+1, i] entre filas interiores (simetría) y
    # A @ 1 = 0 en filas interiores (u constante => flujo nulo => balance cero).
    n = 9
    x = uniform_grid(0.0, 1.0, n)
    k_half = interface_conductivity(1.0 + x**2)
    A = assemble_diffusion_interior(x, k_half, np.zeros(n)).to_sparse().toarray()
    inner = A[1:-1, 1:-1]
    np.testing.assert_allclose(inner, inner.T)
    np.testing.assert_allclose((A @ np.ones(n))[1:-1], 0.0, atol=1e-12)


def test_assembly_rejects_bad_k_half():
    x = uniform_grid(0.0, 1.0, 5)
    with pytest.raises(ValueError):
        assemble_diffusion_interior(x, np.ones(3), np.ones(5))      # longitud incorrecta
    with pytest.raises(ValueError):
        assemble_diffusion_interior(x, -np.ones(4), np.ones(5))     # k <= 0
