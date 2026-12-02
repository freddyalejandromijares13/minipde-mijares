"""Second-order finite-difference operators on uniform 1D grids."""
import numpy as np

from minipde.linear_solvers import TridiagonalSystem

def _data(x, u, minimum):
    x, u = np.asarray(x, float), np.asarray(u, float)
    if x.ndim != 1 or u.ndim != 1 or x.shape != u.shape or x.size < minimum:
        raise ValueError("incompatible one-dimensional data")
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(u)):
        raise ValueError("data must be finite")
    dx = np.diff(x)
    if np.any(dx <= 0) or not np.allclose(dx, dx[0], rtol=1e-12, atol=1e-14):
        raise ValueError("a strictly increasing uniform grid is required")
    return u, float(dx[0])

def first_derivative(x, u):
    u, h = _data(x, u, 3); out = np.empty_like(u)
    out[1:-1] = (u[2:] - u[:-2]) / (2*h)
    out[0] = (-3*u[0] + 4*u[1] - u[2]) / (2*h)
    out[-1] = (3*u[-1] - 4*u[-2] + u[-3]) / (2*h)
    return out

def second_derivative(x, u):
    u, h = _data(x, u, 4); out = np.empty_like(u); h2 = h*h
    out[1:-1] = (u[:-2] - 2*u[1:-1] + u[2:]) / h2
    out[0] = (2*u[0] - 5*u[1] + 4*u[2] - u[3]) / h2
    out[-1] = (2*u[-1] - 5*u[-2] + 4*u[-3] - u[-4]) / h2
    return out


def interface_conductivity(k_nodes, mean: str = "harmonic") -> np.ndarray:
    """Conductividad en los puntos intermedios x_{i+1/2}.

    Parámetros
    ----------
    k_nodes : array_like, forma (N,)
        Valores nodales k_i = k(x_i). Deben ser finitos y estrictamente positivos.
    mean : {"harmonic", "arithmetic"}
        Media usada para combinar k_i y k_{i+1}.
        - "harmonic": 2 k_i k_{i+1} / (k_i + k_{i+1}). Equivale a dos resistencias
          térmicas de media celda en serie (opción por defecto).
        - "arithmetic": (k_i + k_{i+1}) / 2.

    Devuelve
    --------
    np.ndarray, forma (N-1,)
        k_{i+1/2} para i = 0, ..., N-2.
    """
    k = np.asarray(k_nodes, dtype=float)
    if k.ndim != 1 or k.size < 2:
        raise ValueError("k_nodes must be a one-dimensional array with at least 2 values")
    if not np.all(np.isfinite(k)) or np.any(k <= 0):
        raise ValueError("conductivity must be finite and strictly positive")
    left, right = k[:-1], k[1:]
    if mean == "harmonic":
        return 2.0 * left * right / (left + right)
    if mean == "arithmetic":
        return 0.5 * (left + right)
    raise ValueError(f"unknown mean {mean!r}; use 'harmonic' or 'arithmetic'")


def assemble_diffusion_interior(x, k_half, q_nodes) -> TridiagonalSystem:
    """Ensambla las filas interiores del operador -(k u')' = q en forma conservativa.

    Para cada nodo interior i = 1, ..., N-2 (volumen de control de longitud h)
    se escribe el balance de flujos en forma integrada (W/m^2):

        [-k_{i-1/2} u_{i-1} + (k_{i-1/2} + k_{i+1/2}) u_i - k_{i+1/2} u_{i+1}] / h = h q_i

    Las filas 0 y N-1 se dejan a cero: las completan las condiciones de contorno.

    Parámetros
    ----------
    x : array_like, forma (N,)
        Malla uniforme y estrictamente creciente, N >= 3.
    k_half : array_like, forma (N-1,)
        Conductividad en las interfaces x_{i+1/2} (ver ``interface_conductivity``).
    q_nodes : array_like, forma (N,)
        Fuente evaluada en los nodos, q_i = q(x_i).

    Devuelve
    --------
    TridiagonalSystem
        Sistema con las filas interiores ensambladas.
    """
    q, h = _data(x, q_nodes, 3)
    k_half = np.asarray(k_half, dtype=float)
    n = q.size
    if k_half.shape != (n - 1,):
        raise ValueError("k_half must have length N-1")
    if not np.all(np.isfinite(k_half)) or np.any(k_half <= 0):
        raise ValueError("k_half must be finite and strictly positive")

    system = TridiagonalSystem.zeros(n)
    a = k_half / h                      # a_i = k_{i+1/2} / h, i = 0..N-2
    i = np.arange(1, n - 1)             # nodos interiores
    system.diag[i] = a[i - 1] + a[i]    # (k_{i-1/2} + k_{i+1/2}) / h
    system.lower[i - 1] = -a[i - 1]     # A[i, i-1] = -k_{i-1/2} / h
    system.upper[i] = -a[i]             # A[i, i+1] = -k_{i+1/2} / h
    system.b[i] = h * q[i]              # fuente integrada (regla del punto medio)
    return system
