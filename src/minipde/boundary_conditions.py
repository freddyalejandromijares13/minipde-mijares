"""Condiciones de contorno para el problema -(k u')' = q en 1D.

Las funciones modifican *en el sitio* un ``TridiagonalSystem`` cuyas filas
interiores ya han sido ensambladas (``assemble_diffusion_interior``) y lo
devuelven para poder encadenar llamadas. Ver docs/discretizacion.md, §4 y §5.
"""
import numpy as np

from minipde.linear_solvers import TridiagonalSystem


def _finite(value, name):
    value = float(value)
    if not np.isfinite(value):
        raise ValueError(f"{name} must be finite")
    return value


def apply_dirichlet(system: TridiagonalSystem, u0: float) -> TridiagonalSystem:
    """Impone u(0) = u0 en el nodo 0 manteniendo la simetría de la matriz.

    - Fila 0: u_0 = u0  ->  diag[0] = 1, upper[0] = 0, b[0] = u0.
    - Fila 1: el término conocido A[1, 0] * u0 se pasa al segundo miembro,
      b[1] -= A[1, 0] * u0, y se anula A[1, 0]. Así A[0, 1] = A[1, 0] = 0.

    Debe llamarse DESPUÉS de ensamblar las filas interiores, porque usa A[1, 0].
    """
    if system.n < 3:
        raise ValueError("at least 3 nodes are required")
    u0 = _finite(u0, "u0")
    system.b[1] -= system.lower[0] * u0   # lower[0] = A[1, 0] = -k_{1/2}/dx
    system.lower[0] = 0.0
    system.diag[0] = 1.0
    system.upper[0] = 0.0
    system.b[0] = u0
    return system


def apply_robin(system: TridiagonalSystem, k_half, dx: float, h: float,
                u_inf: float, q_last: float) -> TridiagonalSystem:
    """Impone -k(L) u'(L) = h [u(L) - u_inf] con un medio volumen de control.

    Balance en [x_{N-3/2}, L] (longitud dx/2), forma integrada (W/m^2):

        -(k_{N-3/2}/dx) u_{N-2} + (k_{N-3/2}/dx + h) u_{N-1} = (dx/2) q_{N-1} + h u_inf

    Parámetros
    ----------
    k_half : array_like, forma (N-1,)
        Conductividad en las interfaces; se usa el último valor k_{N-3/2}.
    dx : float
        Paso de malla (> 0).
    h : float
        Coeficiente de convección (> 0).
    u_inf : float
        Temperatura del fluido exterior.
    q_last : float
        Fuente en el nodo de frontera, q(L).
    """
    k_half = np.asarray(k_half, dtype=float)
    if k_half.shape != (system.n - 1,):
        raise ValueError("k_half must have length N-1")
    k_last = _finite(k_half[-1], "k_half[-1]")
    dx, h = _finite(dx, "dx"), _finite(h, "h")
    u_inf, q_last = _finite(u_inf, "u_inf"), _finite(q_last, "q_last")
    if k_last <= 0 or dx <= 0 or h <= 0:
        raise ValueError("k_half[-1], dx and h must be strictly positive")

    a = k_last / dx
    system.lower[-1] = -a                          # A[N-1, N-2]
    system.diag[-1] = a + h                        # A[N-1, N-1]
    system.b[-1] = 0.5 * dx * q_last + h * u_inf   # medio volumen: dx/2
    return system
