"""Actividad 1 · Difusión estacionaria con conductividad variable.

Genera TODOS los resultados del informe con un único comando:

    python examples/activity1_diffusion.py

Salidas (en la carpeta figures/ del repositorio):
    convergence_table.csv / .md     Tabla del estudio de convergencia (caso manufacturado)
    convergence_loglog.png          Error frente a h en escala log-log con referencia h^2
    manufactured_solution.png       Solución numérica frente a la manufacturada (figura principal)
    physical_case.png               Perfil de temperatura del caso físico (media armónica y aritmética)
    physical_case_summary.csv / .md Temperaturas y balance de energía del caso físico
    solver_comparison.csv / .md     Thomas frente a SciPy y NumPy
"""
from pathlib import Path
import csv
import time

import matplotlib

matplotlib.use("Agg")  # sin ventanas: las figuras solo se guardan en disco
import matplotlib.pyplot as plt
import numpy as np

from minipde.models.diffusion_stationary import (
    DiffusionProblem,
    global_balance,
    solve_diffusion,
)
from minipde.verification import l2_error, max_error, observed_order

# Ruta relativa a la raíz del repositorio (sin rutas absolutas)
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures"

MESHES = (21, 41, 81, 161)
KELVIN = 273.15


# ---------------------------------------------------------------------------
# Definición de los casos (docs/formulacion.md, §6 y §7)
# ---------------------------------------------------------------------------

def manufactured_case():
    """Caso 1: L = 1, k = 1 + x, u = 1 + sin(pi x), h = 1 (sin dimensiones)."""
    problem = DiffusionProblem(
        L=1.0,
        k=lambda x: 1.0 + x,
        q=lambda x: (1.0 + x) * np.pi**2 * np.sin(np.pi * x) - np.pi * np.cos(np.pi * x),
        u0=1.0,
        h=1.0,
        u_inf=1.0 - 2.0 * np.pi,
    )

    def u_exact(x):
        return 1.0 + np.sin(np.pi * x)

    q_integral = 3.0 * np.pi
    return problem, u_exact, q_integral


def physical_case():
    """Caso 2: barra de material graduado, k lineal de 200 a 50 W/(m·K)."""
    L, k_a, k_b = 0.2, 200.0, 50.0
    q0 = 1.0e5
    problem = DiffusionProblem(
        L=L,
        k=lambda x: k_a + (k_b - k_a) * x / L,
        q=lambda x: q0,
        u0=100.0 + KELVIN,
        h=25.0,
        u_inf=25.0 + KELVIN,
    )
    q_integral = q0 * L
    return problem, q_integral


# ---------------------------------------------------------------------------
# Utilidades de salida
# ---------------------------------------------------------------------------

def _is_number(text):
    """True si la celda es un número (o el marcador '—' de valor no disponible)."""
    if text == "—":
        return True
    try:
        float(text)
        return True
    except ValueError:
        return False


def format_markdown(rows, headers):
    """Tabla Markdown con columnas del mismo ancho.

    Las columnas numéricas se alinean a la derecha y las de texto a la izquierda,
    tanto al imprimirlas en la terminal como en el archivo .md (alineación '---:').
    """
    cells = [[str(c) for c in row] for row in rows]
    columns = list(zip(*cells))
    widths = [max(len(h), *(len(c) for c in col)) for h, col in zip(headers, columns)]
    numeric = [all(_is_number(c) for c in col) for col in columns]

    def line(values):
        parts = [v.rjust(w) if num else v.ljust(w)
                 for v, w, num in zip(values, widths, numeric)]
        return "| " + " | ".join(parts) + " |"

    separator = "|" + "|".join(
        ("-" * (w + 1) + ":") if num else ("-" * (w + 2))
        for w, num in zip(widths, numeric)
    ) + "|"
    return "\n".join([line(headers), separator, *(line(r) for r in cells)]) + "\n"


def write_table(rows, headers, name):
    """Guarda una tabla como CSV y como Markdown alineado (para pegar en el informe)."""
    with open(OUT / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(headers)
        writer.writerows(rows)
    (OUT / f"{name}.md").write_text(format_markdown(rows, headers), encoding="utf-8")


def fmt(value, spec=".3e"):
    return "—" if value is None else format(value, spec)


# ---------------------------------------------------------------------------
# 1. Estudio de convergencia (caso manufacturado)
# ---------------------------------------------------------------------------

def convergence_study():
    problem, u_exact, q_integral = manufactured_case()
    h, e_inf, e_l2, res, bal_disc, bal_exact = [], [], [], [], [], []
    solutions = {}
    for n in MESHES:
        sol = solve_diffusion(problem, n)
        exact = u_exact(sol.x)
        bal = global_balance(sol, problem, q_integral=q_integral)
        h.append(sol.dx)
        e_inf.append(max_error(sol.u, exact))
        e_l2.append(l2_error(sol.u, exact, sol.dx))
        res.append(sol.residual())
        bal_disc.append(bal.discrete_defect)
        bal_exact.append(bal.exact_defect)
        solutions[n] = sol

    p_inf = [None, *observed_order(h, e_inf)]
    p_l2 = [None, *observed_order(h, e_l2)]

    headers = ["N", "h", "Error L∞", "Error L2", "p (L∞)", "p (L2)",
               "Residuo ‖Au−b‖", "Defecto balance discreto", "Defecto balance exacto"]
    rows = [
        [n, fmt(h[i], ".5f"), fmt(e_inf[i]), fmt(e_l2[i]), fmt(p_inf[i], ".3f"),
         fmt(p_l2[i], ".3f"), fmt(res[i]), fmt(bal_disc[i]), fmt(bal_exact[i])]
        for i, n in enumerate(MESHES)
    ]
    write_table(rows, headers, "convergence_table")

    # Figura log-log con referencia h^2
    h_arr = np.array(h)
    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.loglog(h_arr, e_inf, "o-", label=r"Error $L^\infty$")
    ax.loglog(h_arr, e_l2, "s-", label=r"Error $L^2$")
    ax.loglog(h_arr, 2 * e_inf[0] * (h_arr / h_arr[0])**2, "k--", label=r"Referencia $\propto h^2$")
    ax.set_xlabel(r"Paso de malla $h$ [-]")
    ax.set_ylabel("Error [-]")
    ax.set_title("Convergencia: solución manufacturada")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "convergence_loglog.png", dpi=200)
    plt.close(fig)

    # Figura principal: solución numérica frente a manufacturada (malla más fina)
    sol = solutions[MESHES[-1]]
    coarse = solutions[MESHES[0]]
    x_fine = np.linspace(0.0, problem.L, 400)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.5, 6), sharex=True,
                                   gridspec_kw={"height_ratios": [2, 1]})
    ax1.plot(x_fine, u_exact(x_fine), "k-", lw=1.5, label=r"Manufacturada $1+\sin(\pi x)$")
    ax1.plot(coarse.x, coarse.u, "o", ms=5, mfc="none", label=f"Numérica, N = {MESHES[0]}")
    ax1.set_ylabel(r"$u(x)$ [-]")
    ax1.set_title("Caso manufacturado: solución numérica y exacta")
    ax1.grid(alpha=0.3)
    ax1.legend()
    for s in (coarse, sol):
        ax2.plot(s.x, s.u - u_exact(s.x), label=f"N = {len(s.x)}")
    ax2.set_xlabel(r"$x$ [-]")
    ax2.set_ylabel(r"$u_h - u$ [-]")
    ax2.grid(alpha=0.3)
    ax2.legend()
    fig.tight_layout()
    fig.savefig(OUT / "manufactured_solution.png", dpi=200)
    plt.close(fig)

    print("\n== Estudio de convergencia (caso manufacturado) ==")
    print((OUT / "convergence_table.md").read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# 2. Caso físico: barra de material graduado
# ---------------------------------------------------------------------------

def physical_study(n=161):
    problem, q_integral = physical_case()
    results = {mean: solve_diffusion(problem, n, mean=mean) for mean in ("harmonic", "arithmetic")}
    harm, arit = results["harmonic"], results["arithmetic"]
    diff = np.max(np.abs(harm.u - arit.u))

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(6.5, 8), sharex=True,
                                        gridspec_kw={"height_ratios": [2, 1, 1]})
    x_cm = harm.x * 100
    ax1.plot(x_cm, harm.u - KELVIN, "-", lw=2, label="Media armónica")
    ax1.plot(x_cm, arit.u - KELVIN, "--", lw=1.5, label="Media aritmética")
    i_max = int(np.argmax(harm.u))
    ax1.plot(x_cm[i_max], harm.u[i_max] - KELVIN, "rv", ms=8,
             label=f"Máximo: {harm.u[i_max] - KELVIN:.2f} °C en x = {x_cm[i_max]:.1f} cm")
    ax1.set_ylabel("Temperatura [°C]")
    ax1.set_title(f"Caso físico: barra de material graduado (N = {n})")
    ax1.grid(alpha=0.3)
    ax1.legend(loc="lower right")
    ax2.plot(x_cm, (harm.u - arit.u) * 1e3, "C3-")
    ax2.set_ylabel("T_arm − T_arit [mK]")
    ax2.grid(alpha=0.3)
    ax3.plot(x_cm, problem.k(harm.x), "C2-")
    ax3.set_xlabel("Posición x [cm]")
    ax3.set_ylabel("k(x) [W/(m·K)]")
    ax3.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "physical_case.png", dpi=200)
    plt.close(fig)

    headers = ["Media", "T(0) [°C]", "T(L) [°C]", "T máx [°C]", "x(T máx) [cm]",
               "F0 [W/m²]", "FL [W/m²]", "Generado [W/m²]", "Defecto balance discreto",
               "Defecto balance exacto"]
    rows = []
    names = {"harmonic": "armónica", "arithmetic": "aritmética"}
    for mean, s in results.items():
        bal = global_balance(s, problem, q_integral=q_integral)
        j = int(np.argmax(s.u))
        rows.append([
            names[mean], f"{s.u[0] - KELVIN:.3f}", f"{s.u[-1] - KELVIN:.3f}",
            f"{s.u[j] - KELVIN:.3f}", f"{s.x[j] * 100:.2f}",
            f"{bal.flux_left:.1f}", f"{bal.flux_right:.1f}", f"{q_integral:.1f}",
            fmt(bal.discrete_defect), fmt(bal.exact_defect),
        ])
    write_table(rows, headers, "physical_case_summary")

    print("\n== Caso físico (barra graduada) ==")
    print((OUT / "physical_case_summary.md").read_text(encoding="utf-8"))
    print(f"Máxima diferencia armónica - aritmética: {diff:.3e} K")


# ---------------------------------------------------------------------------
# 3. Comparación de solvers lineales
# ---------------------------------------------------------------------------

def solver_comparison(sizes=(161, 2001), repeats=5):
    problem, _, _ = manufactured_case()
    headers = ["N", "Método", "Máx ‖u − u_thomas‖∞", "Residuo ‖Au−b‖", "Tiempo mínimo [s]"]
    rows = []
    for n in sizes:
        reference = solve_diffusion(problem, n, method="thomas")
        for method in ("thomas", "sparse_direct", "dense_direct"):
            times = []
            for _ in range(repeats):
                t0 = time.perf_counter()
                sol = solve_diffusion(problem, n, method=method)
                times.append(time.perf_counter() - t0)
            rows.append([n, method, fmt(np.max(np.abs(sol.u - reference.u))),
                         fmt(sol.residual()), fmt(min(times))])
    write_table(rows, headers, "solver_comparison")
    print("\n== Comparación de solvers (incluye ensamblaje) ==")
    print((OUT / "solver_comparison.md").read_text(encoding="utf-8"))


def main():
    OUT.mkdir(exist_ok=True)
    convergence_study()
    physical_study()
    solver_comparison()
    print(f"\nResultados guardados en: {OUT.relative_to(ROOT)}/")


if __name__ == "__main__":
    main()
