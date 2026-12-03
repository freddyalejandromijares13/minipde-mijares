# MiniPDE

Proyecto transversal de la asignatura **Métodos Numéricos en Ecuaciones
en Derivadas Parciales**.

## Objetivo

Desarrollar progresivamente un pequeño solver modular para ecuaciones
en derivadas parciales, aplicando:

- discretización espacial;
- condiciones de contorno;
- resolución de sistemas lineales y no lineales;
- integración temporal;
- análisis de estabilidad;
- verificación numérica;
- pruebas automatizadas;
- control de versiones con Git.

## Evolución prevista

| Versión | Contenido |
|---|---|
| v0.1 | Entorno, estructura, punto flotante y pruebas |
| v0.2 | Operadores de diferencias finitas |
| v0.3 | Ecuación de Poisson y condiciones de contorno |
| v0.4 | Solvers lineales y no lineales |
| v0.5 | Integradores temporales |
| v0.6 | Ecuación del calor |
| v0.7 | Ecuación de advección |
| v1.0 | Verificación, documentación y proyecto final |

## Instalación

### Crear el entorno virtual

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -e ".[dev]"
python -m pytest -q
```

## Ejemplos

```powershell
python examples/cancellation_demo.py
python examples/derivative_convergence.py
```

### v0.2
Operadores de diferencias finitas de segundo orden. Ejecute `python examples/derivative_convergence.py`.

### v0.3
Poisson 1D con Dirichlet y solución manufacturada. Ejecute `python examples/poisson_1d_dirichlet.py`.

### v0.4
Interfaz común `solve_linear_system`

---

## Actividad 1 · Difusión estacionaria con conductividad variable

Rama: `Actividad_1` · Etiqueta de entrega: `actividad1-v1.0`

### Problema

Conducción de calor estacionaria en una barra de longitud $L$:

$$
-\frac{d}{dx}\left[k(x)\,\frac{du}{dx}\right] = q(x),\quad 0<x<L,
\qquad u(0)=u_0,
\qquad -k(L)\,u'(L) = h\,[u(L)-u_\infty]
$$

Se discretiza la forma conservativa con flujos en los puntos intermedios, media armónica
para $k_{i+1/2}$, condición de Dirichlet simetrizada y condición Robin con medio volumen de
control. El esquema es de **segundo orden**. El sistema tridiagonal se resuelve con el
algoritmo de Thomas de MiniPDE y se compara con `scipy.sparse.linalg.spsolve` y
`numpy.linalg.solve`.

### Reproducir todos los resultados

Desde la raíz del repositorio (Windows, PowerShell):

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -e ".[dev]"
python -m pytest -q
python examples/activity1_diffusion.py
```

En Linux o macOS, el entorno se activa con `source .venv/bin/activate`.

> **Importante:** el script necesita que el paquete esté instalado (`pip install -e ".[dev]"`).
> `pytest` funciona sin instalarlo porque `pyproject.toml` añade `src/` a su ruta,
> pero `python examples/...` no.

### Salidas generadas

El script crea la carpeta `figures/` y escribe en ella:

| Archivo | Contenido |
|---|---|
| `convergence_table.csv` / `.md` | N, h, errores L∞ y L2, orden observado, residuo y defectos de balance (N = 21, 41, 81, 161) |
| `convergence_loglog.png` | Error frente a h en escala log-log con recta de referencia h² |
| `manufactured_solution.png` | Solución numérica frente a la manufacturada y error puntual |
| `physical_case.png` | Perfil de temperatura del caso físico con media armónica y aritmética, diferencia entre ambas y k(x) |
| `physical_case_summary.csv` / `.md` | Temperaturas, flujos por cada extremo y balance de energía del caso físico |
| `solver_comparison.csv` / `.md` | Thomas frente a SciPy y NumPy: diferencia, residuo y tiempo |

`figures/` está excluida en `.gitignore`: los resultados no se versionan porque se
regeneran siempre con el comando anterior.

### Casos estudiados

| Caso | Datos | Propósito |
|---|---|---|
| Manufacturado | $L=1$, $k=1+x$, $u=1+\sin(\pi x)$, $h=1$, $u_\infty = 1-2\pi$ | Verificación: errores, orden y balance ($\int q = 3\pi$) |
| Físico | Barra graduada de 0.2 m, $k$ lineal de 200 a 50 W/(m·K), $q = 10^5$ W/m³, $u_0 = 100$ °C, $h = 25$ W/(m²·K), $u_\infty = 25$ °C | Perfil de temperatura y comparación de medias |

### Organización del código

| Archivo | Responsabilidad |
|---|---|
| `docs/formulacion.md` | Modelo, unidades, supuestos, caso manufacturado y caso físico |
| `docs/discretizacion.md` | Derivación del esquema, fronteras, error de truncamiento y balance discreto |
| `src/minipde/mesh.py` | Malla uniforme (`uniform_grid`) |
| `src/minipde/operators.py` | Conductividad en interfaces (`interface_conductivity`) y ensamblaje interior (`assemble_diffusion_interior`) |
| `src/minipde/boundary_conditions.py` | Condiciones `apply_dirichlet` y `apply_robin` |
| `src/minipde/linear_solvers.py` | `TridiagonalSystem`, algoritmo de Thomas y `solve_linear_system` |
| `src/minipde/models/diffusion_stationary.py` | `DiffusionProblem`, `solve_diffusion` y `global_balance` |
| `src/minipde/verification.py` | Normas de error (`max_error`, `l2_error`), residuo y orden observado |
| `examples/activity1_diffusion.py` | Script único que genera todas las figuras y tablas |

### Pruebas

| Archivo | Qué verifica |
|---|---|
| `tests/test_interface_conductivity.py` | Medias armónica y aritmética y validación de k |
| `tests/test_assembly.py` | Sistema tridiagonal, ensamblaje interior, simetría y conservación |
| `tests/test_boundary_conditions.py` | Filas Dirichlet y Robin (factor dx/2) y caso de referencia lineal exacto |
| `tests/test_diffusion_stationary.py` | Caso manufacturado: precisión, orden 2, solvers, residuo y balance |

### Historial de la actividad

| Etiqueta | Hito |
|---|---|
| `actividad1-v0.1` | Formulación |
| `actividad1-v0.2` | Discretización |
| `actividad1-v0.3` | Componentes: interfaces, ensamblaje y fronteras con tests |
| `actividad1-v0.4` | Solver completo verificado con solución manufacturada |
| `actividad1-v1.0` | Versión entregada |
# Jesús, le he removido los tags a los primeros commits y preferí colocarle a la última la v1.0
