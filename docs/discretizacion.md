# Actividad 1 · Discretización por diferencias finitas conservativas

Este documento deriva el esquema numérico para

$$
-\frac{d}{dx}\left[k(x)\,\frac{du}{dx}\right] = q(x),\quad 0<x<L,\qquad
u(0)=u_0,\qquad -k(L)\,u'(L) = h_c\,[u(L)-u_\infty]
$$

> **Notación.** Para no confundir el paso de malla con el coeficiente de convección,
> en este documento el paso de malla se escribe $h$ y el coeficiente de convección $h_c$.
> En el código serán `dx` y `h`, respectivamente.

## 1. Malla y numeración de nodos

Se usa una malla **uniforme** de $N$ nodos, generada con `minipde.mesh.uniform_grid(0, L, N)`:

$$
x_i = i\,h,\qquad i = 0,1,\dots,N-1,\qquad h = \frac{L}{N-1}
$$

Los **puntos intermedios** (interfaces) son $x_{i+1/2} = x_i + h/2$, con $i = 0,\dots,N-2$.
En ellos se evalúa el flujo de calor $J = -k\,u'$.

```
 x_0      x_1      x_2            x_{N-2}   x_{N-1}=L
  o---|----o---|----o--- ... ---|----o---|----o
     x_1/2    x_3/2                    x_{N-3/2}
 Dirichlet                                    Robin
```

Cada nodo $i$ tiene asociado un **volumen de control**:

| Nodo | Volumen de control | Longitud |
|---|---|---|
| $i = 0$ | (fila de Dirichlet, no hay balance) | — |
| $1 \le i \le N-2$ | $[x_{i-1/2},\ x_{i+1/2}]$ | $h$ |
| $i = N-1$ | $[x_{N-3/2},\ L]$ (medio volumen) | $h/2$ |

**Incógnitas:** $U = (u_0, u_1, \dots, u_{N-1})^T$, con $u_i \approx u(x_i)$. Son $N$ incógnitas en total.

## 2. Conductividad en las interfaces: media armónica

Se calcula $k_{i+1/2}$ a partir de los valores nodales $k_i = k(x_i)$:

$$
\boxed{\,k_{i+1/2} = \frac{2\,k_i\,k_{i+1}}{k_i + k_{i+1}}\,}
$$

**Justificación física.** Entre dos nodos, el calor atraviesa dos medias celdas en serie,
cada una de longitud $h/2$. Sus resistencias térmicas (por unidad de área) se suman:

$$
R = \frac{h/2}{k_i} + \frac{h/2}{k_{i+1}}
\quad\Rightarrow\quad
k_{i+1/2} = \frac{h}{R} = \frac{2\,k_i k_{i+1}}{k_i+k_{i+1}}
$$

La media armónica es, por tanto, la conductividad equivalente de dos resistencias en serie.
Si $k$ cambia de forma brusca (por ejemplo, en una unión de dos materiales), el valor bajo
domina, como ocurre en la realidad. La media aritmética, en cambio, sobrestimaría el flujo.

**Precisión con $k$ suave.** Al desarrollar en serie de Taylor alrededor de $x_{i+1/2}$:

$$
\frac{k_i+k_{i+1}}{2} = k(x_{i+1/2}) + \frac{h^2}{8}k'' + O(h^4),
\qquad
\frac{2k_ik_{i+1}}{k_i+k_{i+1}} = k(x_{i+1/2}) + h^2\left(\frac{k''}{8} - \frac{(k')^2}{4k}\right) + O(h^4)
$$

Las dos medias aproximan $k(x_{i+1/2})$ con error $O(h^2)$, así que ninguna degrada el orden
del esquema. La aritmética se dejará como opción en el código para compararlas.

## 3. Nodos interiores: balance de flujos

Se integra la ecuación sobre el volumen de control $[x_{i-1/2}, x_{i+1/2}]$:

$$
\int_{x_{i-1/2}}^{x_{i+1/2}} \frac{dJ}{dx}\,dx = J_{i+1/2} - J_{i-1/2} = \int_{x_{i-1/2}}^{x_{i+1/2}} q\,dx
$$

Esta igualdad es **exacta**: el flujo que sale menos el que entra es igual al calor generado
en la celda. Las aproximaciones se introducen ahora:

- Flujo en la interfaz (diferencia centrada): $J_{i+1/2} \approx -k_{i+1/2}\,\dfrac{u_{i+1}-u_i}{h}$
- Fuente (regla del punto medio): $\displaystyle\int q\,dx \approx h\,q_i$

Al sustituir se obtiene la **ecuación del nodo $i$** ($1 \le i \le N-2$):

$$
\boxed{\,\frac{1}{h}\Big[-k_{i-1/2}\,u_{i-1} + \big(k_{i-1/2}+k_{i+1/2}\big)\,u_i - k_{i+1/2}\,u_{i+1}\Big] = h\,q_i\,}
$$

**Forma de escritura.** Las ecuaciones se escriben en **forma integrada** (de volúmenes finitos):
cada fila es un balance de energía en W/m². Se elige esta forma por dos motivos:

1. La matriz resulta **simétrica** (ver §6).
2. Al sumar las filas, los flujos interiores se cancelan y se obtiene directamente el
   balance global discreto (ver §7).

Si se divide entre $h$, se recupera la forma clásica de diferencias finitas, con $1/h^2$.

## 4. Frontera izquierda: condición de Dirichlet

**Fila $i = 0$:** se impone directamente

$$
u_0 = u_0^{\text{dato}} \quad\Rightarrow\quad A_{00} = 1,\quad b_0 = u_0^{\text{dato}}
$$

**Simetrización (fila $i = 1$).** La ecuación del nodo 1 contiene el término
$-\frac{k_{1/2}}{h}\,u_0$, cuyo valor ya se conoce. Se traslada al segundo miembro:

$$
A_{10} = 0,\qquad b_1 = h\,q_1 + \frac{k_{1/2}}{h}\,u_0^{\text{dato}}
$$

Así la matriz sigue siendo simétrica, y la solución no cambia porque $u_0$ es conocido.

## 5. Frontera derecha: condición Robin con medio volumen de control

El nodo $x_{N-1} = L$ está en la frontera, por lo que solo tiene **medio volumen**,
$[x_{N-3/2}, L]$, de longitud $h/2$. El balance exacto en ese volumen es:

$$
J(L) - J_{N-3/2} = \int_{x_{N-3/2}}^{L} q\,dx
$$

Los tres términos se aproximan así:

- **Flujo en $x = L$:** la condición Robin da **exactamente** $J(L) = h_c\,[u_{N-1} - u_\infty]$.
  No hace falta aproximar ninguna derivada en la frontera.
- **Flujo en la interfaz:** $J_{N-3/2} \approx -k_{N-3/2}\,\dfrac{u_{N-1}-u_{N-2}}{h}$.
- **Fuente:** $\displaystyle\int q\,dx \approx \frac{h}{2}\,q_{N-1}$.

**Ecuación del nodo $i = N-1$:**

$$
\boxed{\,-\frac{k_{N-3/2}}{h}\,u_{N-2} + \left(\frac{k_{N-3/2}}{h} + h_c\right)u_{N-1} = \frac{h}{2}\,q_{N-1} + h_c\,u_\infty\,}
$$

**Observaciones:**

- El término $h_c$ en la diagonal hace que esta fila sea **estrictamente diagonal dominante**.
- El dato $u_\infty$ entra solo en el vector $b$.
- **Error común que se evita:** usar un volumen completo $h\,q_{N-1}$ en lugar de $\frac{h}{2}q_{N-1}$.
  Ese error añade una fuente espuria de $\frac{h}{2}q_{N-1}$ en la frontera, lo que introduce un error
  $O(h)$ en el balance y reduce el orden global a 1.

## 6. Sistema algebraico: estructura tridiagonal

El sistema $A\,U = b$ tiene la forma (con $a_i = k_{i+1/2}/h$):

$$
\begin{pmatrix}
1 & 0 & & & & \\
0 & a_0+a_1 & -a_1 & & & \\
 & -a_1 & a_1+a_2 & -a_2 & & \\
 & & \ddots & \ddots & \ddots & \\
 & & & -a_{N-3} & a_{N-3}+a_{N-2} & -a_{N-2} \\
 & & & & -a_{N-2} & a_{N-2}+h_c
\end{pmatrix}
\begin{pmatrix} u_0 \\ u_1 \\ u_2 \\ \vdots \\ u_{N-2} \\ u_{N-1}\end{pmatrix}
=
\begin{pmatrix} u_0^{\text{dato}} \\ h q_1 + a_0 u_0^{\text{dato}} \\ h q_2 \\ \vdots \\ h q_{N-2} \\ \tfrac{h}{2} q_{N-1} + h_c u_\infty\end{pmatrix}
$$

**Propiedades:**

| Propiedad | Motivo | Consecuencia |
|---|---|---|
| Tridiagonal | Cada nodo solo se acopla con sus vecinos | Basta con almacenar 3 diagonales y resolver en $O(N)$ |
| Simétrica | $A_{i,i+1} = A_{i+1,i} = -a_i$ (gracias a §3 y §4) | — |
| Diagonal dominante | Filas interiores: igualdad; fila Robin: estricta ($h_c > 0$) | Con la fila Dirichlet, la matriz es **no singular** |
| Definida positiva | Simétrica, diagonal dominante e irreducible, con $k > 0$ | El algoritmo de **Thomas es estable sin pivoteo** |

Esto justifica usar `minipde.linear_solvers.thomas` como solver propio y
`spsolve` / `np.linalg.solve` como referencia.

## 7. Balance global discreto

Al **sumar las filas** $i = 1,\dots,N-1$, los flujos en las interfaces interiores se cancelan
(suma telescópica) y queda:

$$
\underbrace{\left[\frac{k_{1/2}}{h}(u_1-u_0) + \frac{h}{2}q_0\right]}_{F_0:\ \text{sale por } x=0}
\;+\;
\underbrace{h_c\,(u_{N-1}-u_\infty)}_{F_L:\ \text{sale por } x=L}
\;=\;
\underbrace{h\left[\tfrac{1}{2}q_0 + \sum_{i=1}^{N-2} q_i + \tfrac{1}{2}q_{N-1}\right]}_{Q_h:\ \text{regla del trapecio}}
$$

Aquí se ha sumado $\frac{h}{2}q_0$ a ambos lados. Ese término es la fuente del medio volumen
del nodo 0, lo que equivale a calcular el flujo en $x = 0$ con un balance en $[0, h/2]$.

Se definen dos indicadores:

| Indicador | Definición | Valor esperado | Qué comprueba |
|---|---|---|---|
| **Defecto de balance discreto** | $\lvert F_0 + F_L - Q_h\rvert$ | $\approx$ error de redondeo ($10^{-12}$) | Que el ensamblaje es conservativo y que el sistema se resolvió bien |
| **Defecto de balance exacto** | $\lvert F_0 + F_L - \int_0^L q\,dx\rvert$ | $O(h^2)$ | Consistencia con el problema continuo (en el caso manufacturado, $\int q = 3\pi$) |

## 8. Error de truncamiento y orden esperado

**Nodos interiores.** Se sustituye la solución exacta en la ecuación discreta (dividida entre $h$)
y se desarrolla en serie de Taylor. Con $k_{i+1/2} = k(x_{i+1/2})$ exacta:

$$
\frac{u(x_{i+1})-u(x_i)}{h} = u'(x_{i+1/2}) + \frac{h^2}{24}u'''(x_{i+1/2}) + O(h^4)
$$

$$
\tau_i = -\frac{h^2}{24}\Big[(k\,u')''' + (k\,u''')'\Big]_{x_i} + O(h^4)
$$

Si $k$ es constante, la expresión se reduce al resultado clásico $\tau_i = -\frac{k\,h^2}{12}u^{(4)}(x_i)$.

Con la media armónica aparece un término adicional, también de orden $h^2$:
$-h^2\big[g\,u'\big]'$, con $g = \frac{k''}{8} - \frac{(k')^2}{4k}$.

**Error de truncamiento interior: $O(h^2)$.**

**Nodo Robin.** Si la ecuación del medio volumen se divide entre $h/2$, el error de
truncamiento local es $O(h)$, porque la fuente se evalúa en el extremo del medio volumen y no
en su centro. **Sin embargo, el error global sigue siendo $O(h^2)$**: el error en un único nodo de
frontera se ve multiplicado por el tamaño de su volumen ($h/2$) en la solución global.
Es un resultado conocido de los esquemas de volúmenes finitos con medias celdas en la frontera.

**Nodo Dirichlet.** Es exacto: $\tau_0 = 0$.

### Orden esperado

$$
\|u_h - u\|_\infty = O(h^2),\qquad \|u_h - u\|_{L^2} = O(h^2)
$$

El estudio de convergencia con $N = 21, 41, 81, 161$ debe dar $p \approx 2$.
Si $p \approx 1$, hay que revisar en primer lugar el factor $\frac{h}{2}$ de la fila Robin
(advertencia del enunciado, §5).
