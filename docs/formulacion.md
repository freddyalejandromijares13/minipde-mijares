# Actividad 1 · Formulación del problema de difusión estacionaria

# Nota para Jesùs. Para ver las fòrmulas presionar CTRL + K, soltar, y luego presionar v

## 1. Fenómeno físico

Se estudia la **conducción de calor estacionaria** en una barra delgada de longitud $L$.
La barra tiene una conductividad térmica $k(x)$ que puede variar a lo largo de ella y recibe
una generación interna de calor $q(x)$ (por ejemplo, calentamiento eléctrico).
El extremo izquierdo se mantiene a una temperatura fija y el extremo derecho intercambia
calor por convección con un fluido a temperatura $u_\infty$.

La incógnita $u(x)$ es la temperatura estacionaria de la barra.

## 2. Modelo matemático

**Dominio:** $\Omega = (0, L)$.

**Ecuación (forma conservativa):**

$$
-\frac{d}{dx}\left[k(x)\,\frac{du}{dx}\right] = q(x), \qquad 0 < x < L
$$

**Condiciones de contorno:**

| Frontera | Tipo | Expresión | Interpretación |
|---|---|---|---|
| $x = 0$ | Dirichlet | $u(0) = u_0$ | Extremo en contacto con un depósito a temperatura fija |
| $x = L$ | Robin | $-k(L)\,u'(L) = h\,[u(L) - u_\infty]$ | El flujo que sale por conducción es igual al que el fluido retira por convección (ley de Newton) |

Se define el **flujo de calor** $J(x) = -k(x)\,u'(x)$, positivo en el sentido $+x$.
Con esta notación la ecuación se escribe $J'(x) = q(x)$: en régimen estacionario, la variación
del flujo en un tramo es igual al calor generado en ese tramo.

## 3. Variables, parámetros y unidades

| Símbolo | Significado | Unidades SI |
|---|---|---|
| $x$ | Posición a lo largo de la barra | m |
| $L$ | Longitud de la barra | m |
| $u(x)$ | Temperatura | K |
| $k(x)$ | Conductividad térmica | W/(m·K) |
| $q(x)$ | Fuente de calor volumétrica | W/m³ |
| $J(x)$ | Flujo de calor | W/m² |
| $u_0$ | Temperatura impuesta en $x=0$ | K |
| $h$ | Coeficiente de convección en $x=L$ | W/(m²·K) |
| $u_\infty$ | Temperatura del fluido exterior | K |

### Coherencia dimensional

- Flujo: $k\,\dfrac{du}{dx} \;\rightarrow\; \dfrac{\text{W}}{\text{m·K}}\cdot\dfrac{\text{K}}{\text{m}} = \dfrac{\text{W}}{\text{m}^2}$.
- Ecuación: $\dfrac{d}{dx}\!\left[k\,\dfrac{du}{dx}\right] \;\rightarrow\; \dfrac{\text{W/m}^2}{\text{m}} = \dfrac{\text{W}}{\text{m}^3}$, que coincide con las unidades de $q$. ✓
- Condición Robin: $k\,u' \;\rightarrow\; \text{W/m}^2$ y $h\,(u-u_\infty) \;\rightarrow\; \dfrac{\text{W}}{\text{m}^2\text{K}}\cdot\text{K} = \text{W/m}^2$. ✓

## 4. Supuestos y limitaciones

**Supuestos**

1. **Régimen estacionario:** no hay dependencia temporal ($\partial u/\partial t = 0$).
2. **Conducción unidimensional:** la sección transversal es constante y las caras laterales están aisladas, por lo que no hay pérdidas laterales.
3. **Modelo lineal:** $k$ depende solo de la posición, no de la temperatura.
4. **Parámetros admisibles:** $k(x) > 0$ en $[0, L]$, $h > 0$ constante, $L > 0$.
5. Se desprecian la radiación y la resistencia de contacto.

**Limitaciones**

- Si $k$ dependiera de $u$, el problema sería no lineal y requeriría iteración (Picard o Newton).
- Si hubiera pérdidas por las caras laterales (por ejemplo, una aleta), aparecería un término
  adicional del tipo $\frac{hP}{A}(u-u_\infty)$ en la ecuación.
- $h$ constante es una idealización; en la práctica depende de la geometría y del régimen de flujo.

**Buen planteamiento.** Con $k > 0$, $h > 0$ y una condición de Dirichlet en un extremo,
el problema tiene solución única. Por la misma razón, la matriz discreta que se obtendrá
será simétrica (con el escalado adecuado) y definida positiva.

## 5. Balance global de energía

Al integrar la ecuación en $[0, L]$:

$$
\underbrace{k(0)\,u'(0)}_{\text{sale por } x=0} \;+\; \underbrace{h\,[u(L)-u_\infty]}_{\text{sale por } x=L}
\;=\; \underbrace{\int_0^L q(x)\,dx}_{\text{generado}}
$$

Todo el calor generado en la barra debe salir por sus dos extremos. Este balance se usará
como verificación adicional de la solución numérica, junto con el **defecto de balance**
(la diferencia entre los dos miembros calculada con la solución discreta).

## 6. Caso 1: solución manufacturada (verificación)

**Objetivo:** disponer de una solución exacta conocida para medir el error y el orden
de convergencia del método. Las variables se toman sin dimensiones.

**Elección de datos:**

$$
L = 1, \qquad k(x) = 1 + x, \qquad u_{\text{ex}}(x) = 1 + \sin(\pi x), \qquad h = 1
$$

**Justificación de la elección:**

- **$k$ variable:** pone a prueba el cálculo de la conductividad en las interfaces.
- **$u$ no polinómica:** el error de truncamiento no se anula, así que se puede medir el orden.
- **$u'(L) \neq 0$:** la condición Robin intercambia flujo de verdad y queda verificada.
- **$u$ suave ($C^\infty$):** se puede esperar el orden formal del esquema.

**Deducción de la fuente:**

$$
u'(x) = \pi\cos(\pi x), \qquad k(x)\,u'(x) = (1+x)\,\pi\cos(\pi x)
$$

$$
\frac{d}{dx}\big[k\,u'\big] = \pi\cos(\pi x) - (1+x)\,\pi^2\sin(\pi x)
$$

$$
\boxed{\,q(x) = (1+x)\,\pi^2\sin(\pi x) - \pi\cos(\pi x)\,}
$$

**Deducción de los datos de contorno:**

- Dirichlet: $u_0 = u_{\text{ex}}(0) = 1$.
- Robin en $x = 1$: $u_{\text{ex}}(1) = 1$, $u_{\text{ex}}'(1) = -\pi$ y $k(1) = 2$, así que
  $-k(1)\,u_{\text{ex}}'(1) = 2\pi$.
  Con $h = 1$: $\;2\pi = 1\cdot\big(1 - u_\infty\big) \;\Rightarrow\; \boxed{\,u_\infty = 1 - 2\pi \approx -5.2832\,}$

**Comprobación del balance global (valor de referencia):**

$$
\int_0^1 q\,dx = \big[-k\,u'\big]_0^1 = 2\pi - (-\pi) = 3\pi \approx 9.4248
$$

- Sale por $x=0$: $k(0)\,u'(0) = \pi$.
- Sale por $x=1$: $h\,[u(1) - u_\infty] = 2\pi$.
- Suma: $3\pi$. ✓

## 7. Caso 2: caso físico (barra de material graduado)

**Descripción:** una barra metálica de 20 cm con composición graduada. Su conductividad
disminuye de forma lineal desde un extremo rico en aluminio hasta otro con conductividad
más baja. La barra se calienta de forma uniforme por efecto Joule. El extremo izquierdo está
unido a un bloque mantenido a 100 °C y el extremo derecho se enfría con aire ambiente.

| Parámetro | Valor | Comentario |
|---|---|---|
| $L$ | 0.2 m | Longitud de la barra |
| $k(x)$ | $k_A + (k_B - k_A)\,x/L$ | Variación lineal |
| $k_A = k(0)$ | 200 W/(m·K) | Orden de magnitud del aluminio |
| $k_B = k(L)$ | 50 W/(m·K) | Orden de magnitud del acero |
| $q$ | $1\times10^{5}$ W/m³ | Generación uniforme (efecto Joule) |
| $u_0$ | 373.15 K | 100 °C |
| $h$ | 25 W/(m²·K) | Convección con aire |
| $u_\infty$ | 298.15 K | 25 °C |

$k(x) \ge 50 > 0$ en todo el dominio, así que se cumple el supuesto 4.

**Comportamiento esperado (cualitativo, a contrastar con el resultado numérico):**

- Como $h$ es pequeño, el extremo derecho evacua poco calor. La mayor parte del calor generado
  debería salir por el extremo izquierdo, que está a temperatura fija.
- Como $J = -k\,u'$, donde $k$ es menor, el gradiente de temperatura debe ser mayor para
  transportar el mismo flujo. Se espera un perfil asimétrico, con más curvatura hacia $x = L$.
- La temperatura máxima podría superar a $u_0$ y situarse cerca del extremo derecho.

## 8. Resumen de datos que recibirá el solver

Para no fijar parámetros dentro del solver (requisito 3.3), el modelo recibirá:

| Dato | Tipo |
|---|---|
| `L` | `float > 0` |
| `k` | función `k(x) -> array`, con valores `> 0` |
| `q` | función `q(x) -> array` |
| `u0` | `float` |
| `h` | `float > 0` |
| `u_inf` | `float` |
| `n` | número de nodos, `int >= 3` |
