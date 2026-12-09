# Evaporación de amoníaco en un tanque criogénico: propiedades del vapor locales vs promediadas

> Proyecto individual · IIQ3843 Procesamiento de hidrógeno para energías sostenibles 
> Autora: Victoria Herceg

## 1. La tecnología y su impacto en la transición energética
El año 2020 Chile se propuso, mediante su Estrategia Nacional de Hidrógeno Verde, producir el hidrógeno verde más barato del mundo hacia 2030 y ubicarse entre los mayores exportadores globales hacia 2040 (Ministerio de Energía, 2020). La meta fijaba un costo nivelado del hidrógeno (el precio promedio por kilo a lo largo de la vida del proyecto) de USD 1,3 a 1,4/kg para 2030; hoy, sin embargo, ese costo se estima en torno a USD 3,1/kg por limitaciones de infraestructura y de las cadenas de suministro (Schneider et al., 2026). Con márgenes tan ajustados, cada pérdida de producto pesa en la economía del negocio.

Transportar ese hidrógeno por barco obliga a licuarlo, y licuarlo exige enfriarlo hasta −253 °C, lo que complica y encarece su manejo. Por eso, en lugar de exportarlo como hidrógeno líquido, gran parte se convierte en amoníaco (NH₃): lleva un 17,8 % de hidrógeno en masa, se licúa a solo −33 °C y aprovecha la infraestructura portuaria existente, lo que lo vuelve el vector preferido para exportar energía a larga distancia (Aziz et al., 2020). Así, el amoníaco verde se ha vuelto el eje de la estrategia exportadora chilena, con Antofagasta/Mejillones y Magallanes como polos de producción.

El amoníaco verde se almacena en tanques criogénicos y, por bien aislado que esté el tanque, siempre se filtra algo de calor desde el ambiente: una fracción del líquido se evapora cada día y genera el boil-off gas (BOG). Esa tasa de evaporación (boil-off rate, BOR) es del orden de 0,04 % del inventario por día en tanques refrigerados de amoníaco (Belapurkar, s.f.). Para dimensionar la pérdida, tomemos un tanque de 25.000 m³: con una densidad del líquido $`\rho_L`$ ≈ 682 kg/m³ almacena unas 17.000 toneladas de amoníaco, un tamaño realista dentro del rango típico de los tanques totalmente refrigerados, cuya capacidad va de 10.000 a 30.000 t y llega hasta 50.000 t en los mayores (Storti et al., 2013). A 0,04 % diario se evaporan unas 6,8 t cada día; acumuladas a lo largo del año (×365) suman ~2.500 t, cerca del 15 % del inventario. A ~USD 800/t de amoníaco verde (IMARC Group, 2025), equivalen a unos USD 2 millones al año por tanque.

Pero la pérdida no es solo un problema económico, sino también de seguridad y ambiental. En lo económico, cada tonelada venteada es ingreso perdido en un negocio de márgenes ajustados. En lo relativo a la seguridad, el BOG presuriza el tanque y obliga a ventearlo para evitar una sobrepresión, y lo que se libera es un gas tóxico y corrosivo. En lo ambiental, ventear el producto contradice el propósito mismo de producir energía limpia; el fenómeno ocurre en los dos criogénicos, pero en el hidrógeno el costo climático es aún más directo: su potencial de calentamiento global indirecto se estima en 11,6 ± 2,8 veces el del CO₂ a 100 años (Sand et al., 2023).

Para anticipar cuánto se pierde, los ingenieros recurren a modelos de simulación como CryoEvap, un software 1-D de código abierto para la evaporación de líquidos criogénicos (Huerta & Vesovic, 2025), la herramienta base de este proyecto. Predecir bien el BOR es lo que permite dimensionar la aislación, el venteo y la re-licuefacción y cumplir los contratos de suministro; ahí es donde un modelo de evaporación más preciso aporta directamente a la transición energética chilena.



## 2. La brecha, la modificación y el resultado principal
![Residuo del balance de energía del vapor vs. paso de malla: el caso base (negro) se aleja de la conservación al refinar y el caso con propiedades locales (rojo y azul) converge a cero.](figs/fig00_conservacion_transitorio.png)

*Figura 1. Residuo del balance de energía del vapor (normalizado por el calor que entra al vapor) en función del paso de malla Δz, para un tanque de amoníaco tipo Mejillones en régimen transitorio. La banda gris marca el criterio de conservación |residuo| < 1 %. El caso base con propiedades promediadas (B, negro) se aleja de la conservación al refinar la malla y tiende al sesgo que predice el promediado de la densidad (ρ̄_V/ρ_V,sat − 1 = −2,02 %, línea punteada). El caso con propiedades locales (C, rojo) tiene un residuo puramente numérico que desaparece al refinar. La variante sin el sesgo de la velocidad de interfaz (azul) queda unas 0,1 unidades porcentuales por encima de C, pero converge a cero al mismo ritmo, lo que muestra que la conclusión no depende de cómo se trate ese término.*


**La brecha.** CryoEvap ya evalúa con la temperatura la densidad, la conductividad térmica y la capacidad calorífica del vapor, y lo hace nodo por nodo a lo largo del tanque. Sin embargo, antes de resolver el transporte de energía, reemplaza esos valores por un único promedio para toda la columna de vapor. Ningún trabajo había cuantificado cuánto error introduce ese valor promediado en la predicción de la evaporación diaria: esa es la brecha que deja la literatura, y la que este trabajo busca medir.

Respecto de la CR1, el enfoque de la brecha cambió tras estudiar el código. Allí se había planteado sobre la viscosidad y el calor latente evaluados como constantes; sin embargo, el modelo de CryoEvap es isobárico (con ΔH_LV constante por construcción) y no usa la viscosidad del vapor en el balance de energía, de modo que esas propiedades no son el punto de entrada. La brecha se reformuló entonces sobre las propiedades que el modelo sí emplea (ρ, k, c_p): medir el error de promediarlas en el espacio frente a evaluarlas localmente.

**La modificación.** La extensión es una subclase de la clase `Tank` de CryoEvap (en `src/tank_steady.py` para el estacionario y `src/tank_transient.py` para el transitorio) que sobrescribe dos cosas: cómo se evalúan las propiedades del vapor y cómo se construye la ecuación de energía. En lugar del promedio único, evalúa ρ, k y c_p en cada nodo con CoolProp y las mantiene locales dentro de la ecuación escrita en forma conservativa, con la conductividad tomada en las caras entre nodos mediante media armónica (que preserva la continuidad del flujo de calor en la cara entre dos nodos de conductividad distinta). La localidad se puede activar o desactivar por propiedad (ρ, k, c_p) de forma independiente, de modo que con las tres desactivadas el código vuelve a entregar exactamente el caso base de CryoEvap. Eso funciona como prueba de regresión, se confirma que la extensión reproduce el original sin modificarlo.

**El resultado principal.** El residuo se mide cerrando el balance de energía del vapor y normalizándolo por el calor que entra a esa fase. Al refinar la malla, el caso base no mejora: en lugar de bajar, se aleja de la conservación y tiende al sesgo que deja promediar la densidad (ρ̄_V/ρ_V,sat − 1 = −2,02 %), lo que indica que es un error del modelo y no de la discretización. El caso con propiedades locales, en cambio, tiene un residuo solamente numérico que desaparece al refinar: en la malla más gruesa aún está en +1,2 % (fuera de la banda), entra en |residuo| < 1 % a partir de Δz = 0,025 m y converge hacia cero. Este comportamiento no depende de cómo se trate la velocidad de interfaz ya que la variante sin ese término queda unas 0,1 unidades porcentuales más arriba, pero converge a cero al mismo ritmo.

Por otro lado, al mirar la cantidad que de verdad importa, el BOR, la diferencia entre B y C resulta despreciable (ε_BOR del orden de 10⁻³ %), y la razón está en qué calores alimentan la evaporación. El calor que vuelve del vapor a la interfaz por las paredes, Q̇_wi = η_w Q̇_V, depende solo de la temperatura media del vapor T̄_V, que es casi idéntica en B y en C, así que no cambia entre ambos. El que sí cambia, el que cruza la interfaz por conducción (Q̇_VL), depende del gradiente local en la interfaz, pero aporta una fracción minúscula del calor total que llega al líquido. Por eso corregir el perfil del vapor mejora la conservación local pero casi no mueve el BOR.

Como verificación de orden de magnitud, el modelo aplicado a un tanque de amoníaco tipo Mejillones (un caso supuesto) predice 0,025 %/día, consistente con el boil-off de diseño < 0,04 %/día que reporta la industria (Belapurkar, s.f.). Los parámetros del tanque se fijaron a partir de fuentes industriales y climáticas, con el detalle de cada valor y su fuente documentado en `tests/conftest.py`: el rango de tamaños de tanques refrigerados de amoníaco proviene de la Comisión Europea (JRC, s.f.), la temperatura ambiente corresponde al clima de Antofagasta/Mejillones (Climates to Travel, s.f.) y las propiedades del amoníaco se obtienen de CoolProp/NIST (Bell et al., 2014).

El modelo físico y matemático completo está en [`modelo.md`](modelo.md).

## 3. Instalación

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

La última línea instala también CryoEvap (código base de F. Huerta) desde el
commit fijado en `requirements.txt`. CryoEvap se usa sin modificar; este proyecto
lo extiende por subclase en `src/`.

## 4. Reproducir los resultados y las figuras

Desde la raíz del repo, con el entorno activado. Cada script guarda primero los
datos crudos en `results/` (CSV) y luego la figura en `figs/` (PDF y PNG, 300 dpi).

```bash
python scripts/fig00_conservacion_transitorio.py   # figura principal (B vs C, transitorio) (~3 min)
python scripts/caso_amoniaco.py                     # caso base (B) sobre el tanque de amoníaco
python scripts/fig01_perfiles.py                    # perfiles de temperatura del vapor
python scripts/fig05_convergencia_malla.py          # convergencia de malla (estacionario)
python scripts/tab01_balance_vapor.py               # balance de energía del vapor
python scripts/tab02_epsilon_bor.py                 # eps_BOR por propiedad (~2 min)
```

Verificación del código:

```bash
python -m pytest tests/ -q                          # 66 tests
```

La conservación se verifica con el balance de energía del vapor normalizado por el
calor que entra al vapor (error < 1 % en el caso con propiedades locales). Es un
criterio más fuerte que el cierre contable global; el detalle está en `modelo.md`
y en la sección de resultados.

## 5. Estructura del repositorio

- `README.md` — este archivo.
- `modelo.md` — modelo físico, esquema y modelo matemático.
- `src/` — `tank_steady.py` (estacionario), `tank_transient.py` (transitorio), `properties.py`.
- `scripts/` — un script por figura/tabla; cada uno escribe sus datos en `results/`.
- `tests/` — pruebas de regresión y de coherencia física (66 tests).
- `figs/`, `results/` — figuras y datos reproducibles.

## 6. Métodos numéricos

El proyecto resuelve el modelo en estado estacionario, que es el alcance central de la entrega, y en régimen transitorio como extensión. La discretización espacial se hace por el método de líneas sobre una malla uniforme de N nodos en la coordenada vertical z, desde la interfaz líquido–vapor (z = 0) hasta el techo (z = l_V): eso convierte la ecuación en derivadas parciales en un sistema de ecuaciones, una por nodo.

### Ecuaciones que se resuelven

La ecuación de gobierno es el balance de energía del vapor (en forma conservativa):

$$\rho(T)\,c_p(T)\left[\frac{\partial T}{\partial t} + \big(v(z)-v_{int}\big)\frac{\partial T}{\partial z}\right] = \frac{\partial}{\partial z}\!\left(k(T)\,\frac{\partial T}{\partial z}\right) + \dot{S}_w$$

acoplada al balance de masa del líquido:

$$\frac{dV_L}{dt} = -\frac{\dot{Q}_{L,in}+\dot{Q}_b+\dot{Q}_{VL}+\dot{Q}_{wi}}{\rho_L\,\Delta H_{LV}}$$

La velocidad del vapor sale de la continuidad, no de una ecuación de momentum: $`v(z)=v_z\,\rho_{V,sat}/\rho(T)`$ y $`v_{int}=v_z\,\rho_{V,sat}/\rho_L`$. Las condiciones de borde son $`T(0,t)=T_{sat}`$ (interfaz) y $`\partial T/\partial z|_{z=l_V}=0`$ (techo). El término fuente de pared $`\dot{S}_w`$ y las expresiones del BOG y el BOR están en [`modelo.md`](modelo.md).

### Discretización espacial

**Conducción.** Diferencias finitas de segundo orden en forma conservativa, como la divergencia del flujo ∂/∂z(k ∂T/∂z). La conductividad se evalúa en las caras entre nodos mediante media armónica; esto preserva la continuidad del flujo de calor en la cara entre dos nodos de conductividad distinta, que es la condición física correcta cuando k varía en el espacio.

**Advección.** El término (v − v_int) ∂T/∂z se discretiza con un esquema upwind de primer orden (diferencias hacia atrás). Como el vapor asciende desde la interfaz, el upwind toma la información aguas arriba y es estable, a costa de algo de difusión numérica.

**Condiciones de borde.** Dirichlet en la interfaz (T(0) = T_sat) y Neumann en el techo (∂T/∂z = 0), esta última con una diferencia de segundo orden de un solo lado: 3·T_N − 4·T_{N−1} + T_{N−2} = 0. La condición inicial es vapor a saturación en toda la columna.

### Cómo se resuelve cada ecuación

**Estado estacionario** (`src/tank_steady.py`). El perfil de vapor se obtiene armando el sistema lineal M·T = b y resolviéndolo con un solver disperso (`scipy.sparse.linalg.spsolve`). Como las propiedades dependen de T, el sistema es no lineal y se resuelve por iteración de punto fijo (tolerancia 1e-9): en cada iteración se evalúan las propiedades con el perfil anterior, se re-arma M y se resuelve, hasta converger.

**Régimen transitorio** (`src/tank_transient.py`). El sistema de EDOs del método de líneas (dT/dt por nodo, acoplado a dV_L/dt) se integra con `scipy.integrate.solve_ivp`.

### Código base sin modificar

El código base es CryoEvap, usado sin modificar y fijado al commit `859e9ba` en `requirements.txt` para que ese "sin modificar" sea verificable:

> Huerta, F., & Vesovic, V. (2025). CryoEvap: An open-source software to simulate the evaporation of cryogenic liquids in vertically orientated storage tanks. *SoftwareX*, 30, 102099. https://doi.org/10.1016/j.softx.2025.102099

CryoEvap implementa el modelo 1-D de evaporación no isobárica de Huerta, Tapia y Vesovic (2025) y evalúa las propiedades termofísicas con CoolProp (Bell et al., 2014). En su versión original, evalúa las propiedades del vapor en cada nodo pero las promedia espacialmente antes de resolver el transporte, e integra el transitorio con el integrador por defecto de `solve_ivp` (RK45, explícito).

### Implementación de la modificación

La modificación se implementa por subclase de la clase `Tank` de CryoEvap, sin tocar el código original. La subclase sobrescribe dos cosas: la evaluación de propiedades (ρ, k, c_p pasan a ser locales, un valor por nodo desde CoolProp, en vez de un promedio) y el ensamblaje de la ecuación de energía (se reescribe en forma conservativa, con la conductividad en las caras por media armónica). La localidad se puede activar o desactivar por propiedad, de modo que con las tres desactivadas se recupera exactamente el caso base, lo que sirve de prueba de regresión.

### Problemas de estabilidad y precisión, y cambios al método

Hubo dos cambios de método respecto del código base, ambos exigidos por las propiedades locales:

1. La forma original, con propiedades constantes en el espacio, deja de conservar la energía cuando k varía nodo a nodo. Por eso se reescribió en forma conservativa y la conductividad se evaluó en las caras por media armónica. Este cambio es el que hace que el residuo del balance converja a cero al refinar la malla en el caso local, mientras que la forma promediada se estanca en un sesgo.

2. Con propiedades locales el sistema de EDOs se vuelve más rígido (*stiff*): la conducción impone escalas de tiempo rápidas que obligarían a un integrador explícito a dar pasos muy pequeños. Con BDF (*backward differentiation formulas*, implícito) el caso se resuelve en segundos; con RK45 tarda decenas de veces más (≈37× en una medición informal de prototipo: ~1 s frente a ~37 s, no un benchmark verificado). Por eso el transitorio usa BDF por defecto.

En cuanto a precisión, dos puntos se manejaron explícitamente: el esquema upwind introduce difusión numérica (compromiso de estabilidad), y CoolProp devuelve valores no definidos (NaN) justo sobre la curva de saturación, por lo que el nodo de la interfaz se desplaza levemente de la saturación antes de evaluar las propiedades. Sobre la convergencia del solver estacionario: el punto fijo converge en pocas iteraciones (5–10) en las mallas con las que se reportan resultados (N ≤ 1281), lo que verifica el test `test_convergencia_iteracion`. En mallas mucho más finas (N ≥ 5121) y para amoníaco, el punto fijo deja de converger y alcanza el límite de iteraciones; es una limitación conocida del método (ver §8), no un rango de uso.


## 7. Análisis e interpretación de resultados

La comparación se hace sobre el tanque de amoníaco tipo Mejillones, contrastando el caso base (propiedades promediadas, B) con el caso nuevo (propiedades locales, C) en tres planos: la conservación de la energía del vapor, el efecto sobre la métrica de rendimiento (el BOR) y la validación de orden de magnitud.

### 7.1 Conservación de la energía del vapor

El residuo del balance de energía del vapor (normalizado por el calor que entra al vapor) se comporta de forma opuesta en B y en C al refinar la malla:

| N (nodos) | Residuo B (%) | Residuo C (%) |
| --- | --- | --- |
| 41 | +0,24 | +1,06 |
| 161 | −0,62 | +0,21 |
| 321 | −0,77 | +0,07 |
| 641 | −0,84 | −0,004 |

*Caso estacionario (`tab01_balance_vapor.csv`). El residuo de B se estanca y no mejora al refinar; el de C decrece hacia cero.*

En régimen transitorio el mismo contraste es más marcado (Figura 1): B se aleja de la conservación y tiende al sesgo del promediado de la densidad (ρ̄_V/ρ_V,sat − 1 = −2,02 %), mientras C converge dentro de la banda < 1 %.

Podemos interpretar que el residuo de B no es error de discretización, porque no desaparece al refinar: es un sesgo de modelo. Al reemplazar la densidad del vapor por un promedio espacial, el flujo advectivo de vapor ascendente deja de ser consistente con el campo local de temperatura, y el balance de energía no cierra. En C, con la densidad evaluada punto a punto, ese sesgo desaparece y el residuo se vuelve puramente numérico (cae con la malla). El sesgo es mayor en transitorio (−2,02 %) que en estacionario (−0,8 %) porque el perfil de vapor recorre un rango de temperaturas más amplio.

### 7.2 Efecto sobre la métrica de rendimiento (BOR, malla N = 641)

La métrica de rendimiento del sistema es el BOR (tasa de evaporación diaria). Aquí está el resultado central: aunque el calor que cruza la interfaz por conducción (Q̇_VL) sí cambia entre B y C, el BOR casi no se mueve:

| Magnitud | Caso base B | Caso nuevo C | Diferencia relativa |
| --- | --- | --- | --- |
| Q̇_VL (calor vapor → líquido) | 1,737 | 1,712 | −1,4 % |
| BOR | referencia | — | ε_BOR = −0,007 % |

El tratamiento local corrige el gradiente de temperatura en la interfaz, y por eso Q̇_VL cambia un 1,4 %. Pero ese cambio no se traslada al BOR: la diferencia relativa en la tasa de evaporación es ε_BOR ≈ −0,007 %, unas 200 veces menor. Q̇_VL es una fracción minúscula del calor total que llega al líquido, que está dominado por el ingreso a través de las paredes del líquido (Q̇_L,in) y del fondo (Q̇_b), idénticos en B y en C. En términos de rendimiento, el promediado de CryoEvap sacrifica la conservación local del vapor pero no compromete la predicción del BOR, que es la cantidad de interés para el diseño.

### 7.3 ε_BOR por propiedad (malla N = 1281)

Para separar qué propiedad domina el efecto, se evalúa localmente una propiedad a la vez (`results/tab02_epsilon_bor.csv`, N = 1281):

| Propiedad local | ε_BOR (%) |
| --- | --- |
| ρ (densidad) | −0,0031 |
| k (conductividad) | −0,0016 |
| c_p (capacidad calorífica) | −0,0010 |
| las tres juntas | −0,0056 |

Las tres contribuciones son del orden de 10⁻³ %. La densidad es la propiedad que domina la discrepancia (−0,0031, por encima de k y c_p): de las propiedades que el modelo evalúa, es la densidad del vapor la que más pesa en el error de promediar. Esto responde directamente la pregunta de investigación del tema. Aun así, el efecto total sobre el BOR sigue siendo despreciable.
Podemos notar que ε_BOR depende de la malla (−0,0056 % a N = 1281 y −0,007 % a N = 641), por lo que se reporta como orden de magnitud y no como un valor cerrado.

### 7.4 Validación de orden de magnitud

Barriendo el coeficiente global U sobre el tanque de amoníaco (`caso_amoniaco.py`):

| U [W/m²K] | BOR [%/día] | Q̇_VL [W] |
| --- | --- | --- |
| 0,10 | 0,0124 | 35,69 |
| 0,15 | 0,0185 | 37,03 |
| 0,20 | 0,0247 | 37,52 |
| 0,23 | 0,0284 | 37,68 |
| 0,25 | 0,0309 | 37,76 |

Con U = 0,20 W/m²K el modelo predice 0,0247 %/día, bajo el boil-off de diseño < 0,04 %/día que reporta la industria (Belapurkar, s.f.). Es una verificación de orden de magnitud, no una validación experimental: los parámetros del tanque son supuestos.


## 8. Conclusiones

Este trabajo cuantificó el efecto de evaluar las propiedades del vapor de forma local, en lugar de promediada, sobre la evaporación de amoníaco en un tanque criogénico. Respecto a los resultados, por un lado, el tratamiento local corrige un defecto de conservación real del caso promediado: mientras el residuo del balance de energía del vapor del caso base no mejora al refinar la malla y tiende a un sesgo de modelo (ρ̄_V/ρ_V,sat − 1 = −2,02 % en régimen transitorio), el residuo del caso local converge hacia cero. Por otro lado, ese mismo tratamiento casi no altera la tasa de evaporación diaria: la diferencia relativa en el BOR es del orden de 10⁻³ %. La explicación es física: el calor que vuelve del vapor a la interfaz por las paredes (Q̇_wi) depende de la temperatura media del vapor, casi idéntica en B y en C, mientras que el que cruza la interfaz por conducción (Q̇_VL) depende del gradiente local y sí cambia (un 1,4 %), pero aporta una fracción minúscula del calor total que llega al líquido, dominado por el ingreso a través de las paredes del líquido y del fondo, idéntico en ambos casos.

De las tres propiedades evaluadas (densidad, conductividad térmica y capacidad calorífica), la densidad es la que domina la pequeña discrepancia (ε_BOR = −0,0031 %, por encima de la conductividad y la capacidad calorífica), lo que responde la pregunta de investigación del tema. La conclusión práctica es que el promediado espacial de CryoEvap sacrifica la conservación local del vapor, pero no compromete la predicción del BOR, que es la cantidad de interés para el diseño. Como verificación de orden de magnitud, el modelo aplicado a un tanque tipo Mejillones predice 0,025 %/día, consistente con el boil-off de diseño < 0,04 %/día que reporta la industria.

Pero hay ciertas limitaciones. El modelo es isobárico: supone presión constante, de modo que la temperatura de saturación y el calor latente se mantienen fijos, y no captura la autopresurización de un tanque cerrado. El término advectivo se discretiza con un esquema upwind de primer orden, que introduce difusión numérica. El solver estacionario por punto fijo converge en las mallas con las que se reportan resultados (N ≤ 1281), pero deja de converger en mallas mucho más finas (N ≥ 5121) para amoníaco. El propio ε_BOR depende de la malla (−0,0056 % a N = 1281 frente a −0,007 % a N = 641), por lo que se reporta como orden de magnitud y no como un valor cerrado. Finalmente, la comparación con el boil-off industrial es una verificación de orden de magnitud y no una validación experimental, ya que los parámetros del tanque tipo Mejillones son supuestos.

A partir de aquí, el modelo se puede extender en varias direcciones. La más inmediata es levantar el supuesto isobárico con un barrido de presión, que permitiría seguir la variación del calor latente ΔH_LV y capturar la autopresurización que aparece cuando el tanque no se ventea. Una segunda línea es incorporar la viscosidad del vapor μ(T), que aquí no interviene, en un criterio de convección natural basado en el número de Rayleigh, para acotar hasta qué punto la hipótesis 1-D sigue siendo válida. Una tercera es un estudio sistemático en otros fluidos: las corridas preliminares en hidrógeno ya muestran que el sesgo de conservación del caso promediado es mucho mayor que en amoníaco (del orden de −4 % frente a −0,8 %), mientras que su efecto sobre el BOR es incluso menor (ε_BOR ≈ −0,0004 %). Es decir, el beneficio del tratamiento local sobre la conservación crece con el salto de temperatura entre el vapor y la saturación, aunque su efecto sobre el BOR siga siendo despreciable; mapear esa tendencia en varios fluidos (H₂, N₂, amoníaco) completaría el cuadro.

## 9. Referencias

- Aziz, M., Wijayanta, A. T., & Nandiyanto, A. B. D. (2020). Ammonia as effective hydrogen storage: A review on production, storage and utilization. *Energies*, 13(12), 3062. https://doi.org/10.3390/en13123062
- Belapurkar, V. C. (s.f.). *Boil-off in refrigerated ammonia tanks*. Chemical Engineering Resources. https://www.cheresources.com/refnh3tanks.pdf
- Bell, I. H., Wronski, J., Quoilin, S., & Lemort, V. (2014). Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp. *Industrial & Engineering Chemistry Research*, 53(6), 2498–2508. https://doi.org/10.1021/ie4033999
- Climates to Travel (s.f.). *Climate — Chile (Antofagasta)*. https://www.climatestotravel.com/climate/chile
- Comisión Europea, Joint Research Centre (s.f.). *Design principles for NH₃ fully refrigerated large quantity storage* [presentación]. https://minerva.jrc.ec.europa.eu
- Huerta, F., Tapia, I., & Vesovic, V. (2025). A 1-D model for the non-isobaric evaporation of cryogenic liquids in storage tanks. *Journal of Energy Storage*.
- Huerta, F., & Vesovic, V. (2025). CryoEvap: An open-source software to simulate the evaporation of cryogenic liquids in vertically orientated storage tanks. *SoftwareX*, 30, 102099. https://doi.org/10.1016/j.softx.2025.102099
- IMARC Group (2025). *Green ammonia price trend, index and forecast*. https://www.imarcgroup.com/green-ammonia-price-trend
- Ministerio de Energía de Chile (2020). *Estrategia Nacional de Hidrógeno Verde*. Gobierno de Chile. https://energia.gob.cl/sites/default/files/documentos/green_h2_strategy_chile.pdf
- Sand, M., Skeie, R. B., Sandstad, M., Krishnan, S., Myhre, G., Bryant, H., Derwent, R., Hauglustaine, D., Paulot, F., Prather, M., & Stevenson, D. (2023). A multi-model assessment of the global warming potential of hydrogen. *Communications Earth & Environment*, 4, 203. https://doi.org/10.1038/s43247-023-00857-8
- Schneider, H., Chamy, R., Valderrama, C., Morales, A., Farías, F., & Vinardell, S. (2026). Green hydrogen development in Chile: A review of deployment, techno-economics, and global market integration. *Clean Technologies*, 8(3), 72. https://doi.org/10.3390/cleantechnol8030072
- Storti, L., Buccoliero, D., & Paesani, C. (2013). A risk based approach on selection of refrigerated ammonia storage. *Chemical Engineering Transactions*, 31, 571–576. https://www.aidic.it/cet/13/31/096.pdf


## 10. Declaración de uso de IA

**Nombre:** Victoria Herceg · **Proyecto:** P18 · **Fecha:** 9 de diciembre de 2026

Marcar lo que corresponda:
- [ ] No usé IA.
- [x] Usé IA para escribir, depurar o modificar el código.
- [x] Usé IA para documentar el código.
- [x] Usé IA para elaborar o mejorar figuras o el esquema físico.
- [x] Usé IA para mejorar la estructura o la redacción del texto.
- [ ] Otro uso.

### a) Inventario de usos

| Herramienta y modelo | Para qué la usé | Archivos / secciones | Cómo lo verifiqué o corregí |
|---|---|---|---|
| Claude Opus 4.8 | Apoyo para implementar y depurar la extensión de propiedades locales (forma conservativa, k armónica en caras, integrador BDF) | src/tank_transient.py, src/tank_steady.py, tests/ | Corrí los 66 tests y verifiqué la conservación (< 1 %) en mi entorno |
| Claude Opus 4.8 | Scripts que generan las figuras y tablas (barridos, balance del vapor, ε_BOR) | scripts/ (fig00, fig05, tab01, tab02, caso_amoniaco) | Ejecuté cada script y contrasté los CSV de salida. |
| Claude Opus 4.8 | Suite de pruebas: regresión (C sin flags = B, B vs CryoEvap, convergencia de malla), coherencia física y transitorio | tests/test_regresion.py, tests/test_fisica.py, tests/test_transitorio.py | Los 66 tests pasan; revisé que ningún test se debilitara para pasar |
| Claude Opus 4.8 | Evaluación de propiedades del vapor con CoolProp por nodo (manejo de NaN/inf en saturación, banda de saturación) | src/properties.py | Tests de propiedades; comparé contra valores de CoolProp |

### b) Cómo aproveché lo entregado por la IA

Usé la IA para acelerar la comprensión del código base, organizar referencias y revisar la redacción, pidiéndole sugerencias. Tomé las sugerencias para corregir mi texto, ajustando el nivel técnico y el encuadre. Además, me ayudó a generar estructuras para organizar el README.md. Todos los datos, figuras y tablas provienen de mis propias corridas: la IA no generó los resultados, sino que me ayudó a redactarlos y a verificarlos de forma cruzada contra mis archivos de salida. Cuando una afirmación no coincidía con mis datos, la corregí o la eliminé.

### c) Reflexión sobre la calidad

La IA fue útil y precisa en la estructura de lo pedido, la redacción y la organización, y me ahorró tiempo en la revisión de texto y en la búsqueda de referencias. Sin embargo, tuvo algunos errores en relaciones o números que no coincidían con mis corridas, así que tuve que contrastar mis resultados para afirmar con precisión y seguridad. Por ejemplo, escribió que RK45 era "80× más lento" que BDF, pero mis propios tiempos (≈1 s frente a ≈37 s) dan ≈37×, y lo corregí. En balance, fue una buena herramienta de apoyo para redactar y ordenar, pero la precisión de los datos dependió de mi verificación: ningún número entró al informe sin que yo lo comprobara contra mis archivos. En cuanto a especificidad, las respuestas eran concretas cuando les daba mi contexto (mis CSV y mis borradores) y pedían verificación contra archivos puntuales. Sin ese contexto tendían a lo genérico, así que la utilidad dependía de qué tan específica fuera mi pregunta.

### d) Prompts
### 1 — Estructura del README
- **Herramienta y modelo: Claude Opus 4.8**
- **Para qué:** organizar las secciones y generar una base .md del README.
- **Sección o archivo afectado:** README
- **Prompt(s) que escribí:** 
  "Ayúdame a organizar las secciones que piden en la pauta del README".

- **Qué usé de la respuesta y qué corregí o descarté:** Pude ocupar un borrador para luego editar el README con la información correspondiente.

### 2 — Redacción README
- **Herramienta y modelo: Claude Opus 4.8**
- **Para qué:** revisar claridad y exactitud de mis borradores de cada sección.
- **Sección o archivo afectado:** README.md, secciones 1,2,6,7,8.
- **Prompt(s) que escribí:** 
  "Ayúdame a revisar la redacción y ver si hay partes que no se entienden"; "entrégame sugerencias de partes que no se entiendan".

- **Qué usé de la respuesta y qué corregí o descarté:** acepté sugerencias de redacción; rechacé o corregí afirmaciones que no coincidían con mis datos.

### 3 — Figura de conservación (fig00)
- **Herramienta y modelo: Claude Opus 4.8**
- **Para qué:** revisar el pie y el título de la figura y que coincidiera con los datos.
- **Sección o archivo afectado:** figs/fig00, pie de la Figura 1.
- **Prompt(s) que escribí:**
    "Esta es la imagen de fig00, ¿coincide con el pie? y la información".

- **Qué usé de la respuesta y qué corregí o descarté:** precisé un par de cosas del pie de la figura.

### 4 — Esquema físico
- **Herramienta y modelo: Claude Opus 4.8**
- **Para qué:** revisar el esquema de flujos de masa/energía que hice con draw.io.
- **Sección o archivo afectado:** figs/esquema_fisico.
- **Prompt(s) que escribí:** 
    " Según el modelo que hemos estudiado, qué podría faltar o estar incorrecto de este esquema físico?" 

- **Qué usé de la respuesta y qué corregí o descarté:** incorporé observaciones sobre flujos y condiciones de borde.

### 5 — Ecuaciones del modelo
- **Herramienta y modelo: Claude Opus 4.8**
- **Para qué:** verificar que no hayan errores en las ecuaciones y el modelo descrito.
- **Sección o archivo afectado:** modelo.md
- **Prompt(s) que escribí:** 
    "Revisa las ecuaciones y los tecnicismos usados, ¿hay algo que te llame la atención? Entregame sugerencias y comentarios." 

- **Qué usé de la respuesta y qué corregí o descarté:** incorporé una ecuación importante que estaba faltando.

### 6 — Revisión de LaTeX en GitHub
- **Herramienta y modelo:** Claude Opus 4.8
- **Para qué:** corregir que las fórmulas en línea no se renderizaran en GitHub (salían en crudo y en cursiva).
- **Sección o archivo afectado:** README.md y modelo.md
- **Prompt(s) que escribí:**
  "¿Por qué las ecuaciones se ve así?" (con una captura del math sin renderizar).
- **Qué usé de la respuesta y qué corregí o descarté:** se identificó que GitHub no renderiza de forma fiable el math en línea `$...$` con subíndices; se pasó todo el math en línea a la forma con backticks `` $`...`$ ``. Verifiqué en github.com (pestaña Preview) que las fórmulas quedaran bien antes de dar por buena la corrección.

Declaro que el texto de esta entrega es de mi autoría, que la información anterior es completa y veraz, y que puedo explicar todo el código entregado.

Firma: Victoria Herceg · 9 de diciembre de 2026