# Evaporación de amoníaco en un tanque criogénico: propiedades del vapor locales vs promediadas

> Proyecto individual · IIQ3843 Procesamiento de hidrógeno para energías sostenibles 
> Autora: Victoria Herceg

## 1. La tecnología y su impacto en la transición energética
El año 2020 Chile se propuso, mediante su Estrategia Nacional de Hidrógeno Verde, producir el hidrógeno verde más barato del mundo hacia 2030 y ubicarse entre los mayores exportadores globales hacia 2040 (Ministerio de Energía, 2020). La meta fijaba un costo nivelado del hidrógeno (el precio promedio por kilo a lo largo de la vida del proyecto) de USD 1,3 a 1,4/kg para 2030; hoy, sin embargo, ese costo se estima en torno a USD 3,1/kg por limitaciones de infraestructura y de las cadenas de suministro (Schneider et al., 2026). Con márgenes tan ajustados, cada pérdida de producto pesa en la economía del negocio.

Transportar ese hidrógeno por barco obliga a licuarlo, y licuarlo exige enfriarlo hasta −253 °C, lo que complica y encarece su manejo. Por eso, en lugar de exportarlo como hidrógeno líquido, gran parte se convierte en amoníaco (NH₃): lleva un 17,8 % de hidrógeno en masa, se licúa a solo −33 °C y aprovecha la infraestructura portuaria existente, lo que lo vuelve el vector preferido para exportar energía a larga distancia (Aziz et al., 2020). Así, el amoníaco verde se ha vuelto el eje de la estrategia exportadora chilena, con Antofagasta/Mejillones y Magallanes como polos de producción.

El amoníaco verde se almacena en tanques criogénicos y, por bien aislado que esté el tanque, siempre se filtra algo de calor desde el ambiente: una fracción del líquido se evapora cada día y genera el boil-off gas (BOG). Esa tasa de evaporación (boil-off rate, BOR) es del orden de 0,04 % del inventario por día en tanques refrigerados de amoníaco (Belapurkar, s.f.). Para dimensionar la pérdida, tomemos un tanque de 25.000 m³: con una densidad del líquido $\rho_L$ ≈ 682 kg/m³ almacena unas 17.000 toneladas de amoníaco, un tamaño realista dentro del rango típico de los tanques totalmente refrigerados, cuya capacidad va de 10.000 a 30.000 t y llega hasta 50.000 t en los mayores (Storti et al., 2013). A 0,04 % diario se evaporan unas 6,8 t cada día; acumuladas a lo largo del año (×365) suman ~2.500 t, cerca del 15 % del inventario. A ~USD 800/t de amoníaco verde (IMARC Group, 2025), equivalen a unos USD 2 millones al año por tanque.

Pero la pérdida no es solo un problema económico, sino también de seguridad y ambiental. En lo económico, cada tonelada venteada es ingreso perdido en un negocio de márgenes ajustados. En lo relativo a la seguridad, el BOG presuriza el tanque y obliga a ventearlo para evitar una sobrepresión, y lo que se libera es un gas tóxico y corrosivo. En lo ambiental, ventear el producto contradice el propósito mismo de producir energía limpia; el fenómeno ocurre en los dos criogénicos, pero en el hidrógeno el costo climático es aún más directo: su potencial de calentamiento global indirecto se estima en 11,6 ± 2,8 veces el del CO₂ a 100 años (Sand et al., 2023).

Para anticipar cuánto se pierde, los ingenieros recurren a modelos de simulación como CryoEvap, un software 1-D de código abierto para la evaporación de líquidos criogénicos (Huerta & Vesovic, 2025), la herramienta base de este proyecto. Predecir bien el BOR es lo que permite dimensionar la aislación, el venteo y la re-licuefacción y cumplir los contratos de suministro; ahí es donde un modelo de evaporación más preciso aporta directamente a la transición energética chilena.

### Referencias

- Ministerio de Energía (2020). *Estrategia Nacional de Hidrógeno Verde. Chile, fuente energética para un planeta cero emisiones*. Gobierno de Chile. https://energia.gob.cl/sites/default/files/estrategia_h2_-_espanol.pdf
- Aziz, M., Wijayanta, A. T., & Nandiyanto, A. B. D. (2020). Ammonia as effective hydrogen storage: a review on production, storage and utilization. *Energies*, 13(12), 3062. https://doi.org/10.3390/en13123062
- Sand, M., Skeie, R. B., Sandstad, M., Krishnan, S., Myhre, G., Bryant, H., Derwent, R., Hauglustaine, D., Paulot, F., Prather, M., & Stevenson, D. (2023). A multi-model assessment of the Global Warming Potential of hydrogen. *Communications Earth & Environment*, 4, 203. https://doi.org/10.1038/s43247-023-00857-8
- Schneider, H., Chamy, R., Valderrama, C., Morales, A., Farías, F., & Vinardell, S. (2026). Green hydrogen development in Chile: a review of deployment, techno-economics, and global market integration. *Clean Technologies*, 8(3), 72. https://doi.org/10.3390/cleantechnol8030072
- Huerta, F., & Vesovic, V. (2025). CryoEvap: a Python package for modelling the evaporation of cryogenic liquids. *SoftwareX*.
- Storti, L., Buccoliero, D., & Paesani, C. (2013). A risk based approach on selection of refrigerated ammonia storage. *Chemical Engineering Transactions*, 31, 571–576. https://www.aidic.it/cet/13/31/096.pdf
- Belapurkar. (s.f.). *Boil-off in refrigerated ammonia tanks*. Chemical Engineering Resources. https://www.cheresources.com/refnh3tanks.shtml
- IMARC Group. (2025). *Green ammonia prices, trend, chart, demand, market analysis — 2025 edition*. https://www.imarcgroup.com/green-ammonia-price-trend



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

[Claude redacta: upwind de 1er orden, conductividad armónica en caras, punto fijo
en el estacionario, integración BDF en el transitorio y por qué no RK45, cita de
CryoEvap sin modificar, cómo se implementó la modificación.]


## 7. Resultados: caso base vs caso nuevo

[Tablas (Claude) + interpretación física (tú): conservación B vs C, ε_BOR y su
límite, por qué el efecto sobre el BOR es despreciable. Marcar lo que NO es
publicable: ε_BOR transitorio no converge con la malla; Q_VL de B vs C no es
comparable como efecto físico.]

## 8. Conclusiones

[POR ESCRIBIR: respaldadas por los resultados, con limitaciones (modelo isobárico,
upwind de 1er orden, sesgo de v_int, Q_b supuesto) y trabajo futuro (barrido de
presión para ΔH_LV, Rayleigh con μ(T)).]


## 9. Declaración de uso de IA

Marcar lo que corresponda:
- [ ] No usé IA.
- [x] Usé IA para escribir, depurar o modificar el código.
- [x] Usé IA para documentar el código.
- [x] Usé IA para elaborar o mejorar figuras o el esquema físico.
- [x] Usé IA para mejorar la estructura o la redacción del texto.
- [ ] Otro uso.

| Herramienta | Para qué se usó | Archivos/secciones | Cómo verifiqué |
|---|---|---|---|
| [COMPLETAR, p. ej. Claude Opus (Anthropic)] | Solver transitorio y tests | `src/tank_transient.py`, `tests/test_transitorio.py` | 66 tests; regresión contra CryoEvap; revisión numérica independiente |
| | Documentación del código e instrucciones de ejecución | docstrings, secciones 3–4 | ejecuté cada comando |
| | Estructura (secciones) de este README | `README.md` | redacción propia sobre el esqueleto |
| | [completar las filas restantes] | | |

a) Prompts de todo uso NO-código (texto, figuras, esquema): ver carpeta [`ia/`](ia/).

b) [POR ESCRIBIR: cómo usaste lo entregado por la IA para mejorar la entrega.]

c) [REFLEXIÓN DE UN PÁRRAFO, ESCRITA A MANO: calidad/precisión de lo que entregó la
IA, con al menos un ejemplo de error detectado y cómo lo corregiste.]

Declaro que el texto de esta entrega es de mi autoría, que la información anterior
es completa y veraz, y que puedo explicar todo el código entregado.

Firma: ____________________
