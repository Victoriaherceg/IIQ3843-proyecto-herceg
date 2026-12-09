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

**Bibliográficas**

- Ministerio de Energía (2020). *Estrategia Nacional de Hidrógeno Verde. Chile, fuente energética para un planeta cero emisiones*. Gobierno de Chile. https://energia.gob.cl/sites/default/files/estrategia_h2_-_espanol.pdf
- Aziz, M., Wijayanta, A. T., & Nandiyanto, A. B. D. (2020). Ammonia as effective hydrogen storage: a review on production, storage and utilization. *Energies*, 13(12), 3062. https://doi.org/10.3390/en13123062
- Sand, M., Skeie, R. B., Sandstad, M., Krishnan, S., Myhre, G., Bryant, H., Derwent, R., Hauglustaine, D., Paulot, F., Prather, M., & Stevenson, D. (2023). A multi-model assessment of the Global Warming Potential of hydrogen. *Communications Earth & Environment*, 4, 203. https://doi.org/10.1038/s43247-023-00857-8
- Schneider, H., Chamy, R., Valderrama, C., Morales, A., Farías, F., & Vinardell, S. (2026). Green hydrogen development in Chile: a review of deployment, techno-economics, and global market integration. *Clean Technologies*, 8(3), 72. https://doi.org/10.3390/cleantechnol8030072
- Huerta, F., & Vesovic, V. (2025). CryoEvap: a Python package for modelling the evaporation of cryogenic liquids. *SoftwareX*.
- Storti, L., Buccoliero, D., & Paesani, C. (2013). A risk based approach on selection of refrigerated ammonia storage. *Chemical Engineering Transactions*, 31, 571–576. https://www.aidic.it/cet/13/31/096.pdf

**Industrial / prensa**

- Belapurkar. (s.f.). *Boil-off in refrigerated ammonia tanks*. Chemical Engineering Resources. https://www.cheresources.com/refnh3tanks.shtml
- IMARC Group. (2025). *Green ammonia prices, trend, chart, demand, market analysis — 2025 edition*. https://www.imarcgroup.com/green-ammonia-price-trend



<!-- ================================================================= -->
<!-- CRITERIO 2 (10%): brecha, modificación y resultado principal.      -->
<!-- La figura más importante va cerca del inicio y se entiende sola.   -->
<!-- ================================================================= -->
## 2. La brecha, la modificación y el resultado principal

![Conservación de energía del vapor al refinar la malla: el caso base (propiedades
promediadas) se aleja del cierre y el caso con propiedades locales
converge.](figs/fig00_conservacion_transitorio.png)

*Figura 1. [Pie de figura POR ESCRIBIR: qué muestra, que la banda gris es el
criterio < 1 %, que B satura en el sesgo del promediado de ρ y C converge.
Tanque de amoníaco tipo Mejillones, régimen transitorio, residuo del tramo
cuasi-estacionario.]*

**La brecha.** [POR ESCRIBIR: CryoEvap evalúa ρ, k y cp del vapor por nodo y luego
los promedia en z; nadie había cuantificado el error de ese promediado sobre el BOR.]

**La modificación.** [POR ESCRIBIR: subclase que evalúa las propiedades localmente
en z, activables por separado; con las tres apagadas se recupera el caso base.]

**El resultado principal.** [POR ESCRIBIR: el caso base no conserva la energía del
vapor y su residuo no baja al refinar la malla (satura en ρ̄/ρ_sat − 1 ≈ −2 %);
el caso con propiedades locales sí converge. El efecto sobre el BOR es, sin embargo,
despreciable porque Q_VL es una fracción minúscula del calor total.]

El modelo físico y matemático completo está en [`modelo.md`](modelo.md).

<!-- ================================================================= -->
<!-- CRITERIO 8 (10%): reproducibilidad. Esta parte la completa Claude. -->
<!-- ================================================================= -->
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

<!-- ================================================================= -->
<!-- CRITERIO 6 (10%): métodos numéricos. Claude redacta esta sección.  -->
<!-- ================================================================= -->
## 6. Métodos numéricos

[Claude redacta: upwind de 1er orden, conductividad armónica en caras, punto fijo
en el estacionario, integración BDF en el transitorio y por qué no RK45, cita de
CryoEvap sin modificar, cómo se implementó la modificación.]

<!-- ================================================================= -->
<!-- CRITERIO 9 (10%): análisis base vs nuevo. Claude arma tablas; tú interpretas. -->
<!-- ================================================================= -->
## 7. Resultados: caso base vs caso nuevo

[Tablas (Claude) + interpretación física (tú): conservación B vs C, ε_BOR y su
límite, por qué el efecto sobre el BOR es despreciable. Marcar lo que NO es
publicable: ε_BOR transitorio no converge con la malla; Q_VL de B vs C no es
comparable como efecto físico.]

<!-- ================================================================= -->
<!-- CRITERIO 10 (10%): conclusiones, limitaciones y trabajo futuro.    -->
<!-- ================================================================= -->
## 8. Conclusiones

[POR ESCRIBIR: respaldadas por los resultados, con limitaciones (modelo isobárico,
upwind de 1er orden, sesgo de v_int, Q_b supuesto) y trabajo futuro (barrido de
presión para ΔH_LV, Rayleigh con μ(T)).]

<!-- ================================================================= -->
<!-- DECLARACIÓN DE IA (obligatoria). Equivale a la "última página".    -->
<!-- ================================================================= -->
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
