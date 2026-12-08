# Evaporación de amoníaco en un tanque criogénico: propiedades del vapor locales vs promediadas

> Proyecto individual · IIQ3843 Procesamiento de hidrógeno para energías sostenibles · PUC
> Autora: Victoria Herceg

<!-- ================================================================= -->
<!-- CRITERIO 1 (10%): tecnología e impacto en la transición energética -->
<!-- Necesita AL MENOS 3 referencias bibliográficas + 1 industrial o de prensa -->
<!-- ================================================================= -->
## 1. La tecnología y su impacto en la transición energética

[POR ESCRIBIR — guion sugerido:]
- [Qué es el amoníaco verde y por qué es un vector de hidrógeno: se licúa a −33 °C
  frente a los −253 °C del H2 líquido, mayor densidad energética volumétrica,
  infraestructura portuaria existente.]
- [El rol de Chile: potencial de exportación (Magallanes, Antofagasta/Mejillones).
  AQUÍ va la referencia industrial o de prensa.]
- [El boil-off como el problema: el calor que entra evapora el líquido; hay que
  ventearlo o re-licuarlo. Predecir el BOR es necesario para dimensionar eso.]

Referencias: [≥3 bibliográficas + ≥1 industrial/prensa]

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
