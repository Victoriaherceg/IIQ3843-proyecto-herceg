# Reporte (PRELIMINAR)

> **PRELIMINAR · VERIFICADO por `revisor-numerico` (11-nov) para este tanque.** Reservas: los números
> usan `vint_zero=False` (con él, el balance del vapor de H2-C da −1,8 %); BOR absoluto y la rama Robin
> no tienen test propio. Tanque = el de
> `~/CryoEvap/tests/LH2_example.py` (d_i = 8 m, d_o = 8,4 m, V = 2033 m³, U = 3,73e-3 W/m²/K,
> T_air = 293,15 K, Q_b = 100 W, η_w = 0,8, techo Neumann, P = 101 325 Pa, LF = 0,9).
> Para **amoníaco es SUPUESTO** (no es un tanque real de amoníaco); sus BOR absolutos no son
> representativos. Todo es estacionario, casos B y C.
>
> Redacción: `graficador` (contenido y datos); el orquestador guardó el archivo porque la herramienta
> no permite a los subagentes escribir archivos de reporte, y verificó la tabla 3b contra
> `results/tab01_balance_vapor.csv`.

## 1. Resumen de cambios
Creados por `graficador`:
- `scripts/fig01_perfiles.py` → `figs/fig01_perfiles.{pdf,png}`, `results/fig01_perfiles_{hydrogen,ammonia}.csv`.
- `scripts/fig05_convergencia_malla.py` → `figs/fig05_convergencia_malla.{pdf,png}`, `results/fig05_convergencia_{hydrogen,ammonia}.csv`.
- `scripts/tab01_balance_vapor.py` → `results/tab01_balance_vapor.csv` (balance del vapor, B/C, `vint_zero` F/T, N = 41–641).
- `scripts/tab02_epsilon_bor.py` → `results/tab02_epsilon_bor.csv` (ε_BOR por propiedad con N = 1281, efecto de `vint_zero`, Q_VL vs N, límite del `while`).
- Sección "Reproducir figuras" de `README.md`.

Cambios en `src/` y `tests/` (orquestador, tras la revisión del `revisor-numerico`): `solve_steady`
devuelve también `v`; se limpió `k_int`; `properties.py` evalúa nodos pegados a T_sat (banda relativa
2e-6) en T_sat + 1e-3 K; `tests/test_regresion.py` suma 4 tests (sección 3). fig01 y fig05 se
regeneraron con el `src/` actual: sus CSV coinciden con los anteriores (dif. relativa < 1e-9).
Sin hacer: fig02, fig03, fig04, fig06 (esperan al tanque real).

## 2. Convergencia de malla y del `while`
Malla base: dz = 0,1 m (N = 41, l_V = 4,04 m). Tolerancia: max|ΔT| < 1e-9 K. Iteraciones del punto
fijo: 5–10. Orden observado de BOR = log2 de la razón de diferencias sucesivas (mallas 161, 321, 641);
el orden del residuo sale de la pendiente de fig05 (~1). Datos: `results/fig05_convergencia_*.csv`.

| Fluido | Caso | iter (N=41 / 641) | \|residuo_modelo\| N=41 [%] | N=641 [%] | orden residuo | orden BOR |
|---|---|---|---|---|---|---|
| H2 | B | 7 / 7 | 1,599 | 0,0845 | ~1,0 | 1,20 |
| H2 | C | 6 / 6 | 1,599 | 0,0845 | ~1,0 | 1,08 |
| NH3 (supuesto) | B | 6 / 10 | 1,097 | 0,0677 | ~1,0 | 0,99 |
| NH3 (supuesto) | C | 5 / 5 | 1,112 | 0,0686 | ~1,0 | 0,99 |

**Efecto numérico (no del modelo):** `residuo_modelo` decae ~O(Δz) por el upwind de primer orden.

**Límite del `while`:** con tol = 1e-9 K el punto fijo NO converge en mallas muy finas de NH3
(`converged=False` tras 200 iteraciones en N = 5121 y 10241, B y C; converge hasta N = 1281 en
10–11 iteraciones). En H2 converge siempre (B N = 10241: 26 iteraciones). Causa probable (no
verificada): ruido de CoolProp/solver sobre 1e-9 K. Los resultados de este reporte usan N ≤ 1281.

## 3. Tests
`~/CryoEvap/.venv/bin/python -m pytest tests/ -v`: **50 passed** en ~1 s.
- `test_fisica.py` (26, `tester-fisico`): convergencia de la iteración, cotas de temperatura,
  monotonía, sin calor en el vapor (U_V = 0 / η_w = 1), balance global, un solo flag; B y C, ambos fluidos.
- `test_regresion.py` (24, orquestador): C sin flags = B; B = forma α de CryoEvap; B = estacionario
  del `Tank.sys_temperature` real de CryoEvap; convergencia de malla; `test_C_igual_referencia_independiente`
  (C y cada variante de una propiedad vs numpy denso, ≤ 1e-10 K), `test_C_continuidad_flujo_masico`
  (ρv = ρ_sat v_z), `test_C_Q_VL_independiente`, `test_balance_energia_vapor_C`.
- Mutaciones (ejecutadas por el orquestador): k en caras aritmética, quitar continuidad, v_int = 0 en C
  y Q_VL de 1er orden ahora son detectadas (fallan 4, 10, 6 y 2 tests); antes pasaban.

### 3b. Conservación: dos criterios distintos
**(a) `residuo_global` = CIERRE CONTABLE del tanque, NO validación del vapor.** Es casi tautológico:
BOG = ΣQ/ΔH por construcción; un error del 100 % en Q_VL lo movería ~0,01 %. Aquí
|residuo_global| ≤ 0,075 % (H2) y ≤ 0,015 % (NH3): cumple formalmente el < 1 %, pero no demuestra
que el vapor esté bien resuelto.

**(b) Criterio fuerte: balance de energía del vapor**, normalizado por el calor que entra al vapor:

$$r_V = 100\,\frac{Q_{in} - Q_{VL} - \dot m\,(h_{techo} - h_{sat})}{Q_{in}}, \qquad \dot m = \rho_{sat}\,v_z\,A_T$$

(`balance["residuo_fisico"]`, `results/tab01_balance_vapor.csv`), en %:

| Fluido | Caso | `vint_zero` | N=41 | 161 | 321 | 641 | Tendencia |
|---|---|---|---|---|---|---|---|
| H2 | C | True | 1,58 | 0,37 | 0,17 | 0,08 | → 0, O(Δz) |
| H2 | B | True | −0,62 | −1,86 | −2,06 | −2,15 | NO → 0 (≈ ρ̄/ρ_sat − 1 ≈ −2,2 %) |
| H2 | C | False | −0,26 | −1,49 | −1,68 | −1,78 | ≈ −1,8 % (sesgo v_int) |
| H2 | B | False | −2,53 | −3,80 | −4,00 | −4,10 | ≈ −4,1 % (ρ̄ + v_int) |
| NH3 | C | True | 1,10 | 0,27 | 0,14 | 0,07 | → 0, O(Δz) |
| NH3 | B | True | 0,33 | −0,51 | −0,65 | −0,72 | NO → 0 (≈ −0,8 %) |
| NH3 | C | False | 1,03 | 0,20 | 0,06 | −0,004 | sesgo v_int −0,13 % + O(Δz) |
| NH3 | B | False | 0,26 | −0,58 | −0,72 | −0,79 | ≈ −0,8 a −0,9 % |

Interpretación:
- **C cumple < 1 % con `vint_zero=True` (N ≥ 161) y converge a 0 como O(Δz)** (se divide ~2 al duplicar N).
- **B NO converge a 0. Hallazgo sobre CryoEvap (caso B):** el promediado espacial viola el balance de
  energía del vapor en ~2 % para H2 (−2,15 % a N = 641, tendiendo a ρ̄/ρ_sat − 1 ≈ −2,2 %: el promedio
  de ρ en z no conserva el flujo másico). En NH3 tiende a ≈ −0,8 %, que no es solo ρ̄/ρ_sat − 1
  (−1,27 %); **hipótesis no verificada:** también interviene el promedio de c_p frente a ∫c_p dT.
- **Sesgo de v_int de CryoEvap** (`vint_zero=False`) ≈ −ρ_V,sat/ρ_L (≈ −1,8 % H2, ≈ −0,13 % NH3),
  consistente con la diferencia entre filas False y True (H2-C N = 641: −1,78 vs 0,08). Con el v_int de
  CryoEvap, H2-C supera el 1 %; el criterio solo se cumple anulándolo (decisión abierta con Min Yu).
- `residuo_modelo` (cierre discreto): H2 1,60 / 0,37 / 0,18 / 0,085 %, idéntico en B y C → O(Δz),
  efecto numérico.

## 4. ε_BOR por caso, propiedad y parámetro (PRELIMINAR, N = 1281, LF = 0,9, P = 101,3 kPa)
Datos: `results/tab02_epsilon_bor.csv`. `vint_zero=False` (CryoEvap) salvo indicación.

| Fluido | BOR_B [%/día] | BOR_C [%/día] | ε_BOR [%] | ε_BOR `vint_zero=True` [%] |
|---|---|---|---|---|
| H2 | 0,172943 | 0,172942 | −3,81e-4 | −3,71e-4 |
| NH3 (supuesto) | 1,56264e-3 | 1,56255e-3 | −5,61e-3 | −5,60e-3 |

| Fluido | ρ_V | k_V | cp_V | todas |
|---|---|---|---|---|
| H2 | −8,7e-5 % | −1,98e-4 % | −1,11e-4 % | −3,81e-4 % |
| NH3 (supuesto) | −3,05e-3 % | −1,56e-3 % | −9,9e-4 % | −5,61e-3 % |

Orden observado: **H2 k > cp > ρ; NH3 ρ > k > cp**, con |ε| ≪ 1 %. Válido solo para este tanque
(LH2; NH3 supuesto); LF y P pendientes (fig03/fig04). Sin fallos de CoolProp.

**Efecto de `vint_zero` en BOR:** despreciable (H2 de −3,81e-4 % a −3,71e-4 %), pero sí cambia Q_VL
(H2-B 0,1612 → 0,1581 W, −1,9 %) y el residuo del vapor.

**Q_VL de B y C no es comparable 1:1 como efecto físico:** B usa k promedio (Simpson) en la interfaz y
C k local (definición distinta de k_int). La diferencia (H2 0,1612 vs 0,1538 W; NH3 1,815 vs 1,794 W)
no debe leerse como resultado físico. Además Q_VL de NH3 varía ~0,8 % entre N = 41 y N = 1281
(B 1,8014 → 1,8154 W; C 1,7806 → 1,7942 W), del orden de la diferencia B−C (~1,2 %); en H2 < 0,01 %.

Lectura preliminar: |ε_BOR| ≪ 1 % porque Q_VL es una fracción minúscula del calor total (dominan Q_b y
el calor de pared al líquido). La diferencia B−C de BOR supera la variación por malla, pero ε_BOR queda
muy por debajo de los sesgos de método (~2 % en el balance del vapor de B); no debe sobreinterpretarse.

## 5. Figuras
- **fig01_perfiles:** T_V(z) de B y C casi coinciden (~0,02 K, máx. en el techo); C queda levemente
  más frío cerca del techo. Las propiedades locales varían ~±2 % (H2) y ~±1 % (NH3) respecto de su
  promedio de Simpson. En H2 aparece un pequeño codo cerca del techo; **hipótesis no verificada**
  (efecto de borde Neumann de 2º orden o variación real de propiedades); no se comprobó cambiando la
  condición de borde ni la malla.
- **fig05_convergencia_malla:** residuo del modelo con pendiente 1 en log-log (upwind de 1er orden)
  para B y C y ambos fluidos. Panel central: BOR vs N con ejes separados por fluido (B y C difieren en
  la 7ª cifra). Panel derecho: error de BOR respecto de N = 641, orden ~1. Esta figura muestra
  `residuo_modelo`, que converge en B y C; NO muestra que B conserve la energía del vapor (tabla 3b).

## 6. Limitaciones y próximos pasos
- Tanque de amoníaco SUPUESTO (= LH2): su BOR (~0,0016 %/día) es irreal; solo sirve para comparar métodos.
- Efectos del método numérico (no del modelo): upwind de 1er orden; sesgo de v_int de CryoEvap
  (≈ −ρ_V,sat/ρ_L); promedio de ρ en B (viola el balance del vapor ~2 % en H2). Con `vint_zero=True`
  el efecto sobre BOR es despreciable.
- `residuo_global` es un cierre contable, no una validación; el criterio fuerte es `residuo_fisico`.
- El `while` con tol = 1e-9 K no converge en mallas muy finas de NH3 (N ≥ 5121).
- Q_VL de B y C usa k_int distinto; Q_VL de NH3 aún cambia ~0,8 % con la malla.
- Solo estacionario, casos B y C; ΔH_LV constante por isobaricidad; μ_V solo entra por Rayleigh.
- Hipótesis sin verificar: origen del −0,8 % de B en NH3 (promedio de c_p) y del codo de fig01.
- Pendiente: parámetros reales del tanque; fig02/03/04/06; cuantificar la significancia de ε_BOR
  frente al error de discretización y a los sesgos de B.
