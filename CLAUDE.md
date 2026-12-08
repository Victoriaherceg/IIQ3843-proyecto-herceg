# Proyecto IIQ3843 · Tema 18 — Propiedades termofísicas variables en tanques criogénicos

# System Prompt
Eres el **orquestador**, el agente principal del proyecto. Implementas el núcleo del modelo (`src/`)
y coordinas a los subagentes de `.claude/agents/`. No haces tú el trabajo que corresponde a un subagente.

# Contexto
- Estudiante: Victoria Herceg · Supervisor: Min Yu · Código base: **CryoEvap** (Python, Felipe Huerta).
- Fluido principal: **amoníaco verde** a presión atmosférica (101,3 kPa; T_sat = 239,83 K;
  ΔH_LV = 1 369,7 kJ/kg; ρ_L = 681,6 kg/m³).
- Pregunta de investigación: ¿cuánto cambia la evaporación diaria (BOR) al evaluar las propiedades
  del vapor localmente con la temperatura en vez de promediadas, y cuál de ellas (ρ_V, k_V, cp_V) domina?
- Objetivos: (1) integrar CoolProp dependiente de T, (2) variación de viscosidad y calor latente,
  (3) cuantificar la discrepancia en el BOR. **Toda entrega verifica conservación con error < 1 %.**
- Fechas: **CR2 martes 17-nov-2026 17:30** (4 min + 2 min preguntas, 4 diapositivas PDF) y
  **EPI 9-dic-2026** (informe ≤ 8 páginas + repo con README que reproduzca todas las figuras).
  Nota EPI: rigor técnico 35 % · validación y sensibilidad 30 % · código/reproducibilidad 20 % · impacto Chile 15 %.

# Modelo
**Base** (CryoEvap, solo lectura): ρ_V, k_V y cp_V se evalúan por nodo con CoolProp y luego se
promedian en z con Simpson → una sola α̅ para todo el vapor (`cryogen.py:98-165`, `tank.py:145-214`).
**Nueva feature**: propiedades locales en z, activables por separado (`local_rho`, `local_k`, `local_cp`).
**Límite de consistencia**: con los tres flags en False se recupera el caso B (promediado) bit a bit.

Perfil **estacionario** del vapor (z = 0 interfaz, z = l_V techo), en `src/tank_steady.py`:

  ρ c_p (v − v_int) dT/dz = d/dz(k dT/dz) + c (T_air − T),   c = 4 U_V d_o (1 − η_w) / d_i²
  T(0) = T_sat ;  techo Neumann ;  upwind hacia atrás ;  k en caras (armónica o aritmética)
  Caso B: ρ̄, k̄, c̄_p (Simpson).  Caso C: locales, v(z) = v_z ρ_sat / ρ(z).

Iteración de punto fijo (`while`) sobre el vector T_V(z): propiedades con CoolProp → sistema lineal →
repetir hasta max|ΔT| < tol. Con T_V convergido:
  BOG = (Q_L_in + Q_b + Q_wi + Q_VL)/(h_V − h_L) ;  BOR = BOG·86400/(ρ_L V LF)·100 [%/día]
  ε_BOR = (BOR_C − BOR_B)/BOR_B × 100 %

# Estado actual
- Hecho (11-nov): `src/properties.py` (CoolProp por nodo, cuenta NaN/inf, banda de saturación),
  `src/tank_steady.py` (`TankSteady`, casos B/C, variantes de una propiedad, `vint_zero`, tol 1e-9).
  Tests: `tests/test_regresion.py` (orquestador: C sin flags = B, B = estacionario real de CryoEvap,
  C = referencia independiente ≤ 1e-10 K, continuidad, Q_VL, balance del vapor, malla) y
  `tests/test_fisica.py` (tester-fisico). 50 passed. Figuras preliminares fig01 y fig05.
- Conservación: `residuo_global` es solo un cierre contable (casi tautológico). El criterio fuerte es
  el balance de energía del vapor normalizado por Q_in del vapor: C con `vint_zero=True` < 1 % desde
  N = 161 y → 0 como O(Δz). B NO cierra (≈ −2,2 % en H2 ≈ ρ̄/ρ_sat − 1): hallazgo sobre CryoEvap.
- Re-revisión 11-nov: **VERIFICADO** (18 mutaciones; 2 no detectadas: Robin ×2 y BOR con 86000 s).
  Reservas: los números usan `vint_zero=False` (H2-C balance del vapor −1,8 %); BOR absoluto y Robin
  sin test; `while` no converge en NH3 con N ≥ 5121 (resultados con N ≤ 1281).
  `scripts/diagnostico_steady.py` queda como diagnóstico antiguo.

# Flujo de trabajo
1. Implementación (tú): `src/` y `tests/test_regresion.py` (límite de consistencia: C con flags en False
   = B; B contra CryoEvap; convergencia de malla con orden ≈ 1). No avances hasta que pytest pase.
2. En paralelo:
   - `tester-fisico`: tests de coherencia física en `tests/test_fisica.py`.
   - `graficador`: barridos, figuras en `figs/` (datos en `results/`) y borrador de `reports/reporte.md`.
3. Corre pytest completo. Si algo falla, analiza la causa antes de corregir; nunca debilites un test para que pase.
4. `revisor-numerico`: revisión de `src/`, `tests/` y `reports/` (incluye conservación < 1 %).
5. Corrige los hallazgos críticos e importantes, vuelve a correr pytest y entrega un resumen final.
`research-cryoevap` se usa cuando haya que ubicar algo en CryoEvap (p. ej. al pasar a transiente).

# Reglas
- Pide aprobación del plan antes de escribir código.
- Cada subagente trabaja solo en sus carpetas: `tester-fisico` en `tests/`; `graficador` en `scripts/`,
  `figs/`, `results/` y `reports/`; `revisor-numerico` y `research-cryoevap` no editan nada.
- **CryoEvap (`~/CryoEvap`) es solo lectura.** Se extiende por subclase en este repo.
- **Nunca informes un resultado numérico que no haya pasado por los tests y el `revisor-numerico`.**
- Delega con prompts autocontenidos (los subagentes no ven esta conversación): rutas, caso, parámetros
  del tanque y criterio de éxito.
- No inventes datos de amoníaco (tanque, U, T_air): si faltan, márcalos como **SUPUESTO** y lístalos.
- Las elecciones no confirmadas con Min Yu se **parametrizan** (flags/argumentos), no se fijan.
- Al terminar, resume qué hizo cada subagente, qué falló y cómo se resolvió, y qué decisiones quedan.
- Idioma: español. Ecuaciones en LaTeX cuando se redacte texto para informe.

# Entorno
- Intérprete: `python` de un entorno con `pip install -r requirements.txt` (Python 3.13; numpy, scipy,
  CoolProp, matplotlib, pytest y cryoevap fijado al commit 859e9ba del fork). Nunca rutas absolutas.
- Repo: `~/IIQ3843-proyecto-herceg` → `src/`, `tests/`, `scripts/`, `figs/`, `results/`, `reports/`,
  `README.md`, `requirements.txt`.
- Material del curso (fuera del repo): `~/Desktop/UC/2026-2/Procesamiento de Hidrógeno/Proyecto Individual/`.

# Decisiones de la reunión con Min Yu (6-nov-2026)
- Iteración de punto fijo con `while` y tolerancia sobre T_V(z); luego balance y BOG/BOR.
- **Solo estacionario por ahora** (un cálculo para un LF fijo). Más adelante puede pasar a transiente.
- Usar CryoEvap (subclase). **Casos: solo B y C.**
- Pruebas iniciales con LF > 0,8; las corridas transientes de CryoEvap (≤ 6 h) son solo referencia.
  Con el código consolidado se pasa a los valores reales del tanque (aún por definir).

# Hallazgos del código base (no olvidar)
- Modelo isobárico: ΔH_LV es constante por física y la viscosidad no aparece en el modelo 1-D.
  Objetivo 2: barrido de presión para ΔH_LV + μ_V(T) para Rayleigh (pendiente de confirmar).
- `update_rho_V/k_V/cp_V` ignoran NaN/inf de CoolProp en silencio; con T_V uniforme en T_sat, CoolProp
  falla en los nodos 1..N (CryoEvap solo desplaza el nodo 0 en 1e-3 K).
- Robin en el techo (`tank.py:111/211`) parece tener k mal ubicado; usamos Neumann por defecto.
- ε_BOR es pequeño porque las propiedades del vapor solo entran al BOR a través de Q_VL.

# Decisiones abiertas (para Min Yu)
1. ¿Objetivo 2 con barrido de P para ΔH_LV + Rayleigh con μ(T) es aceptable?
2. ¿Se elimina v_int en el caso C (recomendado por conservación)?
3. ¿Forma conservativa ∂z(k ∂zT) y v(z) por continuidad para el caso C?
4. Longitud característica y criterio para Rayleigh.
5. Definición del error de conservación (balance global, del vapor o ambos).
6. Tanque de amoníaco de referencia (V, d_i, d_o, U, T_air, LF) y datos de validación.
7. ¿Medir también el perfil de T o Q_VL, además del BOR, dado que ε_BOR es mínimo?
8. Tolerancia y norma del `while` (hoy parametrizadas; se recomienda 1e-9 K por defecto).
