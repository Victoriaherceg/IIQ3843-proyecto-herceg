# CryoEvap explicado — guía integrada

Guía de referencia del proyecto IIQ3843 · Tema 18 (Victoria Herceg). Junta todo lo conversado sobre
CryoEvap: qué simula, sus ecuaciones, cómo las resuelve, dónde promedia las propiedades del vapor,
qué problemas tiene y cómo lo extendimos (casos B y C).

Archivos de CryoEvap (solo lectura, `~/CryoEvap/cryoevap/`):
`storage_tanks/tank.py` (clase `Tank`) y `cryogens/cryogen.py` (clase `Cryogen`).

---

## 1. Qué simula

Un tanque cilíndrico con **líquido criogénico abajo** (LH₂, amoníaco) y **vapor arriba**. Por las paredes
entra calor del ambiente; ese calor evapora líquido. El vapor formado sube y sale por el techo: es el
**BOG** (*boil-off gas*). CryoEvap calcula cuánto se evapora por día: el **BOR** (*boil-off rate*).

```
        ┌──────────┐  ← techo   (z = l_V)
        │  VAPOR   │  ← entra calor por la pared → el vapor se calienta
        │  T_V(z)  │  ← el vapor sube y sale como BOG
        ├──────────┤  ← interfaz (z = 0), siempre a T_sat
        │ LÍQUIDO  │  ← entra calor por pared y fondo → se evapora
        └──────────┘
```

Supuestos centrales:
- **Isobárico**: la presión P es constante ⇒ T_sat(P) y ΔH_LV = h_V − h_L son constantes.
- **1-D en el vapor**: la temperatura del vapor solo depende de la altura z (y del tiempo).
- **Líquido a T_sat**: todo el calor que llega al líquido lo evapora.
- La **viscosidad no aparece** en ninguna ecuación (solo serviría para el número de Rayleigh).

---

## 2. Incógnitas

| Incógnita | Qué es | Ecuación (método) |
|---|---|---|
| $V_L(t)$ | volumen de líquido; baja al evaporarse | `sys_liq_volume` (`tank.py:126`) |
| $T_V(z,t)$ | temperatura del vapor en cada nodo | `sys_temperature` (`tank.py:145`) |

Se juntan en un solo vector $\mathbf y = [V_L, T_0, \dots, T_{N-1}]$ en `sys_isobaric` (`tank.py:216`).

---

## 3. Geometría y malla

- $z$ va de la **interfaz** ($z = 0$) al **techo** ($z = l_V$); $l_V$ = altura de vapor = $l\,(1-LF)$.
- Malla **adimensional** `z_grid` de 0 a 1 con $N$ nodos equiespaciados; paso físico
  $\Delta z = \Delta z_{adim}\cdot l_V$. En el tanque LH2: $\Delta z = 0{,}1$ m → $N = 41$.

```
 nodo N-1  ●  techo        ← Neumann (o Robin)
 nodo i+1  ●
 nodo i    ●  ← ecuación en nodos interiores 1 … N-2
 nodo i-1  ●
 nodo 0    ●  interfaz     ← T = T_sat (Dirichlet)
 ─────────────  líquido
```

---

## 4. Los calores

| Calor | Entra por | Va a |
|---|---|---|
| $Q_{L,in}$ | pared mojada por el líquido | evapora líquido |
| $Q_b$ | fondo (fijo, 100 W en el ejemplo) | evapora líquido |
| $Q_{wi} = U_V A_V\,\eta_w\,(T_{air}-\bar T_V)$ | pared del vapor, fracción $\eta_w$ | directo a la interfaz (no calienta el vapor) |
| $S_{wall}$ (por volumen) | pared del vapor, fracción $1-\eta_w$ | **calienta el vapor** |
| $Q_{VL}$ | conducción del vapor caliente a la interfaz | evapora líquido |

Reparto del calor de la pared del vapor con $\eta_w$ (0,8 en el ejemplo: 80 % baja directo a la interfaz):

$$S_{wall} = \frac{4\,U_V\,d_o}{d_i^2}\,(1-\eta_w)\,(T_{air} - T) \qquad (\texttt{tank.py:198})$$

---

## 5. Velocidades

$$v_z = \frac{4\,\dot B_{L,0}}{\rho_{V,sat}\,\pi d_i^2}, \qquad \dot B_{L,0} = \frac{Q_{L,in}+Q_b+Q_{wi}}{h_V - h_L} \qquad (\texttt{tank.py:508-513})$$

$$v_{int} = v_z\,\frac{\bar\rho_V}{\rho_L} \qquad (\texttt{tank.py:175})$$

- $v_z$: velocidad con que sube el vapor recién evaporado.
- $v_{int}$: velocidad con que baja el nivel del líquido. En la ecuación aparece $(v_z - v_{int})$.

---

## 6. La ecuación del vapor

$$\frac{\partial T}{\partial t} = \underbrace{\bar\alpha\,\frac{\partial^2 T}{\partial z^2}}_{\text{conducción}}
\;-\; \underbrace{(v_z - v_{int})\,\frac{\partial T}{\partial z}}_{\text{advección}}
\;+\; \underbrace{\frac{\bar\alpha}{\bar k}\,S_{wall}}_{\text{pared}}
\qquad (\texttt{tank.py:201})$$

- **Conducción**: el calor baja del techo caliente hacia el líquido frío.
- **Advección**: transporte de calor porque el fluido se mueve. El vapor frío recién evaporado sube y
  arrastra frío hacia arriba (compite con la conducción, que lleva calor hacia abajo).
- **Pared**: calor del ambiente que entra al vapor.

$\bar\alpha = \bar k/(\bar\rho\,\bar c_p)$ es una **única difusividad para todo el vapor** (`tank.py:178`).

### Discretización (método de las líneas)

| Término | Discreto en el nodo $i$ | Orden |
|---|---|---|
| Conducción | $\bar\alpha\,(T_{i-1} - 2T_i + T_{i+1})/\Delta z^2$ (centrada) | 2 |
| Advección | $(v_z - v_{int})\,(T_i - T_{i-1})/\Delta z$ (**upwind hacia atrás**) | 1 |
| Pared | $S_{wall}(T_i)/(\bar\rho\,\bar c_p)$ | — |

Upwind hacia atrás porque el vapor **sube**: la información viene del nodo de abajo. Es estable pero de
primer orden: el error de discretización baja ∝ Δz (al duplicar N se reduce a la mitad).

---

## 7. Condiciones de borde e inicial

**Interfaz ($z=0$) — Dirichlet:** $T_0 = T_{sat}(P)$. El vapor que toca el líquido está en equilibrio con
él. En CryoEvap: `dT[0] = 0`. Consecuencia: ΔH_LV constante.

**Techo ($z=l_V$) — Neumann (la que usamos):**
$$\left.\frac{\partial T}{\partial z}\right|_{techo} = 0 \;\Longrightarrow\; 3T_{N-1} - 4T_{N-2} + T_{N-3} = 0$$
Sin flujo de calor por el techo. Segundo orden hacia atrás; en el transiente CryoEvap escribe
`dT[-1] = (4 dT[-2] − dT[-3])/3` (`tank.py:214`).

**Techo — Robin (opcional, no usada):**
$$k\left.\frac{\partial T}{\partial z}\right|_{techo} = U_{roof}(1-\eta_w)\,(T_{air} - T_{techo})$$
En CryoEvap (`tank.py:111/211`) $k$ parece mal ubicada (multiplica donde debería dividir; en la versión
transiente no aparece). `TankSteady` la tiene en la forma correcta, pero sin test.

**Condición inicial (transiente):** todo el vapor a $T_{sat}$. Ahí CoolProp falla en todos los nodos
menos el 0 (que CryoEvap desplaza +10⁻³ K) y CryoEvap no avisa.

---

## 8. Dónde promedia las propiedades (el centro del proyecto)

Cada vez que evalúa la ecuación, `sys_temperature` llama a `update_rho_V/k_V/cp_V` (`tank.py:167-169`):

1. **Calcula por nodo** con CoolProp (cada nodo tiene su $T$):
   `cryogen.py:108` → $\rho_V(z)$ · `cryogen.py:134` → $k_V(z)$ · `cryogen.py:160` → $c_{p,V}(z)$
2. **Promedia en z** con Simpson y se queda con un número por propiedad:
   `cryogen.py:115/141/165` → $\bar\rho_V$, $\bar k_V$, $\bar c_{p,V}$

$$\bar\phi = \int_0^1 \phi(z_{adim})\,dz_{adim}$$

CryoEvap **ya conoce** el perfil en z, pero lo descarta: el vapor de abajo (frío, denso) y el de arriba
(caliente, liviano) se tratan igual. Las propiedades varían en el tiempo, no en el espacio.

El promedio también se usa en $v_{int}$ (`tank.py:175`) y en $Q_{VL}$ con $\bar k_V$ (`tank.py:246`).

---

## 9. Calor del vapor al líquido, BOG y BOR

Gradiente de 2º orden hacia adelante en la interfaz (`tank.py:246-253`):

$$Q_{VL} = k_{int}\,A_T\,\frac{-3T_0 + 4T_1 - T_2}{2\,\Delta z}$$

$$\dot m_{BOG} = \frac{Q_{L,in} + Q_b + Q_{wi} + Q_{VL}}{h_V - h_L}, \qquad
BOR = \frac{\dot m_{BOG}\cdot 86\,400}{\rho_L\,V\,LF}\times 100\ [\%/\text{día}]$$

En el transiente, CryoEvap reconstruye BOG y los calores **después** de integrar (`_reconstruct`,
`tank.py:349`), con derivadas por diferencias finitas.

---

## 10. Cómo integra en el tiempo: RK45

El método de las líneas deja un sistema de EDOs $d\mathbf y/dt = \mathbf f(t,\mathbf y)$ que CryoEvap resuelve
con `solve_ivp(..., method='RK45', atol=1e-6, rtol=1e-6)` (`tank.py:117`).

- **Runge–Kutta**: en vez de usar solo la pendiente del inicio del paso (Euler, orden 1), evalúa
  $\mathbf f$ **7 veces** dentro del paso y las combina para cancelar errores.
- **"45"**: con esas evaluaciones arma una solución de orden 5 y otra de orden 4; su diferencia estima el
  error del paso.
- **Paso adaptativo**: si el error es menor que $\text{atol}+\text{rtol}|\mathbf y|$ acepta y agranda
  $\Delta t$; si no, rechaza y achica. Pasos cortos al inicio, largos cerca del estado estable.
- **Punto débil — rigidez**: RK45 es explícito; es estable solo si
  $\Delta t \lesssim \Delta z^2/(2\alpha)$. Con malla fina (o con k variable, caso C) debe dar pasos
  diminutos. Alternativas implícitas: **BDF/Radau** (decisión abierta con Min Yu).

Nuestro solver es **estacionario**: no usa RK45. RK45 solo aparece en la corrida transiente de
referencia (≤ 6 h) y aparecería si más adelante se pasa a transiente.

---

## 11. Problemas encontrados en CryoEvap

| Problema | Dónde | Consecuencia |
|---|---|---|
| NaN/inf de CoolProp ignorados en silencio | `cryogen.py:111/137/163` | Con el vapor en T_sat, CoolProp falla en casi todos los nodos y nadie se entera |
| El promedio de ρ no conserva el caudal de vapor | ecuación del vapor | Balance de energía del vapor ≈ −2,2 % (H₂) que no mejora con la malla |
| $v_{int}$ cuenta dos veces el movimiento de la interfaz | `tank.py:175` | Sesgo ≈ −ρ_V/ρ_L (−1,8 % H₂, −0,13 % NH₃) |
| Robin del techo con k mal ubicada | `tank.py:111/211` | No nos afecta (usamos Neumann) |
| `sys_liq_volume` corre antes que `sys_temperature` | `tank.py:216` | Usa los promedios de la evaluación anterior (desfase de una evaluación) |

---

## 12. Nuestra extensión: `TankSteady` (sin tocar CryoEvap)

`src/tank_steady.py` define `TankSteady(Tank)`: **hereda** todo de `Tank` (geometría, calores, propiedades
del líquido, $v_z$) y agrega `solve_steady`, que resuelve el perfil **estacionario** ($\partial T/\partial t = 0$)
con la iteración acordada con Min Yu:

```
T_V = T_sat (+1e-3 K en nodos pegados a T_sat)   ← suposición inicial
while max|T_nuevo − T_viejo| > tol (1e-9 K):
    propiedades con CoolProp en cada nodo          (src/properties.py, cuenta fallos)
    caso B: promediarlas  |  caso C: usarlas locales
    armar y resolver el sistema lineal (sparse)    → T_nuevo
balance: Q_VL, BOG, BOR, residuos de conservación
```

Ecuación estacionaria que se resuelve (forma conservativa):

$$\rho\,c_p\,(v - v_{int})\,\frac{dT}{dz} = \frac{d}{dz}\!\left(k\,\frac{dT}{dz}\right) + c\,(T_{air} - T),
\qquad c = \frac{4U_Vd_o}{d_i^2}(1-\eta_w)$$

---

## 13. Caso B vs caso C

Iguales en ambos: malla, condiciones de borde, calores, $v_z$, fórmula de BOG/BOR y la necesidad del
`while` (en B porque el promedio depende del perfil; en C porque cada nodo depende de su T).

| | **Caso B** (CryoEvap) | **Caso C** (extensión) |
|---|---|---|
| Propiedades | $\bar\rho,\ \bar k,\ \bar c_p$: un número para todo el vapor | $\rho(z),\ k(z),\ c_p(z)$: un valor por nodo |
| Conducción | $\bar k\,(T_{i+1}-2T_i+T_{i-1})/\Delta z^2$ | $[k_{i+\frac12}(T_{i+1}-T_i) - k_{i-\frac12}(T_i-T_{i-1})]/\Delta z^2$ |
| $k$ entre nodos | no hace falta | media armónica $2k_ik_{i+1}/(k_i+k_{i+1})$ |
| Velocidad | $v_z$ uniforme | $v(z) = v_z\,\rho_{sat}/\rho(z)$ (continuidad) |
| Advección | $\bar\rho\,\bar c_p\,(v_z-v_{int})(T_i-T_{i-1})/\Delta z$ | $\rho_i c_{p,i}(v_i-v_{int})(T_i-T_{i-1})/\Delta z$ |
| $v_{int}$ | $v_z\,\bar\rho/\rho_L$ | $v_z\,\rho_{sat}/\rho_L$ (o 0 con `vint_zero=True`) |
| $k$ en $Q_{VL}$ | $\bar k$ | $k$ local en la interfaz |
| Caudal de vapor | $\bar\rho\,v_z A$ ≠ real | $\rho_{sat}v_z A$ constante en z (masa conservada) |

**Por qué la forma conservativa:** si k varía en z,
$\partial_z(k\,\partial_zT) = k\,\partial_z^2T + \partial_zk\,\partial_zT$. Usar solo $k\,\partial_z^2T$
pierde el segundo término y el calor que sale de un nodo ya no es el que entra al vecino. Con k en las
caras, los flujos internos se cancelan de a pares y el balance global cierra.

**Regla de oro (límite de consistencia):** con `local_rho = local_k = local_cp = False`, C da exactamente B.
Activando **un solo** flag se aísla cada propiedad.

---

## 14. Qué se verificó y qué salió (tanque LH2, estacionario, LF = 0,9)

Verificación (50 tests, `revisor-numerico`: VERIFICADO):
- B = estado estacionario del `Tank.sys_temperature` real de CryoEvap (dT/dt ≈ 10⁻¹⁶).
- C = implementación independiente (≤ 10⁻¹⁰ K); continuidad $\rho v = \rho_{sat}v_z$; Q_VL independiente.
- Error de malla de orden 1 (upwind); BOR independiente de la malla.

| | H₂ | NH₃ (tanque LH2, **supuesto**) |
|---|---|---|
| BOR_B [%/día] | 0,172943 | 1,56264·10⁻³ |
| BOR_C [%/día] | 0,172942 | 1,56255·10⁻³ |
| ε_BOR | −3,8·10⁻⁴ % | −5,6·10⁻³ % |
| Propiedad dominante | k_V > cp_V > ρ_V | ρ_V > k_V > cp_V |

Lectura:
- **BOR**: casi no cambia, porque las propiedades del vapor solo entran vía $Q_{VL}$ (~0,16 W de ~1 160 W en H₂).
- **Perfil**: B y C difieren ~0,02 K en el techo; las propiedades locales se apartan ±1–2 % del promedio.
- **Conservación**: el balance de energía del vapor cierra en C (< 1 %, → 0 al refinar) con `vint_zero=True`;
  en B queda en ≈ −2,2 % (H₂) aunque se refine. Hallazgo: el promedio espacial de CryoEvap no conserva
  la energía del vapor.

---

## 15. Glosario rápido

- **BOG / BOR**: gas evaporado (kg/s) / fracción del líquido evaporada por día (%/día).
- **LF**: fracción de llenado (volumen de líquido / volumen del tanque).
- **Advección**: transporte de calor porque el fluido se mueve.
- **Conducción**: transporte de calor molécula a molécula (ley de Fourier, $q = -k\,\partial T/\partial z$).
- **Dirichlet / Neumann / Robin**: borde con T fija / con flujo fijo (aquí 0) / con flujo proporcional a una diferencia de T.
- **Upwind**: diferencia que toma información del lado de donde viene el flujo.
- **Simpson**: regla de integración numérica de 2º orden (usada para el promedio en z).
- **Punto fijo**: iterar $T \to F(T)$ hasta que deje de cambiar.
- **Rigidez**: sistema con escalas de tiempo muy distintas; los métodos explícitos necesitan pasos diminutos.
