# Modelo físico y matemático — Evaporación de amoníaco en tanque criogénico

## 1. Modelo físico

El sistema modelado es un tanque de almacenamiento criogénico cilíndrico vertical que contiene amoníaco licuado (NH₃) a presión aproximadamente atmosférica y a su temperatura de saturación ($`T_{sat} \approx 239{,}8`$ K, es decir −33,4 °C). El objetivo es describir cómo entra calor del ambiente, cómo se calienta y estratifica el vapor, y a qué velocidad se evapora el líquido (boil-off), evaluando las propiedades termofísicas del vapor de forma local (punto a punto en $`z`$) en lugar de promediadas espacialmente en toda la columna.

### Sistema modelado

El tanque se divide en dos zonas separadas por la interfaz líquido–vapor, ubicada en $`z = 0`$:

- **Zona de líquido** (parte inferior): amoníaco saturado, con una fracción de llenado LF. Se trata como un único volumen de líquido $`V_L`$ a temperatura uniforme $`T_{sat}`$.
- **Zona de vapor** (parte superior): columna de vapor de altura $`l_V`$ que se estratifica térmicamente. Su temperatura $`T(z)`$ crece desde $`T_{sat}`$ en la interfaz ($`z = 0`$) hasta un valor mayor en el techo ($`z = l_V`$), porque las paredes en contacto con el vapor están más calientes que la interfaz.

### Esquema físico

![Esquema físico del tanque](figs/esquema_fisico.png)

*Figura 1. Corte del tanque con las dos zonas, los flujos de calor ($`\dot{Q}_{L,in}`$, $`\dot{Q}_V`$, $`\dot{Q}_{wi}`$, $`\dot{Q}_b`$, $`\dot{Q}_{VL}`$), los flujos de masa ($`\dot{B}_L`$ en la interfaz y $`\dot{B}_{BOG}`$ por el techo) y el campo de velocidad $`v(z)`$, que se obtiene de la continuidad. La nomenclatura es la misma que la de la sección 2 y la del código.*

### Fenómenos considerados

- **Conducción** de calor en el vapor a lo largo de la coordenada vertical $`z`$.
- **Advección**: el vapor generado en la interfaz asciende hacia el techo con una velocidad $`v(z)`$, arrastrando energía.
- **Ingreso de calor desde el ambiente** a través de las paredes y el fondo del tanque: hacia el líquido ($`\dot{Q}_{L,in}`$), hacia el vapor ($`\dot{Q}_V`$, de la cual una fracción $`\eta_w`$ se reconduce hacia la interfaz como $`\dot{Q}_{wi}`$) y por el fondo ($`\dot{Q}_b`$).
- **Evaporación en la interfaz**: el calor neto que llega al líquido se consume como calor latente $`\Delta H_{LV}`$ y genera el boil-off gas (BOG).
- **Transferencia de calor del vapor al líquido** en la interfaz, por conducción ($`\dot{Q}_{VL}`$).
- **Salida de BOG por el techo** (venteo), que mantiene la presión del tanque constante.
- El proceso es **transitorio**: tanto el perfil de temperatura del vapor $`T(z,t)`$ como el volumen de líquido $`V_L(t)`$ evolucionan en el tiempo.

### Fenómenos no considerados

- **Convección natural en el vapor.** El transporte vertical se modela como conducción más advección; no se resuelve un campo convectivo ni se usa una correlación de Rayleigh para corregir la conductividad efectiva.
- **Gradientes radiales y circunferenciales**, tanto en el vapor como en la pared.
- **Estratificación interna del líquido** y, por lo tanto, el fenómeno de *rollover*.
- **Caída de presión** a lo largo de la columna de vapor.

### Supuestos y su justificación

1. **Isobárico.** El venteo del BOG mantiene la presión del tanque constante. En consecuencia la temperatura de saturación $`T_{sat}`$, la densidad del líquido $`\rho_L`$ y el calor latente de vaporización $`\Delta H_{LV}`$ se consideran constantes. Es el régimen normal de operación de un tanque de almacenamiento con alivio de presión.
2. **Unidimensional en $`z`$.** La estratificación térmica del vapor es dominante en la dirección vertical; los gradientes radiales y circunferenciales se desprecian frente al gradiente axial. Es la hipótesis sobre la que se construye el modelo de CryoEvap (Huerta, Tapia y Vesovic, 2025).
3. **Líquido a $`T_{sat}`$ uniforme.** El líquido se mantiene bien mezclado y a saturación, de modo que se representa como un único volumen a temperatura uniforme; no se resuelve un perfil de temperatura interno dentro del líquido.
4. **Sin ecuación de momentum.** No se resuelve un balance de cantidad de movimiento para el vapor. La velocidad del vapor se obtiene directamente del balance de masa (continuidad) a partir de la tasa de evaporación. Esto es consistente con un flujo a baja velocidad e impulsado por la evaporación, en el que el campo de velocidades queda determinado por la conservación de masa y no por fuerzas inerciales o viscosas.
5. **Techo adiabático.** Se impone flujo conductivo nulo en $`z = l_V`$, equivalente a $`U_{roof} = 0`$. El código también admite una condición de Robin en el techo, pero no se usa en este trabajo.
6. **Calor por el fondo.** $`\dot{Q}_b`$ se modela como $`\dot{Q}_b = U_L A_T (T_{air} - T_{sat})`$, es decir, con el mismo coeficiente global del líquido aplicado sobre la sección transversal del tanque. **Este es un supuesto de peso**: con los parámetros usados aquí, $`\dot{Q}_b`$ representa cerca del 22 % del calor total que entra al tanque, de modo que el BOR calculado depende directamente de esta elección. En un tanque real el aporte por el fondo suele fijarse por diseño (calefactor de fondo a tasa constante), caso que el código también admite mediante `Q_b_fixed`.
7. **Propiedades termofísicas del fluido** ($`\rho`$, $`k`$, $`c_p`$, $`h`$) evaluadas con la ecuación de estado de Helmholtz implementada en CoolProp (Bell et al., 2014). El aporte de este trabajo consiste en evaluar las propiedades del vapor de forma local en cada nodo de la malla, en lugar de usar un valor promediado espacialmente en toda la columna, y cuantificar su impacto sobre la tasa de evaporación diaria (BOR).

### Referencias

1. Huerta, F., & Vesovic, V. (2025). *CryoEvap: An open-source software to simulate the evaporation of cryogenic liquids in vertically orientated storage tanks*. SoftwareX, 30, 102099. https://doi.org/10.1016/j.softx.2025.102099 (Paquete de software de código abierto sobre el que se basa este trabajo.)
2. Huerta, F., Tapia, I., & Vesovic, V. (2025). *A 1-D model for the non-isobaric evaporation of cryogenic liquids in storage tanks*. Journal of Energy Storage. (Modelo físico-matemático 1-D no isobárico que implementa CryoEvap.)
3. Huerta, F., & Vesovic, V. (2019). *A realistic vapour-phase heat transfer model for the weathering of LNG stored in large tanks*. Fuel, 235, 359–371. doi:10.1016/j.fuel.2018.07.085. (Modelo de transferencia de calor y estratificación del vapor.)
4. Bell, I. H., Wronski, J., Quoilin, S., & Lemort, V. (2014). *Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp*. Industrial & Engineering Chemistry Research, 53(6), 2498–2508. doi:10.1021/ie4033999. (Evaluación de las propiedades termofísicas.)

## 2. Modelo matemático

El código resuelve un balance de energía transitorio para el vapor acoplado a un balance de masa para el líquido. Toda la nomenclatura coincide con el esquema de la figura 1: $`z`$ es la coordenada vertical medida desde la interfaz ($`z = 0`$) hasta el techo ($`z = l_V`$), $`T(z,t)`$ el perfil de temperatura del vapor, $`T_{sat}`$ la temperatura de saturación, y los $`\dot{Q}`$ los flujos de calor.

### Nomenclatura

| Símbolo | Significado | Unidad | En el código |
| --- | --- | --- | --- |
| $`T(z,t)`$ | Temperatura del vapor | K | `T_V` |
| $`T_{sat}`$ | Temperatura de saturación del líquido | K | `T_sat` |
| $`T_{air}`$ | Temperatura ambiente | K | `T_air` |
| $`\rho(T)`$, $`c_p(T)`$, $`k(T)`$ | Densidad, calor específico y conductividad del vapor (locales) | kg/m³, J/(kg·K), W/(m·K) | `rho`, `cp`, `k` |
| $`\bar{\rho}_V`$, $`\bar{c}_p`$, $`\bar{k}`$ | Las mismas, promediadas en $`z`$ con la regla de Simpson (caso B) | — | `rho_V_avg`, … |
| $`\rho_{V,sat}`$, $`\rho_L`$ | Densidad del vapor saturado y del líquido | kg/m³ | `rho_V_sat`, `rho_L` |
| $`v(z)`$, $`v_{int}`$ | Velocidad del vapor y velocidad de la interfaz | m/s | `v`, `v_int` |
| $`U_L`$, $`U_V`$ | Coef. global de transferencia de calor hacia líquido y vapor | W/(m²·K) | `U_L`, `U_V` |
| $`d_i`$, $`d_o`$ | Diámetro interno y externo del tanque | m | `d_i`, `d_o` |
| $`A_L`$, $`A_V`$, $`A_T`$ | Área de pared (líquido), de pared (vapor) y sección transversal | m² | `A_L`, `A_V`, `A_T` |
| $`\eta_w`$ | Fracción del calor de pared del vapor reconducida a la interfaz | – | `eta_w` |
| $`\Delta H_{LV}`$ | Calor latente de vaporización | J/kg | `h_V - h_L` |
| $`V_L`$, $`V_V`$ | Volumen de líquido y de vapor | m³ | `V_L`, `V_V` |
| $`\dot{Q}_{L,in}`$, $`\dot{Q}_V`$, $`\dot{Q}_{wi}`$, $`\dot{Q}_b`$, $`\dot{Q}_{VL}`$ | Flujos de calor (ver abajo) | W | `Q_L_in`, `Q_V`, … |
| $`\dot{B}_L`$ | Caudal de evaporación en la interfaz | kg/s | `B_L` |
| $`\dot{B}_{BOG}`$ | Caudal de boil-off que sale por el techo | kg/s | `BOG` |

### Conservación de energía del vapor

Ecuación de transporte transitoria para el vapor, **con el término difusivo escrito en forma conservativa** para admitir una conductividad que varía en el espacio (caso C). El término advectivo se mantiene en forma no conservativa:

$$\rho(T)\,c_p(T)\left[\frac{\partial T}{\partial t} + \big(v(z)-v_{int}\big)\frac{\partial T}{\partial z}\right] = \frac{\partial}{\partial z}\!\left(k(T)\,\frac{\partial T}{\partial z}\right) + \dot{S}_w$$

El primer término del corchete es la acumulación de energía; el segundo es la advección del vapor ascendente respecto de la interfaz móvil; el término de la derecha es la conducción con conductividad local dentro de la derivada. El término fuente por el calor que entra a través de la pared en contacto con el vapor es:

$$\dot{S}_w = \frac{4\,U_V\,d_o}{d_i^{2}}\,(1-\eta_w)\,(T_{air}-T)$$

**Caso B (código original, caso base).** Las propiedades $`\rho`$, $`c_p`$ y $`k`$ se evalúan por nodo y luego se promedian espacialmente sobre toda la columna de vapor con la regla de Simpson. Al ser constantes salen de la derivada y la ecuación se reduce a la forma con difusividad térmica constante $`\alpha = \bar{k}/(\bar{\rho}_V\,\bar{c}_p)`$`. La diferencia entre ambos casos no se limita a la conductividad dentro de la derivada: en el caso B la velocidad del vapor es uniforme (`$`v = v_z`$`) y la velocidad de la interfaz se construye con la densidad promediada, `$`v_{int} = v_z\,\bar{\rho}_V/\rho_L`$, en lugar de la expresión de continuidad que se da más abajo.

**Caso C (modificación de este trabajo).** Las propiedades se mantienen locales en $`z`$ dentro de la ecuación, y pueden activarse por separado ($`\rho`$, $`k`$, $`c_p`$) para aislar el efecto de cada una. Con las tres desactivadas se recupera el caso B exactamente, lo que sirve como límite de consistencia.

### Velocidades a partir de la continuidad

No hay ecuación de momentum: la velocidad del vapor se obtiene del balance de masa. La velocidad de referencia en la interfaz y el caudal base de evaporación son:

$$v_z = \frac{4\,\dot{B}_{L,0}}{\rho_{V,sat}\,\pi\,d_i^{2}}, \qquad \dot{B}_{L,0} = \frac{\dot{Q}_{L,in}+\dot{Q}_b+\dot{Q}_{wi}}{\Delta H_{LV}}$$

Por continuidad, al variar la densidad con la altura, la velocidad local del vapor y la velocidad de la interfaz en el caso C son:

$$v(z) = v_z\,\frac{\rho_{V,sat}}{\rho(T)}, \qquad v_{int} = v_z\,\frac{\rho_{V,sat}}{\rho_L}$$

### Condiciones de borde e inicial

En la interfaz líquido–vapor el vapor está a la temperatura de saturación (Dirichlet); en el techo el flujo conductivo es nulo (Neumann, techo adiabático):

$$T(0,t) = T_{sat}, \qquad \left.\frac{\partial T}{\partial z}\right|_{z=l_V} = 0$$

La condición inicial es vapor a saturación en toda la columna y el tanque lleno hasta la fracción de llenado:

$$T(z,0) = T_{sat}, \qquad V_L(0) = LF \cdot V$$

### Flujos de calor

Calor del ambiente hacia el líquido y hacia el vapor, fracción reconducida a la interfaz, calor por el fondo, y conducción del vapor al líquido en la interfaz:

$$\dot{Q}_{L,in} = U_L\,A_L\,(T_{air}-T_{sat}), \qquad \dot{Q}_V = U_V\,A_V\,(T_{air}-\bar{T}_V), \qquad \dot{Q}_b = U_L\,A_T\,(T_{air}-T_{sat})$$

$$\dot{Q}_{wi} = \eta_w\,\dot{Q}_V, \qquad \dot{Q}_{VL} = k_{int}\,A_T\left.\frac{\partial T}{\partial z}\right|_{z=0}$$

donde $`\bar{T}_V`$ es la temperatura media del vapor.

**La conductividad en la interfaz $`k_{int}`$ es donde se concentra la modificación de este trabajo.** El calor $`\dot{Q}_{VL}`$ es un flujo que ocurre *en* la interfaz, de modo que en el caso C se evalúa con la conductividad local del nodo $`z = 0`$, mientras que el caso base usa el promedio de Simpson sobre toda la columna, que mezcla el vapor caliente del techo en un flujo que no lo ve:

$$k_{int} = \begin{cases} \bar{k} = \dfrac{1}{l_V}\displaystyle\int_0^{l_V} k(T)\,dz & \text{(caso B)}\\[2ex] k\big(T(0)\big) & \text{(caso C)} \end{cases}$$

Por esta razón los valores de $`\dot{Q}_{VL}`$ de B y de C no son comparables uno a uno como efecto físico: responden a definiciones distintas de $`k_{int}`$.

### Balance de masa del líquido

El volumen de líquido disminuye por el calor neto que llega al líquido, consumido como calor latente:

$$\frac{dV_L}{dt} = -\frac{\dot{Q}_{L,in}+\dot{Q}_b+\dot{Q}_{VL}+\dot{Q}_{wi}}{\rho_L\,\Delta H_{LV}}$$

### Boil-off gas (BOG) y boil-off rate (BOR)

El caudal de evaporación en la interfaz y el caudal total de gas que sale por el techo son:

$$\dot{B}_L = \frac{\dot{Q}_{L,in}+\dot{Q}_b+\dot{Q}_{VL}+\dot{Q}_{wi}}{\Delta H_{LV}}, \qquad \dot{B}_{BOG} = \dot{B}_L + \bar{\rho}_V\,\frac{dV_L}{dt} - V_V\,\frac{d\bar{\rho}_V}{dt}$$

con $`\Delta H_{LV} = h_{V,sat} - h_{L,sat}`$. Ambos caudales **no son iguales**: difieren en la acumulación de masa dentro de la zona de vapor, que es la que capturan los dos últimos términos. En régimen estacionario esa diferencia se anula.

Finalmente, la tasa de evaporación diaria (boil-off rate) se expresa como porcentaje del **inventario inicial de líquido** por día:

$$\mathrm{BOR} = \frac{\dot{B}_{BOG}\cdot 86400}{\rho_L\,V_L(0)}\times 100 \quad [\%/\text{día}]$$

Se normaliza por $`V_L(0)`$ y no por el volumen instantáneo para que el BOR de distintos instantes sea comparable entre sí a lo largo de una misma simulación.

El indicador que compara ambos tratamientos de las propiedades es el error relativo

$$\varepsilon_{BOR} = \frac{\mathrm{BOR}_C - \mathrm{BOR}_B}{\mathrm{BOR}_B}\times 100\,\%$$

que cuantifica el impacto de evaluar las propiedades del vapor de forma local frente a promediada.
