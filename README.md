# Secado de leña de eucalipto en Talca: modelo 2D transiente

Proyecto semestral IIQ2003 – Fenómenos de Transporte (PUC Chile, 2026-2)

Integrantes: Francisca Pozo Parot, Cristina Undurraga Errázuriz, Alexander Stronach Taverne

## 1 Descripción de proyecto

La leña es una de las principales fuentes de calefacción residencial en el centro-sur de Chile, y aunque traiga problemas ambientales, es indispensable para vivir en estos lugares. En Talca (lugar en el cual se realiza este análisis), la combustión residencial de leña es la principal fuente calor, pero también de material particulado fino MP2,5 el cual es dañino para la salud y la calidad del aire. Para una ciudad que cuenta con un Plan de Descontaminación Atmosférica [1], estos temas son de suma importancia.

Cuando la leña está húmeda, parte de la energía se gasta en evaporar agua y la combustión es incompleta, perdiendo eficiencia en este combustible si queremos calentar nuestro entorno. Un calefactor de doble cámara emite el doble de MP2,5 con leña de 40 % de humedad que con leña de 25 % [2], es por eso que es tan importante utilizar madera seca para combustión. Por eso la NCh 2907 y el Ministerio de Energía definen como leña seca la que tiene 25 % de humedad o menos [3].

**Problema:** El secado natural depende del clima y del tamaño de la leña, y si no se planifica, la leña llega húmeda al invierno, dañando la eficiencia del combustible y la calidad de aire del sector.

**Objetivo:** Calcular el tiempo que tarda un leño de eucalipto en alcanzar 25 % de humedad media (t_25) en las condiciones de enero y julio de Talca, para diámetros de 15 y 10 cm, e identificar si quedan zonas húmedas en su interior.

## 2 Sistema físico y modelo

Se modelará un trozo de leño como un cilindro de radio R y largo L, con humedad inicial uniforme M_0, expuesto a aire con temperatura y humedad relativa constantes. El agua difunde hacia la superficie (lateral y extremos) y se pierde al aire mediante convección, siendo este un fenómeno de transporte de masa 2D transiente.

Se simula un cuarto del corte axial (0 ≤ r ≤ R, 0 ≤ z ≤ L/2).

**Ecuación**:

∂M/∂t = D·(∂²M/∂r² + (1/r)∂M/∂r + ∂²M/∂z²)

**Condiciones:**

| Posición | Condición |
|---|---|
| t = 0 | M = M_0 |
| r = 0 | ∂M/∂r = 0 |
| z = L/2 | ∂M/∂z = 0 |
| r = R | −D ∂M/∂r = h_m (M_sup − M_eq) |
| z = 0 | D ∂M/∂z = h_m (M_sup − M_eq) |

M(r,z,t) es contenido de humedad en base seca (kg agua/kg madera seca). M_sup será la humedad en la superficie del leño. M_eq sale de la isoterma de Hailwood–Horrobin [12] a la T y HR del escenario. h_m se estima con una correlación de Sherwood (Churchill–Bernstein) y se convierte a base M.

**Indicador:** t_25, el primer instante en que la humedad media del leño baja de 0,25 kg/kg.

**Supuestos:** 
- Leño cilíndrico, homogéneo, sin corteza; volumen y densidad seca constantes (sin contracción ni grietas)
- Simetría angular y respecto del plano medio
- Humedad inicial uniforme
- Difusividad efectiva D constante e isótropa (igual en r y z, e independiente de M)
- T y HR del aire constantes en cada escenario; se omite el balance de energía
- Leño protegido de la lluvia y sin radiación solar

## 3 Esquema del sistema

![](Fotos/esquema_sistema.png)

**Izquierda:** Las flechas azules son el agua que sale por todo el leño, y la zona verde es la parte que se simula en el modelo.

**Derecha:** Ecuación gobernante, la condición inicial y las cuatro condiciones de borde. Las fronteras azules intercambian agua con el aire y las grises son los ejes de simetría.

## 4 Metodo numérico

El método numérico utilizado es de diferencias finitas con FTCS [9] y será especificado cada paso en esta sección. Se eligió porque es un método explícito que avanza en el tiempo sin resolver sistemas de ecuaciones, y su error es de segundo orden en el espacio y primer orden en el tiempo, ideal para este problema 2D transiente. 

**Resumen del solver:**
1. Se crea una grilla y se impone M = M_0 en todos los nodos
2. En cada paso de tiempo se calculan los nodos interiores con FTCS (4.2)
3. Se corrigen los bordes con las CB discretizadas (4.3)
4. Se calcula la humedad media M_med y el flujo de agua (4.5)
5. Cuando M_med baja de 0,25 se interpola linealmente entre los dos últimos pasos para obtener t_25 y el campo M en ese instante

### 4.1 Grilla

Se realizará una grilla con los ejes z y r para realizar los calculos necesarios.

Tendremos r = np.linspace(0, R, Nr) y z = np.linspace(0, L/2, Nz), con Δr = R/(N_r-1) y Δz = (L/2)/(N_z-1). 

En este caso la humedad se guarda en una matriz M[i,j] (i=r y j=z) que se usará para todas las ecuaciones siguientes.

### 4.2 Nodos interiores (FTCS)

El cálculo de los nodos interiores se realizará con FTCS y será valido para 1 ≤ i ≤ N_r - 2 y 1 ≤ j ≤ N_z - 2, diferencias centradas en el espacio y hacia adelante en el tiempo, con el superíndice n para el tiempo:

![](Fotos/Nodos_Interiores.png)

### 4.3 Condiciones de borde

Luego de cada paso por un nodo interior se va a tener que corregir con diferencias de segundo orden ya que la FTCS solo se aplica en nodos interiores, así asegurando que en cada instante se cumplan todas las condiciones de borde.

| CB | Discretización | Despejando |
|---|---|---|
| CB1 | (−3M₀,ⱼ + 4M₁,ⱼ − M₂,ⱼ)/(2Δr) = 0 |  M₀,ⱼ = (4M₁,ⱼ − M₂,ⱼ) / 3 |
| CB2| −D(3Mₙ,ⱼ − 4Mₙ₋₁,ⱼ + Mₙ₋₂,ⱼ)/(2Δr) = hₘ(Mₙ,ⱼ − M_eq) | Mₙ,ⱼ = (4Mₙ₋₁,ⱼ − Mₙ₋₂,ⱼ + βᵣM_eq)/(3 + βᵣ) |
| CB3| D(−3Mᵢ,₀ + 4Mᵢ,₁ − Mᵢ,₂)/(2Δz) = hₘ(Mᵢ,₀ − M_eq) | Mᵢ,₀ = (4Mᵢ,₁ − Mᵢ,₂ + β_zM_eq)/(3 + β_z) |
| CB4 | (3Mᵢ,ₙ − 4Mᵢ,ₙ₋₁ + Mᵢ,ₙ₋₂)/(2Δz) = 0 | Mᵢ,ₙ = (4Mᵢ,ₙ₋₁ − Mᵢ,ₙ₋₂)/3 |

Ocupando para simplicar los términos βᵣ = 2Δrhₘ / D y β_z = 2Δzhₘ / D

### 4.4 Estabilidad

Para que nuestro FTCS 2-D sea estable deberá cumplir que su numero de fourier cumplir ciertas condiciones en ambas celdas (z y r), despejando la ecuación se obtiene Δt_max. Pero se usará como parámetro Δt = 0,9 * Δt_max ya que si se supera este borde de  Δt_max se llegará a una inestabilidad dando resultados exponencialmente imprecisos y altos. Como el criterio no considera los posibles cambias que pueden generar las condiciones de borde de convección ni el termino cilindrico que tiene una derivada simple en la ecuación gobernante es mejor usar este pequeño margen. 

Para el leño de 15 cm que se usará para cumplir tendremos Δt = 306 s.

![](Fotos/Estabilidad.png)

### 4.5 Humedad media y t_25

La humedad media se calcula con la regla trapezoidal, ponderando por r:

![](Fotos/Humedad_Media.png)

Se puede apreciar que el pocentaje de humedad varía mucho en todo el cuerpo del leño

## 5 Independencia de grilla y validación

### 5.1 Independencia de grilla

Para probar la independencia de la grilla y su validación se utilizará el caso de enero con un diámetro d = 15cm.
Se compara el t_25 de cada grilla y su cambio relativo de uno con otro, verificando la disminución y parentesco entre las grillas mientras se van haciendo cada vez mas finas

| Nodos N_r y N_z | Δt [s] | t_25 [dias] | Cambio relativo |
|---|---|---|---|
| 13 × 19 | 4891 | 6,3586 | – |
| 25 × 37 | 1223 | 6,4101 | 0,805 % |
| 49 × 73 | 306 | 6,4231 | 0,201 % |
| 97 × 145 | 76 | 6,4263 | 0,050 % |

![](Fotos/grilla.png)

Analizando los resultados va a convenir utilizar la grilla de 49 x 73 (Δr = 1,56mm y Δz = 2,08mm) para todos los análisis de resultados. Ya que la diferencia de resultados entre esta grilla y la próxima es solamente de un 0,05% pero estaríamos mas que duplicando su tiempo de proceso.

### 5.2 Validación analítica de resultados

Al sellar las caras del leño este se comportará como un cilindro infinito ya que no habrá convección por sus caras, ejemplo el cual tiene una solución analítica con la serie de Bessel [10]. La humedad media en el caso de nuestra solución analítica será:

![](Fotos/ecu_validacion.png)

Con parámetros de Biot de masa (Bi = h_m·R/D), número de Fourier (Fo = D·t/R²) y las raíces λ_n de λ·J₁(λ) = Bi·J₀(λ), siendo J₀ y J₁ funciones dentro de esta solución analitica de Bessel.

![](Fotos/validacion.png)

Analizando los puntos de la solución analítica y la soluión numérica podemos verificar que nuestro solver esta extremadamente cerca, dandole una buena validación al modelo numerico.

### 5.3 Balance de agua

Este balance se utiliza para verificar que la perdida de agua del leño sea igual a el flujo que sale por el manto y caras del leño:

![](Fotos/ecu_agua.png)

La masa del agua se calcula con m_agua = ρ_s·V·M_med y Q_agua se calcula con la función flujo_agua (Funcion dentro de codigo Funciones_secado). 

![](Fotos/balance.png)

**Izquierda:** Flujo de agua que sale del leño 

**Derecha:** Agua perdida y flujo integrado en tiempo

El leño de 15 cm tiene 3,27 kg de agua al inicio y debe perder 2,59 kg para llegar al 25 %. En t_25 la diferencia entre el agua perdida y el flujo integrado es de 1,12 % con la grilla de 49 × 73 y baja a 0,42 % con la de 97 × 145.

## 6 Ejecución del código

Para correr el programa se necesitará pyton 3.10 o superior con las librarias de numpy, matplotlib y scipy (Versiones que estan en Requisitos.txt).

**Pasos para ejecutar:**
- Descargar el zip del repositorio en github
- Abrir Main.ipynb, Funciones_secado.py y Graficos.py en una misma carpeta de jupyter y en Main.ipynb ejecutar código (**Kernel → Restart Kernel and Run All Cells**), las figuras conseguidas se van a guardar autoamticamente en una carpeta aparte llamada Fotos/
 
**Orden del notebook:** parámetros → M_eq y h_m → independencia de grilla → validación analítica → resultados (4 casos) → balance de agua
 
**Archivos y sus funciones:**
 
| Archivo | Función | Qué hace |
|---|---|---|
| Funciones_secado.py | humedad_equilibrio | M_eq con la isoterma de Hailwood–Horrobin |
| | h_masa_efectivo | h_m con Churchill–Bernstein |
| | condiciones_borde | Aplica CB1 a CB4 con diferencias de segundo orden |
| | flujo_agua y integral_acumulada | Flujo de agua por la superficie y su integral en el tiempo |
| | resolver | Solver numérico de FTCS 2-D, entrega M_med(t), t_25, M_max25, m_agua y Q_agua |
| | analitica_radial | Solución analítica del cilindro infinito para validación |
| Graficos.py | graficar_curvas, graficar_perfil, graficar_grilla, graficar_validacion, graficar_balance | Generan las figuras de carpeta Fotos/ |
| Main.ipynb | – | Define los parámetros y ejecuta todos los casos |

## 7.Resultados

Utilizando la grilla de 49 × 73 nodos, Δt = 0,9*Δt_max y 30 días simulados.

| Mes | d [cm] | Sh | h_m [m/s] | t_25 [dias] |
|---|---|---|---|---|
| Enero | 15 | 82,35 | 3,42*10⁻⁶ | 6,42 |
| Enero | 10 | 65,14 | 4,06*10⁻⁶ | 3,11 |
| Julio | 15 | 57,36 | 3,99*10⁻⁷ | 11,32 |
| Julio | 10 | 45,83 | 4,78*10⁻⁷ | 5,64 |

![](Fotos/curvas.png)

Por el otro lado tenemos el perfil de la humedad por el leño

![](Fotos/perfil.png)

Viendo este perfil se aprecia que mientras mas lejos estamos del centro del leño, menos humedad tendremos y por el centro tendremos mayores porcentajes de humedad los cuales no son tan buenos. Podremospodremos tener humedad promedio bajo el 25% pero podria ser mas efectiva,

## 8 Parámetros

| Variable | Significado | Valor base | Unidad | Fuente |
|---|---|---|---|---|
| M | Contenido de humedad | – | kg/kg | – |
| M_med | Humedad media del leño | – | kg/kg | – |
| M_max25 | Humedad máxima en el leño en t_25 | – | kg/kg | – |
| M_0 | Humedad inicial | 1,20 | kg/kg | [5] |
| M_eq | Humedad de equilibrio con el aire | 0,0919 (enero) y 0,1753 (julio) | kg/kg | [8] |
| t_25 | Tiempo para llegar a M_med = 0,25 | – | dias | - |
| R | Radio del leño | 0,075 y 0,050 | m | supuesto |
| d | Diámetro del leño | 0,15 y 0,10 | m | supuesto |
| L | Largo del leño | 0,30 | m | supuesto |
| rho_s | Densidad básica | 514 | kg/m³ | [5] |
| D | Difusividad efectiva de humedad | 2,30·10⁻⁹ | m²/s | [6] |
| h_m | Coeficiente de transferencia de masa | - | m/s | [10], [12] |
| m_agua | Masa de agua en el leño | – | kg | – |
| Q_agua | Flujo de agua que sale del leño | – | kg/s | – |
| T | Temperatura del aire | 22,2 (enero) y 8,2 (julio) | °C | [7] |
| HR | Humedad relativa del aire | 0,50 (enero) y 0,83 (julio) | – | [7] |
| u | Velocidad del viento | 2,4837 (enero) y 1,3221 (julio) | m/s | [14] |
| D_AB | Difusividad del vapor de agua en aire | 2,614·10⁻⁵ | m²/s | [13] |
| nu | Viscosidad cinemática del aire | 1,525·10⁻⁵ | m²/s | [13] |
| dt | Paso de tiempo | - | s | - |

## 9 Declaración de uso de IA

Se utilizó la ayuda de Claude (Anthropic) para apoyar en la escritura y corrección del código en jupyter y python generar las fotos estructurada y ordenar parte del README para facilitar la comprensión del modelo por parte del lector.

## 10 Referencias
[1] Ministerio del Medio Ambiente, "Decreto Supremo N.º 49/2015. Plan de Descontaminación Atmosférica para las comunas de Talca y Maule," Biblioteca del Congreso Nacional de Chile, 2016.

[2] Ministerio del Medio Ambiente, factores de emisión de MP2,5 de calefactores a leña según humedad del combustible, 2023.

[3] Ministerio de Energía de Chile, "Preguntas frecuentes sobre la Ley de Biocombustibles Sólidos," s. f.

[4] W. P. da Silva, C. M. D. P. S. e Silva, A. F. Rodrigues y R. M. F. de Figueirêdo, "One-dimensional numerical solution of the diffusion equation to describe wood drying: comparison with two- and three-dimensional solutions," *Journal of Wood Science*, vol. 61, pp. 364–371, 2015, doi: 10.1007/s10086-015-1479-6.

[5] H. E. Bown y J.-P. Lasserre, "An air-drying model for piled logs of *Eucalyptus globulus* and *Eucalyptus nitens* in Chile," *New Zealand Journal of Forestry Science*, vol. 45, art. 17, 2015, doi: 10.1186/s40490-015-0047-6.

[6] M. Amer, B. Kabouchi, S. El Alami, B. Azize, M. Rahouti, A. Famiri y A. Fidah, "Water sorption/desorption kinetics and convective drying of *Eucalyptus globulus* wood," *Journal of the Korean Wood Science and Technology*, vol. 47, no. 5, pp. 557–566, 2019, doi: 10.5658/WOOD.2019.47.5.557.

[7] Climate-Data.org, "Clima de Talca," s. f.

[8] W. Simpson y A. TenWolde, "Physical properties and moisture relations of wood," en *Wood Handbook: Wood as an Engineering Material*, cap. 3, USDA Forest Service, Forest Products Laboratory, FPL-GTR-113, 1999.

[9] Pontificia Universidad Católica de Chile, "Formulario IIQ2003," material del curso, s. f.

[10] F. P. Incropera, D. P. DeWitt, T. L. Bergman y A. S. Lavine, *Fundamentals of Heat and Mass Transfer*, 6.ª ed. Hoboken, NJ: Wiley, 2007, cap. 5.

[11] F. M. Pozo Parot, C. M. Undurraga Errázuriz y A. K. Stronach Taverne, "Proyecto semestral, Entrega 1," IIQ2003, Pontificia Universidad Católica de Chile, 2026.

[12] S. W. Churchill y M. Bernstein, "A correlating equation for forced convection from gases and liquids to a circular cylinder in crossflow," *Journal of Heat Transfer*, vol. 99, no. 2, pp. 300–306, 1977, doi: 10.1115/1.3450685.

[13] *Properties of Air: A Manual for Use in Biophysical Ecology*, 5.ª ed., tabla 5.

[14] Dirección Meteorológica de Chile, "Anuario meteorológico 2025," estación Panguilemo, p. 134.

[15] K. Yuniarti, G. Brodie, B. Ozarska, G. Harris y G. Waugh, "A mathematical model for moisture movement during continuous and intermittent drying of *Eucalyptus saligna*," *European Journal of Wood and Wood Products*, 2018.
