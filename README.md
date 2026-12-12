# Secado de leña de eucalipto en Talca: modelo 2D transiente

Proyecto semestral IIQ2003 – Fenómenos de Transporte (PUC Chile, 2026-2)

Integrantes: Francisca Pozo Parot, Cristina Undurraga Errázuriz, Alexander Stronach Taverne

## 1 Descripción de proyecto

La leña es una de las principales fuentes de calefacción residencial en el centro-sur de Chile, y aunque traiga problemas ambientales, es indispensable para vivir en estos lugares. En Talca (lugar el cual se va a realizar este analisis), la combustión residencial de leña es la principal fuente calor pero también de material particulado fino MP2,5 el cual es dañino y la calidad del aire. 

Cuando la leña está húmeda, parte de la energía se gasta en evaporar agua y la combustión es incompleta, perdiendo eficiencia en este combustible si queremos calentar nuestor entorno. Un calefactor de doble cámara emite el doble de MP2,5 con leña de 40 % de humedad que con leña de 25 % [2], es por eso que es tan importante utilizar madera seca para combustión. Por eso la NCh 2907 y el Ministerio de Energía definen como leña seca la que tiene 25 % de humedad o menos [3].

**Problema:** El secado natural depende del clima y del tamaño de la leña, y si no se planifica, la leña llega húmeda al invierno, dañando la eficiencia del combustible y la calidad de aire del sector.

**Objetivo:** Calcular el tiempo que tarda un leño de eucalipto en alcanzar 25 % de humedad media (t25) en las condiciones de enero y julio de Talca, para diámetros de 15 y 10 cm, e identificar si quedan zonas húmedas en su interior.

## 2 Sistema físico y modelo

Se modelará un trozo de laño como un cilindro de radio `R` y largo `L`, con humedad inicial uniforme `M0`, expuesto a aire con temperatura y humedad relativa constantes. El agua difunde hacia la superficie (lateral y extremos) y se pierde al aire.

Se simula un cuarto del corte axial (0 ≤ r ≤ R, 0 ≤ z ≤ L/2).

**Ecuación**:

∂M/∂t = D_ef · (∂²M/∂r² + (1/r) ∂M/∂r + ∂²M/∂z²)

**Condiciones:**

| Posición | Condición |
|---|---|
| t = 0 | M = M_0 |
| r = 0 | ∂M/∂r = 0 |
| z = L/2 | ∂M/∂z = 0 |
| r = R | −D_ef ∂M/∂r = h_m (M_sup − M_eq) |
| z = 0 | D_ef ∂M/∂z = h_m (M_sup − M_eq) |

`M(r,z,t)` es contenido de humedad en base seca [kg agua / kg madera seca]. `M_eq` sale de la isoterma de Hailwood–Horrobin (coeficientes de Simpson, 1973) a la T y HR del escenario. `h_m` se estima con una correlación de Sherwood (Churchill–Bernstein) y se convierte a base `M`.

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

**Izquierda:** Las flechas azules son el agua que sale por todo el leño, y la zona verde es el cuarto que se simula en el modelo.

**Derecha:** Ecuación gobernante, la condición inicial y las cuatro condiciones de borde. Las fronteras azules intercambian agua con el aire y las grises son los ejes simetría.

## 4 Metodo numerico

## 5 Independencia de grilla y validación

## 6 Ejecución del codigo

## 7.Resultados

## 8 Parámetros

| Parámetro | Símbolo | Valor | Unidad | Fuente |
|---|---|---|---|---|
| Radio | R | 0,075 y 0,050 | m | Supuestos |
| Largo | L | 0,30 | m | Supuestos |
| Densidad básica | ρ_s | 514 | kg/m3 | [5] |
| Humedad inicial | M_0 | 1,20 | kg/kg  | [5] |
| Difusividad efectiva | D | 2,30·10⁻⁹ | m²/s | [6], desorción radial |
| Humedad objetivo | – | 0,25 | kg/kg b.s. | [3] |
| T y HR, enero | T, HR | 22,2; 50 % | °C; – | [7] |
| T y HR, julio | T, HR | 8,2; 83 % | °C; – | [7] |
| Viento, enero / julio | u | 2,4837 / 1,3221 | m/s | [14] |
| Difusividad vapor–aire | D_AB | 2,614·10⁻⁵ | m²/s | [13] |
| Viscosidad cinemática del aire | nu | 1,525·10⁻⁵ | m²/s | [13] |
| Malla | Nr × Nz | 24 × 36 | – | -  |
| Paso de tiempo | Δt | 0,0625 | d | - |

## 9 Declaración de uso de IA

Se utilizó la ayuda de Claude (Anthropic) para apoyar en la escritura y corrección del código en jupyter, generar el esquema del sistema, generar las fotos del esquema del sistema y ordenar parte del README.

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
