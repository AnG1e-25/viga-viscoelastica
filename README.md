# Viga viscoelástica de CFRP: Euler-Bernoulli con modelo de Kelvin-Voigt

Respuesta dinámica transitoria de una viga de polímero reforzado con fibra de carbono (CFRP) bajo excitación armónica.
Proyecto de Dinámica de Medios Deformables, Facultad de Ciencias, UNAM.

Angélica Joselin Cerqueda Mendoza · Iker Emmanuel Chávez Zúñiga

**Laboratorio virtual (CFRP):** https://ang1e-25.github.io/viga-viscoelastica/
**Versión anterior (PMMA, propuesta inicial):** https://ang1e-25.github.io/viga-viscoelastica/version_pmma/

## Contenido

| Archivo | Qué es |
|---|---|
| `index.html` | Laboratorio virtual interactivo con CFRP (JavaScript, sin dependencias). Es la página publicada. |
| `version_pmma/index.html` | Laboratorio con PMMA, la propuesta inicial del proyecto. |
| `python/solver_modal.py` | Solver modal: frecuencias naturales, coordenadas modales complejas, FRF, respuesta temporal con `solve_ivp` (RK45), envolvente del transitorio y lazo de histéresis. |
| `python/simbolico.py` | Derivación simbólica con SymPy de los modos φₙ = sin(nπx/L), ωₙ y la ortogonalidad. |
| `python/interfaz_app.py` | Interfaz de Streamlit con sliders y generador del reporte HTML con Plotly. |
| `python/prueba_app.py` | Prueba automática de la interfaz de Streamlit (sin navegador). |
| `resultados/reporte_viga.html` | Reporte interactivo con los resultados 9.1 a 9.5 para CFRP. |
| `resultados/salida_simulacion.txt` | Resumen numérico e interpretación de la corrida de referencia (CFRP). |
| `resultados/pmma/` | Reporte y resumen de la corrida anterior con PMMA. |

## Modelo

ρA ∂²w/∂t² + EI ∂⁴w/∂x⁴ + ηI ∂⁵w/∂x⁴∂t = P₀ sin(Ωt) δ(x − L/2)

Viga simplemente apoyada, reposo inicial. La expansión modal w = Σ φₙ(x) qₙ(t) desacopla la EDP en

q̈ₙ + 2γₙ q̇ₙ + ωₙ² qₙ = Fₙ sin(Ωt),  ωₙ = (nπ/L)² √(EI/ρA),  γₙ = ηωₙ²/(2E).

El laboratorio web usa la solución cerrada de cada EDO modal (la que da la transformada de Laplace).
La versión en Python integra las mismas EDO con RK45; ambas dan los mismos resultados.

**Hipótesis sobre el material:** el CFRP es un compuesto anisótropo. Aquí se trata como un material homogéneo
con su módulo longitudinal efectivo (dirección de las fibras), de acuerdo con la hipótesis de homogeneidad del modelo.
E, ρ y η son valores de referencia para explorar el modelo, no datos experimentales.

## Resultados de referencia (CFRP)

L = 1 m, b = 0.05 m, h = 0.01 m, E = 70 GPa, ρ = 1600 kg/m³, η = 2 MPa·s, P₀ = 1 N en L/2, 10 modos.

| Magnitud | CFRP | PMMA (versión anterior) |
|---|---|---|
| f₁ | 29.99 Hz (ω₁ = 188.45 rad/s) | 7.23 Hz |
| tan δ en f₁ | 0.0054 | 0.0303 |
| ζ₁ | 0.0027 | 0.0151 |
| Flecha estática PL³/48EI | 0.0714 mm | 1.667 mm |
| Pico de resonancia en L/2 | 13.07 mm (183 × estática) | 54.24 mm (32.6 × estática) |
| Extinción del transitorio (2 %) | 7.71 s | 5.69 s |
| ε₀ en la fibra superior | 6.45 × 10⁻⁴ | 2.68 × 10⁻³ |
| Energía disipada por ciclo ΔW | 492.9 J/m³ | 2045 J/m³ |

La atenuación del pico respecto al caso elástico (96.29 % para CFRP) se calcula con un amortiguamiento numérico
ζ = 10⁻⁴ en el caso η = 0, porque sin él el pico elástico es infinito. El porcentaje depende de ese valor.

## Cómo ejecutar la parte en Python

```bash
pip install -r requirements.txt
cd python
python interfaz_app.py              # imprime resultados y genera reporte_viga.html
streamlit run interfaz_app.py       # interfaz con sliders en http://localhost:8501
```

Para repetir el caso PMMA, cambia en `solver_modal.py` los valores de `Viga` a E = 3.0e9 y rho = 1180.
