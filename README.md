# Viga viscoelástica de Euler-Bernoulli con modelo de Kelvin-Voigt

Respuesta dinámica transitoria de una viga viscoelástica bajo excitación armónica.
Proyecto de Dinámica de Medios Deformables, Facultad de Ciencias, UNAM.

Angélica Joselin Cerqueda Mendoza · Iker Emmanuel Chávez Zúñiga

**Laboratorio virtual en línea:** https://ang1e-25.github.io/viga-viscoelastica/

## Contenido

| Archivo | Qué es |
|---|---|
| `index.html` | Laboratorio virtual interactivo (JavaScript, sin dependencias). Es la página publicada. |
| `python/solver_modal.py` | Solver modal: frecuencias naturales, coordenadas modales complejas, FRF, respuesta temporal con `solve_ivp` (RK45), envolvente del transitorio y lazo de histéresis. |
| `python/simbolico.py` | Derivación simbólica con SymPy de los modos φₙ = sin(nπx/L), ωₙ y la ortogonalidad. |
| `python/interfaz_app.py` | Interfaz de Streamlit con sliders y generador del reporte HTML con Plotly. |
| `python/prueba_app.py` | Prueba automática de la interfaz de Streamlit (sin navegador). |
| `resultados/reporte_viga.html` | Reporte interactivo con los resultados 9.1 a 9.5 para PMMA. |
| `resultados/salida_simulacion.txt` | Resumen numérico e interpretación de la corrida de referencia. |

## Modelo

ρA ∂²w/∂t² + EI ∂⁴w/∂x⁴ + ηI ∂⁵w/∂x⁴∂t = P₀ sin(Ωt) δ(x − L/2)

Viga simplemente apoyada, reposo inicial. La expansión modal w = Σ φₙ(x) qₙ(t) desacopla la EDP en

q̈ₙ + 2γₙ q̇ₙ + ωₙ² qₙ = Fₙ sin(Ωt),  ωₙ = (nπ/L)² √(EI/ρA),  γₙ = ηωₙ²/(2E).

El laboratorio web usa la solución cerrada de cada EDO modal (la que da la transformada de Laplace).
La versión en Python integra las mismas EDO con RK45; ambas dan los mismos resultados.

## Resultados de referencia (PMMA)

L = 1 m, b = 0.05 m, h = 0.01 m, E = 3 GPa, ρ = 1180 kg/m³, η = 2 MPa·s, P₀ = 1 N, 10 modos.

| Magnitud | Valor |
|---|---|
| f₁ | 7.230 Hz (ω₁ = 45.43 rad/s) |
| tan δ en f₁ | 0.0303 |
| ζ₁ | 0.0151 |
| Pico de resonancia en L/2 | 54.24 mm |
| Extinción del transitorio (2 %) | 5.69 s |
| Energía disipada por ciclo ΔW | 2045 J/m³ |

La atenuación del pico respecto al caso elástico (99.34 %) se calcula con un amortiguamiento numérico
ζ = 10⁻⁴ en el caso η = 0, porque sin él el pico elástico es infinito. El porcentaje depende de ese valor.

## Cómo ejecutar la parte en Python

```bash
pip install -r requirements.txt
cd python
python interfaz_app.py              # imprime resultados y genera reporte_viga.html
streamlit run interfaz_app.py       # interfaz con sliders en http://localhost:8501
```
