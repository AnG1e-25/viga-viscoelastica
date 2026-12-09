"""Prueba sin navegador: ejecuta la app de Streamlit y reporta errores."""
from streamlit.testing.v1 import AppTest

at = AppTest.from_file("interfaz_app.py", default_timeout=180).run()
print("excepciones:", [e.value for e in at.exception] or "ninguna")
print("metricas:", len(at.metric), "| sliders:", len(at.slider), "| tabs:", len(at.tabs))
for m in at.metric[:4]:
    print("  ", m.label, "=", m.value)
# mover un slider (eta) y re-ejecutar
at.slider[5].set_value(8.0).run()
print("tras eta=8 MPa*s -> excepciones:", [e.value for e in at.exception] or "ninguna")
for m in at.metric:
    if "Atenuación" in m.label or "ζ" in m.label:
        print("  ", m.label, "=", m.value)
