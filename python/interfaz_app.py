"""Interfaz interactiva: viga viscoelástica Euler-Bernoulli / Kelvin-Voigt (Puntos 8, 9 y 10).

Uso:
    streamlit run interfaz_app.py      -> GUI con sliders (requiere streamlit)
    python interfaz_app.py             -> corre la simulación con valores PMMA y guarda
                                          reporte_viga.html (Plotly interactivo) + resumen en consola
"""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

import solver_modal as sm

OMEGA_MAX = 300.0   # rad/s, rango FRF (Resultado 9.1)


# ===================================================================== cálculo
def simular(v: sm.Viga, N: int = 10, f_ext: float | None = None, t_final: float = 0.5,
            zeta_piso: float = 1e-4) -> dict:
    """Ejecuta todos los resultados 9.1 a 9.5 y devuelve un dict con datos y KPIs."""
    wn = sm.frecuencias_naturales(v, N)
    w1, f1 = wn[0], wn[0] / (2 * np.pi)
    f_ext = f1 if f_ext is None else f_ext
    x_mid = v.L / 2

    # 9.1 FRF elástico (eta = 0, con piso numérico) vs viscoelástico
    v_el = replace(v, eta=0.0)
    om_pk_ve, W_pk_ve, om, W_ve = sm.pico_resonancia(v, x_mid, N, OMEGA_MAX)
    om_pk_el, W_pk_el, _, _ = sm.pico_resonancia(v_el, x_mid, N, OMEGA_MAX, zeta_piso=zeta_piso)
    W_el = np.abs(sm.frf(v_el, om, x_mid, N, zeta_piso))
    aten = sm.atenuacion_pico(W_pk_el, W_pk_ve)
    fase_ve = np.angle(sm.frf(v, om, x_mid, N), deg=True)

    # 9.2 historial temporal con excitación en f1
    t, q = sm.resolver_tiempo(v, w1, N, t_final)
    w_mid = sm.respuesta_espacial(v, q, np.array([x_mid]))[0]
    q_ss = np.array([sm.estacionaria_modo(v, w1, k, t)[0] for k in range(1, N + 1)])
    w_ss = sm.respuesta_espacial(v, q_ss, np.array([x_mid]))[0]
    env, g1, _ = sm.envolvente_transitoria(v, w1, t)
    t_ext = sm.tiempo_extincion(g1)

    # 9.3 modos y deformada w(x,t)
    x = np.linspace(0, v.L, 121)
    phi = sm.forma_modal(x, v.L, N)
    w_xt = sm.respuesta_espacial(v, q, x)

    # 9.4 histéresis a f_ext
    lazo = sm.lazo_histeresis(v, 2 * np.pi * f_ext, N)

    res = dict(v=v, N=N, wn=wn, f1=f1, w1=w1, f_ext=f_ext, om=om, W_ve=W_ve, W_el=W_el,
               fase_ve=fase_ve, om_pk_ve=om_pk_ve, W_pk_ve=W_pk_ve, om_pk_el=om_pk_el,
               W_pk_el=W_pk_el, aten=aten, t=t, w_mid=w_mid, w_tr=w_mid - w_ss, env=env,
               g1=g1, zeta1=g1 / w1, t_ext=t_ext, x=x, phi=phi, w_xt=w_xt, lazo=lazo,
               zeta_piso=zeta_piso)
    res.update(interpretar(res))
    return res


# ======================================================= 9.5 interpretación
def _clase_material(tan_d: float) -> str:
    if tan_d < 0.01:
        return ("disipación muy baja (comportamiento casi elástico, típico de compuestos de fibra de carbono: "
                "las fibras aportan la rigidez y la disipación proviene sobre todo de la matriz epóxica)")
    if tan_d < 0.05:
        return "disipación baja a moderada (típica de polímeros y de compuestos con alto contenido de matriz)"
    if tan_d < 0.3:
        return "disipación alta (polímero fuertemente viscoelástico)"
    return "disipación muy alta (material tipo amortiguador)"


def interpretar(r: dict) -> dict:
    v = r["v"]
    tan_f1 = r["w1"] * v.eta / v.E
    lz = r["lazo"]
    corr = (r["om_pk_ve"] - r["w1"]) / r["w1"] * 100
    kpis = {
        "f₁ [Hz]": f"{r['f1']:.3f}",
        "ω₁ [rad/s]": f"{r['w1']:.2f}",
        "tan δ en f₁": f"{tan_f1:.4f}",
        "ζ₁": f"{r['zeta1']:.4f}",
        "|W| máx. viscoelástico [mm]": f"{r['W_pk_ve'] * 1e3:.4g}",
        "|W| máx. elástico [mm]": f"{r['W_pk_el'] * 1e3:.4g}",
        "Atenuación del pico [%]": f"{r['aten']:.2f}",
        "t extinción transitorio (2 %) [s]": f"{r['t_ext']:.3g}",
        "ε₀ fibra superior": f"{lz['eps0']:.3e}",
        "ΔW por ciclo [J/m³]": f"{lz['dW']:.4g}",
    }
    texto = (
        f"La frecuencia fundamental es f₁ = {r['f1']:.2f} Hz (ω₁ = {r['w1']:.2f} rad/s). "
        f"En f₁ el factor de pérdida de Kelvin-Voigt vale tan δ = ωη/E = {tan_f1:.4f}, "
        f"lo que corresponde a {_clase_material(tan_f1)}. "
        f"El pico de resonancia viscoelástico en x = L/2 es {r['W_pk_ve'] * 1e3:.4g} mm; el elástico "
        f"(η = 0, con ζ numérico = {r['zeta_piso']:.0e} para que sea finito) es {r['W_pk_el'] * 1e3:.4g} mm. "
        f"La viscosidad atenúa el pico un {r['aten']:.2f} % y desplaza su frecuencia {corr:+.3f} % respecto a ω₁. "
        f"El transitorio del modo 1 decae como e^(-γ₁t) con γ₁ = {r['g1']:.3f} 1/s y cae al 2 % en "
        f"t ≈ {r['t_ext']:.3g} s. A f_ext = {r['f_ext']:.2f} Hz (tan δ = {lz['tan_delta']:.4f}) la fibra "
        f"superior disipa ΔW = π E ε₀² tan δ = {lz['dW']:.4g} J/m³ por ciclo "
        f"(área numérica del lazo: {lz['dW_num']:.4g} J/m³)."
    )
    z = r["zeta1"]
    if z < 0.01:
        diag = "Amortiguamiento interno débil: resonancia aguda y transitorio que persiste muchos ciclos."
    elif z < 0.1:
        diag = "Amortiguamiento moderado: el pico baja de forma apreciable y el transitorio se extingue en decenas de ciclos."
    else:
        diag = "Amortiguamiento fuerte: el pico casi desaparece y el modo se acerca a la respuesta sobreamortiguada."
    return dict(kpis=kpis, texto=texto, diagnostico="Diagnóstico: " + diag)


# ===================================================================== figuras
def fig_frf(r: dict) -> go.Figure:
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[0.7, 0.3],
                        subplot_titles=("|W(L/2, ω)|", "Fase viscoelástica"))
    fig.add_scatter(x=r["om"], y=r["W_el"], name="Elástico (η = 0)", line=dict(dash="dash"), row=1, col=1)
    fig.add_scatter(x=r["om"], y=r["W_ve"], name="Kelvin-Voigt", row=1, col=1)
    fig.add_scatter(x=r["om"], y=r["fase_ve"], name="Fase KV", showlegend=False, row=2, col=1)
    for w in r["wn"][r["wn"] <= OMEGA_MAX]:
        fig.add_vline(x=w, line=dict(color="gray", dash="dot"))
    fig.update_yaxes(type="log", title_text="|W| [m]", row=1, col=1)
    fig.update_yaxes(title_text="fase [°]", row=2, col=1)
    fig.update_xaxes(title_text="ω [rad/s]", range=[0, OMEGA_MAX], row=2, col=1)
    fig.update_layout(title=f"9.1 FRF. Atenuación del pico: {r['aten']:.2f} %", height=550)
    return fig


def fig_tiempo(r: dict) -> go.Figure:
    t = r["t"] * 1e0
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True,
                        subplot_titles=("w(L/2, t) total (excitación en f₁)",
                                        "Componente transitoria y envolvente e^(-γ₁t)"))
    fig.add_scatter(x=t, y=r["w_mid"] * 1e3, name="w(L/2,t)", row=1, col=1)
    fig.add_scatter(x=t, y=r["w_tr"] * 1e3, name="transitorio", row=2, col=1)
    fig.add_scatter(x=t, y=r["env"] * 1e3, name="+e^(-γ₁t)", line=dict(color="red", dash="dash"), row=2, col=1)
    fig.add_scatter(x=t, y=-r["env"] * 1e3, name="-e^(-γ₁t)", line=dict(color="red", dash="dash"),
                    showlegend=False, row=2, col=1)
    if r["t_ext"] <= t[-1]:
        fig.add_vline(x=r["t_ext"], line=dict(color="black", dash="dot"))
    fig.update_yaxes(title_text="w [mm]")
    fig.update_xaxes(title_text="t [s]", row=2, col=1)
    fig.update_layout(height=550, title=(f"9.2 Respuesta temporal. γ₁ = {r['g1']:.3f} 1/s, "
                                         f"t extinción (2 %) = {r['t_ext']:.3g} s"))
    return fig


def fig_modos(r: dict, n_modos: int = 4) -> go.Figure:
    fig = go.Figure()
    for k in range(min(n_modos, r["N"])):
        fig.add_scatter(x=r["x"], y=r["phi"][k], name=f"φ{k + 1}, f = {r['wn'][k] / 2 / np.pi:.1f} Hz")
    fig.update_layout(title="9.3 Formas modales φₙ(x) = sin(nπx/L)", xaxis_title="x [m]",
                      yaxis_title="φₙ", height=420)
    return fig


def fig_animacion(r: dict, n_frames: int = 120) -> go.Figure:
    idx = np.linspace(0, len(r["t"]) - 1, n_frames).astype(int)
    x, W = r["x"], r["w_xt"] * 1e3
    lim = 1.1 * np.max(np.abs(W)) or 1.0
    frames = [go.Frame(data=[go.Scatter(x=x, y=W[:, i])], name=f"{r['t'][i]:.3f}") for i in idx]
    fig = go.Figure(data=[go.Scatter(x=x, y=W[:, 0], line=dict(width=4))], frames=frames)
    fig.update_layout(
        title="9.3 Deformada w(x, t)", xaxis_title="x [m]", yaxis_title="w [mm]",
        yaxis_range=[-lim, lim], height=450,
        updatemenus=[dict(type="buttons", x=0, y=1.15, direction="left", buttons=[
            dict(label="▶ Play", method="animate",
                 args=[None, dict(frame=dict(duration=40, redraw=False), fromcurrent=True)]),
            dict(label="⏸ Pausa", method="animate",
                 args=[[None], dict(frame=dict(duration=0, redraw=False), mode="immediate")])])],
        sliders=[dict(currentvalue=dict(prefix="t = ", suffix=" s"), steps=[
            dict(method="animate", label=f.name,
                 args=[[f.name], dict(mode="immediate", frame=dict(duration=0, redraw=False))])
            for f in frames])])
    return fig


def fig_superficie(r: dict) -> go.Figure:
    idx = np.linspace(0, len(r["t"]) - 1, 250).astype(int)
    fig = go.Figure(go.Surface(x=r["t"][idx], y=r["x"], z=r["w_xt"][:, idx] * 1e3, colorscale="RdBu"))
    fig.update_layout(title="9.3 Superficie 3D w(x, t)", height=550,
                      scene=dict(xaxis_title="t [s]", yaxis_title="x [m]", zaxis_title="w [mm]"))
    return fig


def fig_histeresis(r: dict) -> go.Figure:
    lz, v = r["lazo"], r["v"]
    fig = go.Figure()
    fig.add_scatter(x=lz["eps"], y=lz["sigma"] / 1e6, name="Kelvin-Voigt", fill="toself")
    e = np.array([-lz["eps0"], lz["eps0"]])
    fig.add_scatter(x=e, y=v.E * e / 1e6, name="Elástico σ = Eε", line=dict(dash="dash"))
    fig.update_layout(title=(f"9.4 Lazo σ-ε (x = L/2, z = h/2, f = {r['f_ext']:.2f} Hz). "
                             f"ΔW = {lz['dW']:.4g} J/m³, tan δ = {lz['tan_delta']:.4f}"),
                      xaxis_title="ε", yaxis_title="σ [MPa]", height=450)
    return fig


def todas_las_figuras(r: dict) -> list[go.Figure]:
    return [fig_frf(r), fig_tiempo(r), fig_modos(r), fig_animacion(r), fig_superficie(r), fig_histeresis(r)]


# ================================================================== reporte HTML
def reporte_html(r: dict, ruta: Path) -> Path:
    filas = "".join(f"<tr><td>{k}</td><td><b>{val}</b></td></tr>" for k, val in r["kpis"].items())
    partes = [f.to_html(full_html=False, include_plotlyjs=(i == 0)) for i, f in enumerate(todas_las_figuras(r))]
    v = r["v"]
    html = f"""<html><head><meta charset="utf-8"><title>Viga viscoelástica</title></head>
<body style="font-family:sans-serif;max-width:1100px;margin:auto">
<h1>Viga viscoelástica de CFRP: Euler-Bernoulli / Kelvin-Voigt</h1>
<p>L = {v.L} m, b = {v.b} m, h = {v.h} m, E = {v.E:.3g} Pa, ρ = {v.rho} kg/m³, η = {v.eta:.3g} Pa·s,
P₀ = {v.P0} N, N = {r['N']} modos, f_ext = {r['f_ext']:.3f} Hz</p>
<h2>9.5 Interpretación física</h2><table border="1" cellpadding="4">{filas}</table>
<p>{r['texto']}</p><p><b>{r['diagnostico']}</b></p>
{''.join(partes)}</body></html>"""
    ruta.write_text(html, encoding="utf-8")
    return ruta


# ======================================================================= GUI
def app_streamlit():
    import streamlit as st
    import sympy as sp
    import simbolico

    st.set_page_config(page_title="Viga viscoelástica CFRP", layout="wide")
    st.title("Viga viscoelástica de CFRP: Euler-Bernoulli con Kelvin-Voigt")
    st.caption("Polímero reforzado con fibra de carbono, tratado como material homogéneo con su módulo "
               "longitudinal efectivo. E, ρ y η son valores de referencia, no datos experimentales.")
    s = st.sidebar
    s.header("Parámetros físicos")
    L = s.slider("L [m]", 0.2, 3.0, 1.0, 0.05)
    b = s.slider("b [m]", 0.01, 0.20, 0.05, 0.005)
    h = s.slider("h [m]", 0.002, 0.05, 0.01, 0.001)
    E = s.slider("E longitudinal [GPa]", 0.5, 150.0, 70.0, 0.5) * 1e9
    rho = s.slider("ρ [kg/m³]", 500.0, 3000.0, 1600.0, 10.0)
    eta = s.slider("η [MPa·s]", 0.0, 20.0, 2.0, 0.1) * 1e6
    P0 = s.slider("P₀ [N]", 0.1, 10.0, 1.0, 0.1)
    v = sm.Viga(L=L, b=b, h=h, E=E, rho=rho, eta=eta, P0=P0)
    f1 = sm.frecuencias_naturales(v, 1)[0] / (2 * np.pi)
    f_max = float(max(50.0, round(3 * f1, 1)))
    f_ext = s.slider("f_ext [Hz] (lazo σ-ε)", 0.1, f_max, float(min(round(f1, 2), f_max)), 0.05)
    s.header("Numérico")
    N = s.slider("N modos", 1, 30, 10)
    t_final = s.slider("t final [s]", 0.1, 5.0, 0.5, 0.1)
    zp = s.select_slider("ζ numérico caso elástico", [1e-5, 1e-4, 1e-3], 1e-4)

    r = simular(v, N, f_ext, t_final, zp)

    st.subheader("9.5 Interpretación física")
    cols = st.columns(5)
    for i, (k, val) in enumerate(r["kpis"].items()):
        cols[i % 5].metric(k, val)
    st.info(r["texto"])
    st.success(r["diagnostico"])

    t1, t2, t3, t4, t5 = st.tabs(["9.1 FRF", "9.2 Tiempo", "9.3 Modos / animación", "9.4 Histéresis",
                                  "SymPy"])
    with t1:
        st.plotly_chart(fig_frf(r), width="stretch")
    with t2:
        st.plotly_chart(fig_tiempo(r), width="stretch")
    with t3:
        st.plotly_chart(fig_modos(r), width="stretch")
        st.plotly_chart(fig_animacion(r), width="stretch")
        st.plotly_chart(fig_superficie(r), width="stretch")
    with t4:
        st.plotly_chart(fig_histeresis(r), width="stretch")
    with t5:
        m = simbolico.modos_y_frecuencias()
        o = simbolico.ortogonalidad()
        st.latex(r"\phi_n(x) = " + sp.latex(m["phi"]))
        st.latex(r"\omega_n = " + sp.latex(m["omega_n"]))
        st.write("Condiciones de frontera φ(0), φ(L), φ''(0), φ''(L):", [str(c) for c in m["condiciones_frontera"]])
        st.latex(r"\int_0^L \phi_n^2\,dx = " + sp.latex(o["diagonal_general"]))
        st.latex(r"G_{nm} = \int_0^L \phi_n\phi_m\,dx = " + sp.latex(o["gram"]))


def _en_streamlit() -> bool:
    try:
        from streamlit.runtime.scriptrunner import get_script_run_ctx
        return get_script_run_ctx() is not None
    except Exception:
        return False


if __name__ == "__main__":
    if _en_streamlit():
        app_streamlit()
    else:
        r = simular(sm.Viga(), N=10)
        for k, val in r["kpis"].items():
            print(f"{k:40s} {val}")
        print("\n" + r["texto"] + "\n" + r["diagnostico"])
        print("\nReporte:", reporte_html(r, Path(__file__).with_name("reporte_viga.html")))
