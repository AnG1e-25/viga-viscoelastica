"""Solver modal para una viga Euler-Bernoulli simplemente apoyada con Kelvin-Voigt.

Ecuación:  rho*A w_tt + eta*I w_xxxxt + E*I w_xxxx = P0 * delta(x - xf) * sin(Omega t)
Modos:     phi_n(x) = sin(n pi x / L),  masa modal M_n = rho*A*L/2
EDO modal: q'' + 2 gamma_n q' + w_n^2 q = (P0 phi_n(xf) / M_n) sin(Omega t)
           gamma_n = eta * w_n^2 / (2E)   (tasa de decaimiento),  zeta_n = gamma_n / w_n
Unidades SI. Todas las funciones son puras (sin estado global).
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class Viga:
    L: float = 1.0          # m
    b: float = 0.05         # m
    h: float = 0.01         # m
    E: float = 70.0e9       # Pa, CFRP (módulo longitudinal efectivo). PMMA: 3.0e9
    rho: float = 1600.0     # kg/m^3, CFRP. PMMA: 1180
    eta: float = 2.0e6      # Pa*s, viscosidad de Kelvin-Voigt (valor de referencia)
    P0: float = 1.0         # N, carga puntual armónica
    xf: float = 0.5         # fracción de L donde se aplica la carga

    @property
    def A(self) -> float:
        return self.b * self.h

    @property
    def I(self) -> float:
        return self.b * self.h**3 / 12.0

    @property
    def masa_modal(self) -> float:
        return self.rho * self.A * self.L / 2.0


# ----------------------------------------------------------------- modos
def frecuencias_naturales(v: Viga, N: int) -> np.ndarray:
    """omega_n = (n pi / L)^2 sqrt(EI / rho A)  [rad/s]."""
    n = np.arange(1, N + 1)
    return (n * np.pi / v.L) ** 2 * np.sqrt(v.E * v.I / (v.rho * v.A))


def tasas_decaimiento(v: Viga, N: int, zeta_piso: float = 0.0) -> np.ndarray:
    """gamma_n = eta w_n^2/(2E) (+ piso numérico zeta_piso*w_n para el caso elástico)."""
    w = frecuencias_naturales(v, N)
    return v.eta * w**2 / (2.0 * v.E) + zeta_piso * w


def forma_modal(x: np.ndarray, L: float, N: int) -> np.ndarray:
    """phi_n(x), forma (N, len(x))."""
    n = np.arange(1, N + 1)[:, None]
    return np.sin(n * np.pi * np.atleast_1d(x)[None, :] / L)


def curvatura_modal(x: np.ndarray, L: float, N: int) -> np.ndarray:
    """phi_n''(x) = -(n pi/L)^2 sin(n pi x/L)."""
    n = np.arange(1, N + 1)[:, None]
    return -((n * np.pi / L) ** 2) * np.sin(n * np.pi * np.atleast_1d(x)[None, :] / L)


def fuerza_modal(v: Viga, N: int) -> np.ndarray:
    """F_n / M_n con carga puntual P0 en xf*L."""
    return v.P0 * forma_modal(v.xf * v.L, v.L, N)[:, 0] / v.masa_modal


# ------------------------------------------------- coordenadas complejas
def coordenadas_modales(v: Viga, omega: np.ndarray, N: int, zeta_piso: float = 0.0) -> np.ndarray:
    """q_n(Omega) complejas (estado estacionario, convención sin(Omega t) = Im e^{i Omega t}).

    Devuelve array (N, len(omega)).
    """
    om = np.atleast_1d(np.asarray(omega, dtype=float))[None, :]
    wn = frecuencias_naturales(v, N)[:, None]
    g = tasas_decaimiento(v, N, zeta_piso)[:, None]
    Fm = fuerza_modal(v, N)[:, None]
    return Fm / (wn**2 - om**2 + 2j * g * om)


def frf(v: Viga, omega: np.ndarray, x: float, N: int, zeta_piso: float = 0.0) -> np.ndarray:
    """W(x, Omega) = sum_n phi_n(x) q_n(Omega)  (complejo)."""
    q = coordenadas_modales(v, omega, N, zeta_piso)
    return forma_modal(x, v.L, N)[:, 0] @ q


def pico_resonancia(v: Viga, x: float, N: int, omega_max: float = 300.0,
                    zeta_piso: float = 0.0, n_puntos: int = 6000):
    """Máximo de |W(x, Omega)| en [0, omega_max]. La malla incluye las w_n del rango.

    Devuelve (omega_pico, amplitud, omega, |W|).
    """
    wn = frecuencias_naturales(v, N)
    om = np.union1d(np.linspace(1e-3, omega_max, n_puntos), wn[wn <= omega_max])
    W = np.abs(frf(v, om, x, N, zeta_piso))
    i = int(np.argmax(W))
    return om[i], W[i], om, W


def atenuacion_pico(w_elastico: float, w_visco: float) -> float:
    """Atenuación (%) = (|W_el| - |W_ve|)/|W_el| * 100."""
    return (w_elastico - w_visco) / w_elastico * 100.0


# ------------------------------------------------------ dominio del tiempo
def resolver_tiempo(v: Viga, Omega: float, N: int, t_final: float = 0.5, n_t: int = 2001):
    """Integra las EDO modales con solve_ivp (RK45), reposo inicial.

    Devuelve (t, q) con q de forma (N, n_t).
    """
    wn = frecuencias_naturales(v, N)
    g = tasas_decaimiento(v, N)
    Fm = fuerza_modal(v, N)

    def rhs(t, y):
        q, dq = y[:N], y[N:]
        return np.concatenate([dq, Fm * np.sin(Omega * t) - 2 * g * dq - wn**2 * q])

    t = np.linspace(0.0, t_final, n_t)
    sol = solve_ivp(rhs, (0.0, t_final), np.zeros(2 * N), method="RK45", t_eval=t,
                    rtol=1e-8, atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.t, sol.y[:N]


def respuesta_espacial(v: Viga, q: np.ndarray, x: np.ndarray) -> np.ndarray:
    """w(x, t) = sum phi_n(x) q_n(t) -> (len(x), n_t)."""
    return forma_modal(x, v.L, q.shape[0]).T @ q


def estacionaria_modo(v: Viga, Omega: float, n: int, t: np.ndarray):
    """q_n estacionaria y su derivada en el tiempo t (modo n, 1-indexado)."""
    Q = coordenadas_modales(v, np.array([Omega]), n)[n - 1, 0]
    e = np.exp(1j * Omega * t)
    return (Q * e).imag, (1j * Omega * Q * e).imag


def envolvente_transitoria(v: Viga, Omega: float, t: np.ndarray, n: int = 1, x: float | None = None):
    """Envolvente e^{-gamma_n t} del transitorio del modo n, escalada a x.

    La parte homogénea es e^{-g t}(a cos wd t + c sin wd t) con a, c fijados por el reposo inicial;
    su amplitud es sqrt(a^2 + c^2). Devuelve (envolvente, gamma_n, amplitud_transitoria).
    """
    x = v.L / 2 if x is None else x
    wn = frecuencias_naturales(v, n)[n - 1]
    g = tasas_decaimiento(v, n)[n - 1]
    q0, dq0 = estacionaria_modo(v, Omega, n, np.array([0.0]))
    a = -q0[0]
    wd = np.sqrt(max(wn**2 - g**2, 1e-12))
    c = (-dq0[0] + g * a) / wd          # de q_h'(0) = -g a + wd c = -q_s'(0)
    amp = np.sqrt(a**2 + c**2) * abs(forma_modal(x, v.L, n)[n - 1, 0])
    return amp * np.exp(-g * t), g, amp


def tiempo_extincion(gamma: float, tol: float = 0.02) -> float:
    """Tiempo en que e^{-gamma t} cae a `tol` (por defecto 2 %)."""
    return np.inf if gamma <= 0 else float(np.log(1.0 / tol) / gamma)


# --------------------------------------------------------------- histéresis
def lazo_histeresis(v: Viga, Omega: float, N: int, n_puntos: int = 400):
    """Lazo sigma-epsilon en x = L/2, z = h/2, estado estacionario.

    epsilon = -z w_xx = eps0 sin(Omega t - phi);  sigma = E eps + eta d(eps)/dt.
    Devuelve dict con eps, sigma, eps0, tan_delta, dW_analitico, dW_numerico [J/m^3].
    """
    x = v.L / 2
    curv = curvatura_modal(x, v.L, N)[:, 0]
    Q = coordenadas_modales(v, np.array([Omega]), N)[:, 0]
    Wxx = curv @ Q                                  # complejo
    eps_c = -(v.h / 2.0) * Wxx                      # amplitud compleja de la deformación
    eps0 = abs(eps_c)
    th = np.linspace(0, 2 * np.pi, n_puntos)        # Omega t
    eps = (eps_c * np.exp(1j * th)).imag
    deps_dt = (1j * Omega * eps_c * np.exp(1j * th)).imag
    sigma = v.E * eps + v.eta * deps_dt
    tan_d = Omega * v.eta / v.E
    dW_an = np.pi * v.E * eps0**2 * tan_d
    # área del lazo = ∮ sigma d(eps)
    _trapz = getattr(np, "trapezoid", None) or np.trapz   # NumPy 2.x / 1.x
    dW_num = abs(_trapz(sigma, eps))
    return dict(eps=eps, sigma=sigma, eps0=eps0, tan_delta=tan_d, dW=dW_an, dW_num=dW_num)
