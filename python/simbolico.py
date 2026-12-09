"""Derivación simbólica (SymPy) de los modos y su ortogonalidad."""
import sympy as sp

x, L = sp.symbols("x L", positive=True)
n = sp.symbols("n", positive=True, integer=True)
E, I, rho, A = sp.symbols("E I rho A", positive=True)


def modos_y_frecuencias():
    """Verifica phi_n = sin(n pi x/L) en EI phi'''' = rho A w^2 phi con apoyos simples."""
    phi = sp.sin(n * sp.pi * x / L)
    omega2 = sp.simplify(E * I * sp.diff(phi, x, 4) / (rho * A * phi))   # omega_n^2
    cc = [phi.subs(x, 0), phi.subs(x, L),
          sp.diff(phi, x, 2).subs(x, 0), sp.diff(phi, x, 2).subs(x, L)]
    return dict(phi=phi, omega_n=sp.sqrt(omega2),
                condiciones_frontera=[sp.simplify(c) for c in cc])


def ortogonalidad(kmax: int = 4):
    """Matriz de Gram G_nm = ∫0^L phi_n phi_m dx para n, m = 1..kmax (debe ser (L/2) I)
    y la integral diagonal ∫ phi_n^2 dx para n entero simbólico."""
    ph = lambda k: sp.sin(k * sp.pi * x / L)
    G = sp.Matrix(kmax, kmax,
                  lambda i, j: sp.simplify(sp.integrate(ph(i + 1) * ph(j + 1), (x, 0, L))))
    diag_general = sp.simplify(sp.integrate(ph(n) ** 2, (x, 0, L)))
    return dict(gram=G, diagonal_general=diag_general)
