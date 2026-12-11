"""Sistema de potências de Fleishman (1978) e região viável em (γ₁, γ₂).

X = −c + b·Z + c·Z² + d·Z³, com Z ~ N(0, 1), tem média 0 e variância 1 quando
b² + 6bd + 2c² + 15d² = 1; os coeficientes de assimetria e curtose em excesso
são dados pelas outras duas equações de ``_residuo``.
"""

from math import ceil

import numpy as np
import pandas as pd

INICIAIS = ((1.0, 0.0, 0.0), (0.9, 0.1, 0.05), (0.8, 0.2, 0.1),
            (1.1, 0.1, -0.05), (0.6, 0.3, 0.15))
TOL = 1e-10
MAX_ITER = 100


def _residuo(x, g1, g2):
    b, c, d = x
    return np.array([
        b**2 + 6*b*d + 2*c**2 + 15*d**2 - 1.0,
        2*c*(b**2 + 24*b*d + 105*d**2 + 2.0) - g1,
        24.0*(b*d + c**2*(1 + b**2 + 28*b*d)
              + d**2*(12 + 48*b*d + 141*c**2 + 225*d**2)) - g2,
    ])


def _jacobiano(x):
    b, c, d = x
    return np.array([
        [2*b + 6*d, 4*c, 6*b + 30*d],
        [2*c*(2*b + 24*d), 2*(b**2 + 24*b*d + 105*d**2 + 2.0), 2*c*(24*b + 210*d)],
        [24.0*(d + 2*c**2*b + 28*c**2*d + 48*d**3),
         24.0*(2*c + 2*c*b**2 + 56*b*c*d + 282*c*d**2),
         24.0*(b + 28*b*c**2 + 24*d + 144*b*d**2 + 282*c**2*d + 900*d**3)],
    ])


def _newton(x0, g1, g2):
    x = np.array(x0, dtype=float)
    for _ in range(MAX_ITER):
        r = _residuo(x, g1, g2)
        if np.max(np.abs(r)) < TOL:
            return x
        try:
            x = x - np.linalg.solve(_jacobiano(x), r)
        except np.linalg.LinAlgError:
            return None
        if not np.all(np.isfinite(x)) or np.max(np.abs(x)) > 1e3:
            return None
    return x if np.max(np.abs(_residuo(x, g1, g2))) < TOL else None


def _monotona(b, c, d) -> bool:
    """b + 2cz + 3dz² > 0 para todo z: d > 0 e c² ≤ 3bd, ou c = d = 0."""
    return (c == 0.0 and d == 0.0) or (d > 0.0 and c * c <= 3.0 * b * d)


def coeficientes(g1: float, g2: float):
    """``(b, c, d)`` do sistema de Fleishman para (γ₁, γ₂), ou ``None`` se inviável."""
    g1, g2 = float(g1), float(g2)
    aceitas = []
    for x0 in INICIAIS:
        x = _newton(x0, g1, g2)
        if x is not None and x[0] > 0.0:
            aceitas.append(tuple(float(v) for v in x))
    if not aceitas:
        return None
    return max(aceitas, key=lambda s: (_monotona(*s), s[0]))


_NOS, _PESOS = np.polynomial.hermite_e.hermegauss(60)
_PESOS = _PESOS / np.sqrt(2.0 * np.pi)


def momentos(b, c, d):
    """``(média, variância, γ₁, γ₂ em excesso)`` de X por Gauss–Hermite de 60 pontos."""
    x = -c + b*_NOS + c*_NOS**2 + d*_NOS**3
    m = float(np.sum(_PESOS * x))
    cen = x - m
    v = float(np.sum(_PESOS * cen**2))
    g1 = float(np.sum(_PESOS * cen**3)) / v**1.5
    g2 = float(np.sum(_PESOS * cen**4)) / v**2 - 3.0
    return m, v, g1, g2


def regiao_viavel(passo_g1=0.25, passo_g2=0.5, g1_max=3.0, g2_max=20.0) -> pd.DataFrame:
    """Grade em (γ₁, γ₂) com viabilidade, monotonicidade e coeficientes.

    γ₂ parte do limite teórico γ₂ ≥ γ₁² − 2 (arredondado ao passo), de modo que a
    figura cobre também os pontos não viáveis logo acima dele.
    """
    linhas = []
    for i in range(int(round(g1_max / passo_g1)) + 1):
        g1 = i * passo_g1
        j0 = ceil((g1**2 - 2.0) / passo_g2 - 1e-9)
        j1 = int(round(g2_max / passo_g2))
        for j in range(j0, j1 + 1):
            g2 = j * passo_g2
            s = coeficientes(g1, g2)
            if s is None:
                linhas.append((g1, g2, False, False, np.nan, np.nan, np.nan))
            else:
                linhas.append((g1, g2, True, _monotona(*s), *s))
    return pd.DataFrame(linhas, columns=["g1", "g2", "viavel", "monotona", "b", "c", "d"])


def pontos_grade() -> list[tuple[float, float]]:
    reg = regiao_viavel()
    v = reg[reg.viavel]
    return [(float(a), float(b)) for a, b in zip(v.g1, v.g2)]


def figura(reg: pd.DataFrame, caminho) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from .formato import cientifica_br, virgula_nos_eixos
    from .geradores import Exponencial, LogNormal, Normal, Weibull

    fig, ax = plt.subplots(figsize=(7.5, 6.3))
    v, nv = reg[reg.viavel], reg[~reg.viavel]
    ax.scatter(nv.g1, nv.g2, s=14, c="#bbbbbb", label="não viável", zorder=2)
    ax.scatter(v.g1, v.g2, s=14, c="#1f77b4", label="viável", zorder=3)
    xs = np.linspace(0, reg.g1.max(), 200)
    ax.plot(xs, xs**2 - 2, "k--", lw=1, label="limite teórico γ₂ = γ₁² − 2", zorder=1)
    marcas = [("normal", Normal()), ("exponencial", Exponencial()), ("Weibull (2)", Weibull(2.0))]
    for nome, p in marcas:
        ax.scatter([p.assimetria], [p.curtose], marker="*", s=170, c="#d62728",
                   edgecolors="k", zorder=5)
        ax.annotate(nome, (p.assimetria, p.curtose), xytext=(6, 6), textcoords="offset points")
    ln = LogNormal(1.56)
    ax.scatter([], [], marker="*", s=90, c="#d62728", edgecolors="k", label="distribuições do artigo")
    ax.plot([], [], " ", label=f"lognormal(1,56) fora do gráfico (γ₁ ≈ {ln.assimetria:.0f}, "
                               f"γ₂ ≈ {cientifica_br(ln.curtose)})")
    ax.set_xlabel("Assimetria (γ₁)")
    ax.set_ylabel("Curtose em excesso (γ₂)")
    virgula_nos_eixos(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(caminho, dpi=150)
    plt.close(fig)
