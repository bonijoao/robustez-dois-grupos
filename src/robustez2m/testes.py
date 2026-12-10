"""Testes de duas médias com p-valor bilateral (versões fechadas).

Cada teste recebe ``x1`` de forma ``(R, n1)`` e ``x2`` de forma ``(R, n2)``
(uma repetição Monte Carlo por linha) e devolve ``(R,)`` p-valores.
Para cada versão vetorizada há uma gêmea ``*_ingenuo`` com laço explícito
sobre as linhas e aritmética escalar, usada só para verificar a igualdade.
"""

import warnings
from math import sqrt
from typing import Callable

import numpy as np
from scipy import stats


# ---------------------------------------------------------------- vetorizadas
def _momentos(x1: np.ndarray, x2: np.ndarray):
    n1, n2 = x1.shape[1], x2.shape[1]
    return (
        n1,
        n2,
        x1.mean(axis=1),
        x2.mean(axis=1),
        np.var(x1, ddof=1, axis=1),
        np.var(x2, ddof=1, axis=1),
    )


def estat_t_agrupado(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    """Estatística t clássica (variância agrupada), uma por linha."""
    n1, n2, m1, m2, v1, v2 = _momentos(x1, x2)
    sp2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)
    num = m1 - m2
    den = np.sqrt(sp2 * (1.0 / n1 + 1.0 / n2))
    # Variância agrupada nula: t = 0 se a diferença é 0, ±inf caso contrário.
    with np.errstate(divide="ignore", invalid="ignore"):
        t = num / den
    return np.where(den == 0.0, np.where(num == 0.0, 0.0, np.copysign(np.inf, num)), t)


def _estat_welch(x1: np.ndarray, x2: np.ndarray):
    n1, n2, m1, m2, v1, v2 = _momentos(x1, x2)
    a, b = v1 / n1, v2 / n2
    return (m1 - m2) / np.sqrt(a + b), a, b, n1, n2


def p_t_classico(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    t = estat_t_agrupado(x1, x2)
    return 2.0 * stats.t.sf(np.abs(t), x1.shape[1] + x2.shape[1] - 2)


def p_t_satterthwaite(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    t, a, b, n1, n2 = _estat_welch(x1, x2)
    nu = (a + b) ** 2 / (a**2 / (n1 - 1) + b**2 / (n2 - 1))
    return 2.0 * stats.t.sf(np.abs(t), nu)


def p_t_gl_minimo(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    t, _, _, n1, n2 = _estat_welch(x1, x2)
    return 2.0 * stats.t.sf(np.abs(t), min(n1 - 1, n2 - 1))


# -------------------------------------------------------------------- ingênuas
def _momentos_escalares(l1, l2):
    n1, n2 = len(l1), len(l2)
    m1, m2 = sum(l1) / n1, sum(l2) / n2
    v1 = sum((v - m1) ** 2 for v in l1) / (n1 - 1)
    v2 = sum((v - m2) ** 2 for v in l2) / (n2 - 1)
    return n1, n2, m1, m2, v1, v2


def _p_bilateral(t: float, nu: float) -> float:
    return float(2.0 * stats.t.sf(abs(t), nu))


def p_t_classico_ingenuo(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    out = np.empty(x1.shape[0])
    for i in range(x1.shape[0]):
        n1, n2, m1, m2, v1, v2 = _momentos_escalares(x1[i].tolist(), x2[i].tolist())
        sp2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)
        out[i] = _p_bilateral((m1 - m2) / sqrt(sp2 * (1.0 / n1 + 1.0 / n2)), n1 + n2 - 2)
    return out


def p_t_satterthwaite_ingenuo(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    out = np.empty(x1.shape[0])
    for i in range(x1.shape[0]):
        n1, n2, m1, m2, v1, v2 = _momentos_escalares(x1[i].tolist(), x2[i].tolist())
        a, b = v1 / n1, v2 / n2
        nu = (a + b) ** 2 / (a**2 / (n1 - 1) + b**2 / (n2 - 1))
        out[i] = _p_bilateral((m1 - m2) / sqrt(a + b), nu)
    return out


def p_t_gl_minimo_ingenuo(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    out = np.empty(x1.shape[0])
    for i in range(x1.shape[0]):
        n1, n2, m1, m2, v1, v2 = _momentos_escalares(x1[i].tolist(), x2[i].tolist())
        out[i] = _p_bilateral((m1 - m2) / sqrt(v1 / n1 + v2 / n2), min(n1 - 1, n2 - 1))
    return out


# ------------------------------------------------------------ bootstrap de Manly
def dist_nula_manly(
    x1: np.ndarray, x2: np.ndarray, rng: np.random.Generator, B: int
) -> np.ndarray:
    """Distribuição nula bootstrap (resíduos agrupados), shape ``(R, B)``.

    Por linha, um ``rng.integers(0, N, size=(B, N))``; as n1 primeiras colunas
    formam o grupo 1 e as demais o grupo 2. Memória O(B*N) por linha.
    """
    R, n1 = x1.shape
    N = n1 + x2.shape[1]
    out = np.empty((R, B))
    for i in range(R):
        resid = np.concatenate([x1[i] - x1[i].mean(), x2[i] - x2[i].mean()])
        idx = rng.integers(0, N, size=(B, N))
        g = resid[idx]
        out[i] = estat_t_agrupado(g[:, :n1], g[:, n1:])
    return out


def dist_nula_manly_ingenuo(
    x1: np.ndarray, x2: np.ndarray, rng: np.random.Generator, B: int
) -> np.ndarray:
    """Gêmea ingênua: mesma ordem de consumo do RNG, laço também sobre b."""
    R, n1 = x1.shape
    N = n1 + x2.shape[1]
    out = np.empty((R, B))
    for i in range(R):
        resid = np.concatenate([x1[i] - x1[i].mean(), x2[i] - x2[i].mean()])
        idx = rng.integers(0, N, size=(B, N))
        for b in range(B):
            g = resid[idx[b]]
            out[i, b] = _t_agrupado_escalar(g[:n1], g[n1:])
    return out


def _t_agrupado_escalar(g1: np.ndarray, g2: np.ndarray) -> float:
    # Reduções do numpy sobre vetores 1-D (e não somas de Python): a ordem de
    # soma é a mesma da versão vetorizada, o que permite igualdade exata.
    n1, n2 = len(g1), len(g2)
    v1, v2 = np.var(g1, ddof=1), np.var(g2, ddof=1)
    sp2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)
    num = g1.mean() - g2.mean()
    den = sqrt(sp2 * (1.0 / n1 + 1.0 / n2))
    if den == 0.0:
        return 0.0 if num == 0.0 else float(np.copysign(np.inf, num))
    return float(num / den)


def p_bootstrap(t_obs: np.ndarray, t_nula: np.ndarray) -> np.ndarray:
    """p = (1 + #{|t*| >= |t_obs|}) / (B + 1), bilateral."""
    B = t_nula.shape[1]
    cont = (np.abs(t_nula) >= np.abs(t_obs)[:, None]).sum(axis=1)
    return (1.0 + cont) / (B + 1.0)


# ------------------------------------------------- Yuen, WMW e Brunner-Munzel
def _aparado(x: np.ndarray, corte: float):
    """Média aparada, variância winsorizada (ddof=1), g e h por linha."""
    n = x.shape[1]
    g = int(np.floor(corte * n))
    s = np.sort(x, axis=1)
    h = n - 2 * g
    media = s[:, g : n - g].mean(axis=1)
    w = s.copy()
    if g > 0:
        w[:, :g] = s[:, [g]]
        w[:, n - g :] = s[:, [n - g - 1]]
    return media, np.var(w, ddof=1, axis=1), h


def estat_yuen(
    x1: np.ndarray, x2: np.ndarray, corte: float = 0.2
) -> tuple[np.ndarray, np.ndarray]:
    """Estatística de Yuen-Welch ``(t, nu)``, uma por linha.

    Denominador nulo: t = 0 se a diferença é 0, ±inf caso contrário (nu = 1).
    """
    n1, n2 = x1.shape[1], x2.shape[1]
    m1, w1, h1 = _aparado(x1, corte)
    m2, w2, h2 = _aparado(x2, corte)
    d1 = (n1 - 1) * w1 / (h1 * (h1 - 1))
    d2 = (n2 - 1) * w2 / (h2 * (h2 - 1))
    num = m1 - m2
    den = np.sqrt(d1 + d2)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = num / den
        nu = (d1 + d2) ** 2 / (d1**2 / (h1 - 1) + d2**2 / (h2 - 1))
    nulo = den == 0.0
    t = np.where(nulo, np.where(num == 0.0, 0.0, np.copysign(np.inf, num)), t)
    nu = np.where(nulo, 1.0, nu)
    return t, nu


def p_yuen(x1: np.ndarray, x2: np.ndarray, corte: float = 0.2) -> np.ndarray:
    t, nu = estat_yuen(x1, x2, corte)
    return 2.0 * stats.t.sf(np.abs(t), nu)


def p_wmw(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    """Wilcoxon-Mann-Whitney: normal com correção de empates e continuidade."""
    n1, n2 = x1.shape[1], x2.shape[1]
    n = n1 + n2
    z = np.concatenate([x1, x2], axis=1)
    r = stats.rankdata(z, axis=1)
    u1 = r[:, :n1].sum(axis=1) - n1 * (n1 + 1) / 2.0
    u = np.maximum(u1, n1 * n2 - u1)
    # soma de (t^3 - t) sobre grupos empatados = soma por elemento de (t_i^2 - 1)
    tam = stats.rankdata(z, method="max", axis=1) - stats.rankdata(z, method="min", axis=1) + 1.0
    emp = (tam**2 - 1.0).sum(axis=1)
    s = np.sqrt(n1 * n2 / 12.0 * ((n + 1) - emp / (n * (n - 1))))
    with np.errstate(divide="ignore", invalid="ignore"):
        zs = (u - n1 * n2 / 2.0 - 0.5) / s
    p = np.minimum(2.0 * stats.norm.sf(zs), 1.0)
    return np.where(s == 0.0, 1.0, p)  # tudo empatado: sem evidência


def p_brunner_munzel(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    """Brunner-Munzel com distribuição t (fórmulas do ``scipy``).

    Variância estimada nula (separação completa ou tudo empatado): p = 0 se o
    efeito estimado difere de 1/2, p = 1 caso contrário.
    """
    nx, ny = x1.shape[1], x2.shape[1]
    rc = stats.rankdata(np.concatenate([x1, x2], axis=1), axis=1)
    rcx, rcy = rc[:, :nx], rc[:, nx:]
    rx, ry = stats.rankdata(x1, axis=1), stats.rankdata(x2, axis=1)
    mcx, mcy = rcx.mean(axis=1), rcy.mean(axis=1)
    tx = rcx - rx - mcx[:, None] + rx.mean(axis=1)[:, None]
    ty = rcy - ry - mcy[:, None] + ry.mean(axis=1)[:, None]
    a = (tx**2).sum(axis=1) / (nx - 1) * nx
    b = (ty**2).sum(axis=1) / (ny - 1) * ny
    num = nx * ny * (mcy - mcx)
    nulo = (a + b) == 0.0
    a_, b_ = np.where(nulo, 1.0, a), np.where(nulo, 1.0, b)
    w = num / ((nx + ny) * np.sqrt(a_ + b_))
    df = (a_ + b_) ** 2 / (a_**2 / (nx - 1) + b_**2 / (ny - 1))
    p = 2.0 * stats.t.sf(np.abs(w), df)
    return np.where(nulo, np.where(num == 0.0, 1.0, 0.0), p)


# ---------------------------------------------------- ingênuas (scipy por linha)
def p_yuen_ingenuo(x1: np.ndarray, x2: np.ndarray, corte: float = 0.2) -> np.ndarray:
    out = np.empty(x1.shape[0])
    for i in range(x1.shape[0]):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            p = stats.ttest_ind(x1[i], x2[i], trim=corte, equal_var=False).pvalue
        out[i] = 1.0 if np.isnan(p) else p  # 0/0: diferença nula, t = 0
    return out


def p_wmw_ingenuo(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    out = np.empty(x1.shape[0])
    for i in range(x1.shape[0]):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            p = stats.mannwhitneyu(
                x1[i], x2[i], alternative="two-sided", method="asymptotic", use_continuity=True
            ).pvalue
        out[i] = 1.0 if np.isnan(p) else p  # tudo empatado
    return out


def p_brunner_munzel_ingenuo(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    out = np.empty(x1.shape[0])
    for i in range(x1.shape[0]):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = stats.brunnermunzel(x1[i], x2[i], alternative="two-sided", distribution="t")
        if np.isnan(res.pvalue):
            # variância nula: estatística ±inf (efeito != 1/2) ou 0/0 (efeito = 1/2)
            out[i] = 0.0 if np.isinf(res.statistic) else 1.0
        else:
            out[i] = res.pvalue
    return out


TESTES_FECHADOS: dict[str, Callable] = {
    "t_clas": p_t_classico,
    "t_satt": p_t_satterthwaite,
    "t_min": p_t_gl_minimo,
    "yuen": p_yuen,
    "wmw": p_wmw,
    "bm": p_brunner_munzel,
}
