"""Testes de duas médias com p-valor bilateral (versões fechadas).

Cada teste recebe ``x1`` de forma ``(R, n1)`` e ``x2`` de forma ``(R, n2)``
(uma repetição Monte Carlo por linha) e devolve ``(R,)`` p-valores.
Para cada versão vetorizada há uma gêmea ``*_ingenuo`` com laço explícito
sobre as linhas e aritmética escalar, usada só para verificar a igualdade.
"""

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


TESTES_FECHADOS: dict[str, Callable] = {
    "t_clas": p_t_classico,
    "t_satt": p_t_satterthwaite,
    "t_min": p_t_gl_minimo,
}
