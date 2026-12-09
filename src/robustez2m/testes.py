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
    return (m1 - m2) / np.sqrt(sp2 * (1.0 / n1 + 1.0 / n2))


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


TESTES_FECHADOS: dict[str, Callable] = {
    "t_clas": p_t_classico,
    "t_satt": p_t_satterthwaite,
    "t_min": p_t_gl_minimo,
}
