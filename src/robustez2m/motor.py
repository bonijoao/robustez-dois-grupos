"""Simulação Monte Carlo de um bloco: gera amostras, aplica k e os 4 testes."""

from math import sqrt

import numpy as np
import pandas as pd

from .cenarios import Bloco, semente_do_bloco
from .testes import TESTES_FECHADOS, dist_nula_manly, estat_t_agrupado, p_bootstrap


def executar_bloco(bloco: Bloco, escala: float = 1.0) -> pd.DataFrame:
    """Devolve um quadro com ``rep, k`` e os p-valores (float32) dos 4 testes.

    ``escala`` só existe para verificar a equivariância de escala (Achado 2):
    reescala x1 e x2 e aplica o deslocamento nas unidades reescaladas.
    """
    rng = np.random.default_rng(semente_do_bloco(bloco.id))
    R, n1, n2, pop = bloco.n_rep, bloco.n1, bloco.n2, bloco.pop
    x1 = pop.amostrar(rng, R, n1) * escala
    x2 = pop.amostrar(rng, R, n2) * escala
    t_nula = dist_nula_manly(x1, x2, rng, bloco.B)
    passo = escala * sqrt(pop.desvio**2 / n1 + pop.desvio**2 / n2)

    partes = []
    for k in bloco.ks:
        x2k = x2 + k * passo
        d = {"rep": np.arange(R, dtype=np.int32), "k": np.full(R, k, dtype=np.int8)}
        for nome, f in TESTES_FECHADOS.items():
            d[nome] = f(x1, x2k).astype(np.float32)
        d["manly"] = p_bootstrap(estat_t_agrupado(x1, x2k), t_nula).astype(np.float32)
        partes.append(pd.DataFrame(d))
    return pd.concat(partes, ignore_index=True)
