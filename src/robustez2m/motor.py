"""Simulação Monte Carlo de um bloco: gera amostras, aplica k e os testes do bloco."""

from math import sqrt

import numpy as np
import pandas as pd

from .cenarios import Bloco, semente_do_bloco
from .testes import TESTES_FECHADOS, dist_nula_manly, estat_t_agrupado, p_bootstrap


def executar_bloco(bloco: Bloco, escala: float = 1.0) -> pd.DataFrame:
    """Devolve um quadro com ``rep, k`` e os p-valores (float32) dos testes do bloco.

    ``escala`` só existe para verificar a equivariância de escala (Achado 2):
    reescala x1 e x2 e aplica o deslocamento nas unidades reescaladas.

    Contrato do fluxo de números aleatórios: um único ``Generator``, semeado pelo
    identificador do bloco, é consumido nesta ordem: (1) ``x1``, (2) ``x2`` e (3) a
    distribuição nula do Manly (``dist_nula_manly``). Mudar essa ordem, ou inserir qualquer
    sorteio antes do passo 3, altera todos os resultados já gerados. Testes novos com
    reamostragem (fase 2) devem usar fluxos filhos próprios (``SeedSequence.spawn``) e
    nunca o ``rng`` deste bloco.
    """
    rng = np.random.default_rng(semente_do_bloco(bloco.id))
    R, n1, n2, pop = bloco.n_rep, bloco.n1, bloco.n2, bloco.pop
    x1 = pop.amostrar(rng, R, n1) * escala
    x2 = pop.amostrar(rng, R, n2) * escala
    desconhecidos = [t for t in bloco.testes if t not in TESTES_FECHADOS and t != "manly"]
    if desconhecidos:
        raise NotImplementedError(f"testes ainda não implementados: {desconhecidos}")
    t_nula = dist_nula_manly(x1, x2, rng, bloco.B) if "manly" in bloco.testes else None
    passo = escala * sqrt(pop.desvio**2 / n1 + pop.desvio**2 / n2)

    partes = []
    for k in bloco.ks:
        x2k = x2 + k * passo
        d = {"rep": np.arange(R, dtype=np.int32), "k": np.full(R, k, dtype=np.int8)}
        for nome in bloco.testes:
            if nome == "manly":
                d[nome] = p_bootstrap(estat_t_agrupado(x1, x2k), t_nula).astype(np.float32)
            else:
                d[nome] = TESTES_FECHADOS[nome](x1, x2k).astype(np.float32)
        partes.append(pd.DataFrame(d))
    return pd.concat(partes, ignore_index=True)
