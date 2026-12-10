"""Simulação Monte Carlo de um bloco: gera amostras, aplica k e os testes do bloco."""

from math import sqrt
from time import perf_counter

import numpy as np
import pandas as pd

from .cenarios import Bloco, semente_do_bloco, semente_do_teste
from .testes import (
    TESTES_FECHADOS,
    dist_nula_manly,
    dist_nula_yuen_boot,
    estat_t_agrupado,
    estat_yuen,
    p_bootstrap,
    p_permutacao,
)

TESTES_CONHECIDOS = (*TESTES_FECHADOS, "manly", "perm", "yuen_boot")


def executar_bloco(
    bloco: Bloco, escala: float = 1.0, cronometro: dict[str, float] | None = None
) -> pd.DataFrame:
    """Devolve um quadro com ``rep, k`` e os p-valores (float32) dos testes do bloco.

    ``cronometro``, se for um dicionário, acumula os segundos de parede por teste
    (inclui o custo das distribuições nulas de ``manly``, ``perm`` e ``yuen_boot``).

    ``escala`` só existe para verificar a equivariância de escala (Achado 2):
    reescala x1 e x2 e aplica o deslocamento nas unidades reescaladas.

    Contrato do fluxo de números aleatórios: um único ``Generator``, semeado pelo
    identificador do bloco, é consumido nesta ordem: (1) ``x1``, (2) ``x2`` e (3) a
    distribuição nula do Manly (``dist_nula_manly``). Mudar essa ordem, ou inserir qualquer
    sorteio antes do passo 3, altera todos os resultados já gerados. Testes novos com
    reamostragem (fase 2) devem usar fluxos filhos próprios (``SeedSequence.spawn``) e
    nunca o ``rng`` deste bloco.
    """
    desconhecidos = [t for t in bloco.testes if t not in TESTES_CONHECIDOS]
    if desconhecidos:
        raise NotImplementedError(f"testes desconhecidos ou não implementados: {desconhecidos}")

    def medir(nome, t0):
        if cronometro is not None:
            cronometro[nome] = cronometro.get(nome, 0.0) + perf_counter() - t0

    rng = np.random.default_rng(semente_do_bloco(bloco.id))
    R, n1, n2, pop = bloco.n_rep, bloco.n1, bloco.n2, bloco.pop
    x1 = pop.amostrar(rng, R, n1) * escala
    x2 = pop.amostrar(rng, R, n2) * escala
    passo = escala * sqrt(pop.desvio**2 / n1 + pop.desvio**2 / n2)

    t0 = perf_counter()
    t_nula = dist_nula_manly(x1, x2, rng, bloco.B) if "manly" in bloco.testes else None
    medir("manly", t0)
    p_perm = None
    if "perm" in bloco.testes:
        t0 = perf_counter()
        rng_perm = np.random.default_rng(semente_do_teste(bloco.id, 1))
        p_perm = p_permutacao(x1, x2, [k * passo for k in bloco.ks], rng_perm, bloco.B)
        medir("perm", t0)
    nula_yb = None
    if "yuen_boot" in bloco.testes:
        t0 = perf_counter()
        rng_yb = np.random.default_rng(semente_do_teste(bloco.id, 2))
        nula_yb = dist_nula_yuen_boot(x1, x2, rng_yb, bloco.B)
        medir("yuen_boot", t0)

    partes = []
    for i, k in enumerate(bloco.ks):
        x2k = x2 + k * passo
        d = {"rep": np.arange(R, dtype=np.int32), "k": np.full(R, k, dtype=np.int8)}
        for nome in bloco.testes:
            t0 = perf_counter()
            if nome == "manly":
                p = p_bootstrap(estat_t_agrupado(x1, x2k), t_nula)
            elif nome == "perm":
                p = p_perm[i]
            elif nome == "yuen_boot":
                p = p_bootstrap(estat_yuen(x1, x2k, 0.2)[0], nula_yb)
            else:
                p = TESTES_FECHADOS[nome](x1, x2k)
            d[nome] = np.asarray(p).astype(np.float32)
            medir(nome, t0)
        partes.append(pd.DataFrame(d))
    return pd.concat(partes, ignore_index=True)
