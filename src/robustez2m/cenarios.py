"""Catálogo de blocos (população x combinação amostral) e semente por bloco."""

import hashlib
from dataclasses import dataclass

import numpy as np

from .geradores import Exponencial, LogNormal, Normal, Populacao, Weibull

SEMENTE_RAIZ = 17711776
TESTES_FASE1 = ("t_clas", "t_satt", "t_min", "manly")
TESTES_TODOS = ("t_clas", "t_satt", "t_min", "manly", "perm", "yuen", "yuen_boot", "wmw", "bm")
COMBINACOES = [(5, 5), (5, 20), (5, 60), (10, 10), (20, 20), (60, 60)]


def _sha(texto: str) -> str:
    return hashlib.sha256(texto.encode("utf-8")).hexdigest()


@dataclass(frozen=True)
class Bloco:
    pop: Populacao
    n1: int
    n2: int
    n_rep: int
    B: int
    ks: tuple[int, ...] = (0, 1, 2, 3, 4)
    testes: tuple[str, ...] = TESTES_FASE1

    @property
    def id(self) -> str:
        ks = ",".join(map(str, self.ks))
        base = f"{self.pop.id}|n1={self.n1}|n2={self.n2}|R={self.n_rep}|B={self.B}|k={ks}"
        if tuple(self.testes) != TESTES_FASE1:
            base += "|testes=" + ",".join(self.testes)
        return base

    @property
    def arquivo(self) -> str:
        return f"bloco_{_sha(self.id)[:16]}.parquet"


def semente_do_bloco(bloco_id: str) -> np.random.SeedSequence:
    return np.random.SeedSequence(
        SEMENTE_RAIZ, spawn_key=(int(_sha(bloco_id)[:16], 16),)
    )


def semente_do_teste(bloco_id: str, j: int) -> np.random.SeedSequence:
    """Fluxo filho ``j`` do bloco (``spawn_key=(h, j)``), independente do fluxo principal."""
    h = int(_sha(bloco_id)[:16], 16)
    return np.random.SeedSequence(SEMENTE_RAIZ, spawn_key=(h, j))


def reproducao_artigo(beta_lognormal: float, n_rep: int = 2000, B: int = 2000) -> list[Bloco]:
    pops = [Normal(), Exponencial(), LogNormal(beta_lognormal), Weibull(2.0)]
    return [Bloco(p, n1, n2, n_rep, B) for p in pops for n1, n2 in COMBINACOES]


def varredura_lognormal(betas, combinacoes, n_rep: int = 2000, B: int = 2000,
                        ks: tuple[int, ...] = (0,)) -> list[Bloco]:
    return [
        Bloco(LogNormal(b), n1, n2, n_rep, B, ks=tuple(ks))
        for b in betas
        for n1, n2 in combinacoes
    ]
