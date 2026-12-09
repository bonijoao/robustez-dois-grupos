"""Tabelas publicadas de Silva e Ferreira (2002), em formato longo.

Os CSVs em ``dados/`` estão no formato largo transcrito do artigo; aqui
são convertidos para: n1, n2, k, dist, alfa, coluna, valor (porcentagem).
"""

from pathlib import Path

import pandas as pd

DADOS = Path(__file__).resolve().parents[2] / "dados"

_MAPA = {
    "satt5": ("t_satt", 0.05),
    "glmin5": ("t_glmin", 0.05),
    "boot5": ("t_boot", 0.05),
    "satt1": ("t_satt", 0.01),
    "glmin1": ("t_glmin", 0.01),
    "boot1": ("t_boot", 0.01),
}


def _longo(largo: pd.DataFrame) -> pd.DataFrame:
    longo = largo.melt(
        id_vars=["n1", "n2", "k", "dist"],
        value_vars=list(_MAPA),
        var_name="coluna_larga",
        value_name="valor",
    )
    longo["coluna"] = longo["coluna_larga"].map(lambda c: _MAPA[c][0])
    longo["alfa"] = longo["coluna_larga"].map(lambda c: _MAPA[c][1])
    longo = longo.drop(columns="coluna_larga")
    longo["valor"] = longo["valor"].astype(float)
    return longo[["n1", "n2", "k", "dist", "alfa", "coluna", "valor"]]


def tabela1() -> pd.DataFrame:
    """Tabela 1 do artigo (k = 0), em formato longo."""
    largo = pd.read_csv(DADOS / "silva_ferreira_2002_tabela1.csv")
    largo.insert(2, "k", 0)
    return _longo(largo)


def tabela2() -> pd.DataFrame:
    """Tabela 2 do artigo (k = 1 e k = 4), em formato longo."""
    return _longo(pd.read_csv(DADOS / "silva_ferreira_2002_tabela2.csv"))
