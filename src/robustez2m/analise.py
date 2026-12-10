"""Análise: taxas de rejeição, IC de Clopper-Pearson, Bradley e poder teórico."""

import json
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

_IDS_NUMERICOS = {"rep", "k", "n1", "n2"}


def ic_clopper_pearson(x: int, n: int, conf: float = 0.99) -> tuple[float, float]:
    """IC exato de Clopper-Pearson para uma proporção (limites em [0, 1])."""
    a = 1 - conf
    lo = 0.0 if x == 0 else float(stats.beta.ppf(a / 2, x, n - x + 1))
    hi = 1.0 if x == n else float(stats.beta.ppf(1 - a / 2, x + 1, n - x))
    return lo, hi


def ic_nominal(alfa: float, n_rep: int = 2000, conf: float = 0.99) -> tuple[float, float]:
    """Clopper-Pearson centrado no nominal: x = round(alfa * n_rep) sucessos."""
    return ic_clopper_pearson(int(round(alfa * n_rep)), n_rep, conf)


def bradley(alfa: float) -> tuple[float, float]:
    """Critério liberal de Bradley: [0,5 alfa; 1,5 alfa]."""
    return 0.5 * alfa, 1.5 * alfa


def poder_teorico_t_agrupado(n1: int, n2: int, k: float, alfa: float) -> float:
    """Poder bilateral do t agrupado: t não central, gl = n1+n2-2, ncp = k."""
    gl = n1 + n2 - 2
    c = stats.t.ppf(1 - alfa / 2, gl)
    return float(stats.nct.sf(c, gl, k) + stats.nct.cdf(-c, gl, k))


def resumir(df: pd.DataFrame, alfas=(0.05, 0.01)) -> pd.DataFrame:
    """Taxas de rejeição (em %) por população, n1, n2, k, alfa e teste.

    Levanta ``ValueError`` se alguma coluna de teste tiver NaN.

    Colunas de teste: as de tipo float que não são identificadoras
    (``rep``, ``k``, ``n1``, ``n2``). Agrupa por ``dist, n1, n2, k`` e também
    por ``populacao`` quando presente. Rejeita quando ``p <= alfa``.
    """
    testes = [
        c for c in df.columns
        if c not in _IDS_NUMERICOS and pd.api.types.is_float_dtype(df[c])
    ]
    nans = {t: int(df[t].isna().sum()) for t in testes if df[t].isna().any()}
    if nans:
        raise ValueError(f"p-valores NaN nas colunas de teste (contagem): {nans}")
    chaves = ["dist"] + (["populacao"] if "populacao" in df.columns else []) + ["n1", "n2", "k"]
    partes = []
    for alfa in alfas:
        rej = pd.DataFrame(
            {t: (df[t].to_numpy() <= df[t].dtype.type(alfa)) * 100.0 for t in testes}
        )
        rej[chaves] = df[chaves].reset_index(drop=True)
        taxa = rej.groupby(chaves, sort=True).mean().reset_index()
        longo = taxa.melt(id_vars=chaves, var_name="teste", value_name="taxa")
        longo["alfa"] = alfa
        partes.append(longo)
    saida = pd.concat(partes, ignore_index=True)
    return saida[chaves + ["alfa", "teste", "taxa"]]


def resumir_pasta(pasta: Path, alfas=(0.05, 0.01)) -> pd.DataFrame:
    """Como ``resumir(ler(pasta))``, mas lendo um bloco por vez (memória por bloco).

    Colunas: ``bloco_id, populacao, dist, g1, g2, n1, n2, k, alfa, teste, n_rej, n_rep, taxa``
    (``taxa`` em %). Levanta ``ValueError`` se houver NaN em algum p-valor.
    """
    arquivos = sorted(Path(pasta).glob("bloco_*.parquet"))
    if not arquivos:
        raise FileNotFoundError(f"nenhum bloco em {pasta}")
    linhas = []
    for arq in arquivos:
        metadados = pq.read_schema(arq).metadata
        if metadados is None or b"bloco_id" not in metadados:
            raise ValueError(f"{arq.name}: Parquet sem metadados do bloco (bloco_id, populacao, ...)")
        meta = {k.decode(): json.loads(v) for k, v in metadados.items()}
        df = pd.read_parquet(arq)
        testes = [c for c in df.columns if c not in _IDS_NUMERICOS]
        nans = {t: int(df[t].isna().sum()) for t in testes if df[t].isna().any()}
        if nans:
            raise ValueError(f"p-valores NaN em {arq.name} (contagem): {nans}")
        for k, g in df.groupby("k", sort=True):
            for alfa in alfas:
                for t in testes:
                    p = g[t].to_numpy()
                    n_rej = int((p <= p.dtype.type(alfa)).sum())
                    n_rep = int(len(p))
                    linhas.append((
                        meta["bloco_id"], meta["populacao"], meta["nome"],
                        meta["assimetria"], meta["curtose"], meta["n1"], meta["n2"],
                        int(k), alfa, t, n_rej, n_rep, n_rej / n_rep * 100.0,
                    ))
    cols = ["bloco_id", "populacao", "dist", "g1", "g2", "n1", "n2", "k", "alfa", "teste",
            "n_rej", "n_rep", "taxa"]
    return pd.DataFrame(linhas, columns=cols).astype({"n_rej": "int64", "n_rep": "int64"})
