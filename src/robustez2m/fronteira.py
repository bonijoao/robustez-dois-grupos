"""Metamodelo das fronteiras de robustez.

Divide os pontos da grade de Fleishman em treino e retidos e ajusta, para cada
teste, a taxa de erro tipo I como GLM binomial com ligação probit sobre splines
em produto tensorial de (g1, g2).

Escolha de especificação: ``te(cr(g1, df=d), cr(g2, df=d)) - 1``. O produto
tensorial de duas bases cr já gera o vetor constante no seu espaço; a fórmula
com o intercepto separado dá d² + 1 colunas e posto d² (colinear). Com ``- 1``
o desenho tem d² colunas e posto cheio, e o intercepto está contido na base.

Sobredispersão: Pearson chi2/gl > 1,5 refaz o ajuste com escala igual a essa
dispersão (mesmos coeficientes, covariância inflada).

Falhas: separação perfeita, não convergência e erros de álgebra linear nunca
são levantados. Cada tentativa que falha deixa uma mensagem curta em ``aviso``.
Se nenhum d converge, devolve-se a melhor tentativa disponível (menor AIC
finito) com ``convergiu=False``; sem nenhuma tentativa utilizável, o ajuste é
degenerado e prevê a taxa agregada (``resultado`` é None).
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd
import statsmodels.api as sm
from patsy import build_design_matrices, dmatrix
from statsmodels.tools.sm_exceptions import (
    ConvergenceWarning,
    PerfectSeparationError,
    PerfectSeparationWarning,
)

TESTES_ROTULOS: dict[str, str] = {
    "t_clas": "t clássico",
    "t_satt": "t de Welch–Satterthwaite",
    "t_min": "t com gl mínimo",
    "manly": "bootstrap de Manly",
    "perm": "permutação",
    "yuen": "Yuen",
    "yuen_boot": "bootstrap-t de Yuen",
    "wmw": "Wilcoxon–Mann–Whitney",
    "bm": "Brunner–Munzel",
}

GRAUS = (3, 4, 5, 6)
LIMITE_DISPERSAO = 1.5


def dividir_pontos(pontos: pd.DataFrame, frac: float = 0.2, semente: int = 2002) -> pd.Series:
    """Marca (True) os pontos retidos; sorteio determinístico sem reposição.

    O sorteio é feito sobre os pontos ordenados por (g1, g2), então não depende
    da ordem das linhas. A série devolvida tem o índice de ``pontos``.
    """
    n = len(pontos)
    ordem = np.lexsort((pontos["g2"].to_numpy(), pontos["g1"].to_numpy()))
    escolhidos = np.random.default_rng(semente).choice(n, size=round(frac * n), replace=False)
    retido = np.zeros(n, dtype=bool)
    retido[ordem[escolhidos]] = True
    return pd.Series(retido, index=pontos.index, name="retido")


@dataclass
class Ajuste:
    teste: str
    n1: int
    n2: int
    alfa: float
    df: int | None
    aic: float
    pearson_dispersao: float
    convergiu: bool
    aviso: str
    resultado: object  # GLMResults, ou None no ajuste degenerado
    taxa_agregada: float = float("nan")
    design_info: object = None  # patsy DesignInfo do treino (nós das splines)


def _tentar(dados: pd.DataFrame, y: np.ndarray, d: int, scale=None):
    """Um ajuste com d graus; devolve (resultado, convergiu, aviso)."""
    avisos: list[str] = []
    formula = f"te(cr(g1, df={d}), cr(g2, df={d})) - 1"
    try:
        with warnings.catch_warnings(record=True) as capt:
            warnings.simplefilter("always")
            X = dmatrix(formula, dados, return_type="dataframe")
            mod = sm.GLM(y, X, family=sm.families.Binomial(link=sm.families.links.Probit()))
            res = mod.fit(scale=scale)
        for w in capt:
            if issubclass(w.category, (ConvergenceWarning, PerfectSeparationWarning)):
                m = f"d={d}: {w.category.__name__}"
                if m not in avisos:
                    avisos.append(m)
        ok = bool(res.converged) and not avisos
        if not np.all(np.isfinite(res.params)) or not np.isfinite(res.aic):
            avisos.append(f"d={d}: parametros nao finitos")
            ok = False
        return res, ok, avisos, X.design_info
    except (PerfectSeparationError, np.linalg.LinAlgError, ValueError, FloatingPointError) as e:
        return None, False, [f"d={d}: {type(e).__name__}"], None


def _dispersao(res) -> float:
    return float(res.pearson_chi2 / res.df_resid) if res.df_resid > 0 else float("nan")


def ajustar(dados: pd.DataFrame, teste: str, n1: int, n2: int, alfa: float) -> Ajuste:
    """Ajusta o metamodelo escolhendo d em {3,4,5,6} pelo menor AIC.

    ``dados`` tem as colunas g1, g2, n_rej, n_rep. Nunca levanta por separação
    ou não convergência (ver docstring do módulo).
    """
    dados = dados.reset_index(drop=True)
    n_rej = dados["n_rej"].to_numpy(float)
    n_rep = dados["n_rep"].to_numpy(float)
    y = np.column_stack([n_rej, n_rep - n_rej])
    agregada = float(n_rej.sum() / n_rep.sum()) if n_rep.sum() > 0 else float("nan")

    avisos: list[str] = []
    boas: list[tuple[int, object]] = []
    ruins: list[tuple[int, object]] = []
    for d in GRAUS:
        res, ok, av, info = _tentar(dados, y, d)
        avisos += av
        if res is None:
            continue
        (boas if ok else ruins).append((d, res, info))

    def menor_aic(lista):
        return min(lista, key=lambda t: t[1].aic if np.isfinite(t[1].aic) else np.inf)

    if boas:
        d, res, info = menor_aic(boas)
        convergiu = True
    elif ruins:
        d, res, info = menor_aic(ruins)
        convergiu = False
    else:
        return Ajuste(teste, n1, n2, alfa, None, float("nan"), float("nan"), False,
                      "; ".join(avisos) or "sem ajuste", None, agregada)

    disp = _dispersao(res)
    if np.isfinite(disp) and disp > LIMITE_DISPERSAO:
        # Escala numérica = Pearson chi2 / gl. Não se usa scale="X2": com resposta
        # de duas colunas o statsmodels divide essa escala pelo número de ensaios
        # e encolhe os erros-padrão em vez de inflá-los. Coeficientes idênticos.
        res2, _, av, _ = _tentar(dados, y, d, scale=disp)
        if res2 is not None:
            res = res2
        else:
            avisos += av
    return Ajuste(teste, n1, n2, alfa, d, float(res.aic), disp, convergiu,
                  "; ".join(avisos), res, agregada, info)


def prever(ajuste: Ajuste, g1: np.ndarray, g2: np.ndarray) -> np.ndarray:
    """Taxa prevista (fração), limitada a [0, 1].

    Usa o design_info do treino (nós das splines fixos); fora do intervalo de
    treino as splines cr extrapolam linearmente.
    """
    g1 = np.asarray(g1, float)
    g2 = np.asarray(g2, float)
    if ajuste.resultado is None:
        return np.full(g1.shape, ajuste.taxa_agregada if np.isfinite(ajuste.taxa_agregada) else 0.0)
    info = ajuste.design_info
    X = np.asarray(build_design_matrices([info], pd.DataFrame({"g1": g1, "g2": g2}))[0])
    return np.clip(np.asarray(ajuste.resultado.predict(X)), 0.0, 1.0)
