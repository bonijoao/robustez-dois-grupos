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

import contourpy
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import norm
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
    gancho = getattr(ajuste, "prever_fn", None)
    if gancho is not None:  # gancho para ajustes sintéticos (testes)
        return np.clip(np.asarray(gancho(g1, g2), float), 0.0, 1.0)
    if ajuste.resultado is None:
        return np.full(g1.shape, ajuste.taxa_agregada if np.isfinite(ajuste.taxa_agregada) else 0.0)
    info = ajuste.design_info
    X = np.asarray(build_design_matrices([info], pd.DataFrame({"g1": g1, "g2": g2}))[0])
    return np.clip(np.asarray(ajuste.resultado.predict(X)), 0.0, 1.0)


# ---------------------------------------------------------------------------
# Malha viável, classificação de Bradley, curvas de nível e banda bootstrap
# ---------------------------------------------------------------------------

G1_MAX = 3.0
_BLOCO = 8000  # pontos da malha por bloco no bootstrap (limita a memória)


def malha_viavel(
    regiao: pd.DataFrame, passo_g1: float = 0.01, passo_g2: float = 0.05, g2_max: float = 20.0
) -> pd.DataFrame:
    """Malha regular de (g1, g2) restrita à região viável.

    A borda inferior em cada g1 é a interpolação linear, entre as colunas da
    grade, do menor g2 viável; pontos abaixo dela saem. Os valores são
    múltiplos inteiros dos passos (sem acúmulo de erro de ponto flutuante).
    """
    v = regiao[regiao["viavel"].astype(bool)].groupby("g1")["g2"].min().sort_index()
    i = np.arange(int(round(G1_MAX / passo_g1)) + 1)
    g1 = np.round(i * passo_g1, 10)
    borda = np.interp(g1, v.index.to_numpy(float), v.to_numpy(float))
    g2_min = float(regiao["g2"].min())
    j = np.arange(int(round(g2_min / passo_g2)), int(round(g2_max / passo_g2)) + 1)
    g2 = np.round(j * passo_g2, 10)
    G1, G2 = np.meshgrid(g1, g2, indexing="ij")
    dentro = G2 >= borda[:, None] - 1e-9
    return pd.DataFrame({"g1": G1[dentro], "g2": G2[dentro]})


def classificar(taxa, alfa: float) -> np.ndarray:
    """Critério de Bradley: liberal > 1,5·alfa; conservador < 0,5·alfa; senão robusto."""
    taxa = np.asarray(taxa, float)
    return np.where(taxa > 1.5 * alfa, "liberal", np.where(taxa < 0.5 * alfa, "conservador", "robusto"))


def banda_bootstrap(
    ajuste, malha: pd.DataFrame, alfa: float, n_boot: int = 500, semente: int = 2002
) -> pd.DataFrame:
    """Bootstrap paramétrico dos coeficientes: beta* ~ N(beta, Cov(beta)).

    A covariância já vem escalada (quase-binomial) no ajuste. A taxa é
    Phi(X beta*), com X construído uma vez para a malha e processado em blocos
    de pontos. Devolve a malha com p_robusto (fração dos sorteios em que o
    ponto é robusto), taxa_mediana, taxa_q025 e taxa_q975. Ajuste degenerado
    gera banda constante na taxa agregada, com p_robusto igual a 0 ou 1.
    """
    out = malha.reset_index(drop=True).copy()
    n = len(out)
    if ajuste.resultado is None:
        taxa = float(ajuste.taxa_agregada)
        classe = classificar(np.array([taxa]), alfa)[0]
        out["p_robusto"] = 1.0 if classe == "robusto" else 0.0
        out["taxa_mediana"] = taxa
        out["taxa_q025"] = taxa
        out["taxa_q975"] = taxa
        return out
    res = ajuste.resultado
    beta = np.asarray(res.params, float)
    cov = np.asarray(res.cov_params(), float)
    rng = np.random.default_rng(semente)
    B = rng.multivariate_normal(beta, cov, size=n_boot, method="eigh")  # (n_boot, p)
    X = np.asarray(
        build_design_matrices([ajuste.design_info], out[["g1", "g2"]])[0], dtype=float
    )
    prob = np.empty(n)
    med = np.empty(n)
    q1 = np.empty(n)
    q2 = np.empty(n)
    for a in range(0, n, _BLOCO):
        sl = slice(a, a + _BLOCO)
        taxa = norm.cdf(X[sl] @ B.T)  # (bloco, n_boot)
        rob = (taxa >= 0.5 * alfa) & (taxa <= 1.5 * alfa)
        prob[sl] = rob.mean(axis=1)
        q = np.quantile(taxa, [0.025, 0.5, 0.975], axis=1)
        q1[sl], med[sl], q2[sl] = q
    out["p_robusto"] = prob
    out["taxa_mediana"] = med
    out["taxa_q025"] = q1
    out["taxa_q975"] = q2
    return out


def _grade_regular(malha: pd.DataFrame, valores: np.ndarray):
    """Põe valores da malha numa matriz (g1, g2) regular, NaN fora da região."""
    xs = np.unique(malha["g1"].round(9))
    ys = np.unique(malha["g2"].round(9))
    ix = np.searchsorted(xs, malha["g1"].round(9).to_numpy())
    iy = np.searchsorted(ys, malha["g2"].round(9).to_numpy())
    z = np.full((len(xs), len(ys)), np.nan)
    z[ix, iy] = valores
    return xs, ys, z, ix, iy


def curvas(ajuste, malha: pd.DataFrame, alfa: float) -> dict[str, list[np.ndarray]]:
    """Curvas de nível 0,5·alfa ("inferior") e 1,5·alfa ("superior") da taxa prevista.

    Usa contourpy sobre a malha regular, com a região inviável mascarada.
    As polilinhas (m, 2) saem em coordenadas (g1, g2). ``prever`` aceita
    ajustes sintéticos com o gancho ``prever_fn(g1, g2)``.
    """
    taxa = prever(ajuste, malha["g1"].to_numpy(), malha["g2"].to_numpy())
    xs, ys, z, _, _ = _grade_regular(malha, taxa)
    # contourpy espera z[y, x]
    gen = contourpy.contour_generator(xs, ys, np.ma.masked_invalid(z).T)
    return {
        "inferior": [np.asarray(l) for l in gen.lines(0.5 * alfa)],
        "superior": [np.asarray(l) for l in gen.lines(1.5 * alfa)],
    }


def resumo_classes(ajuste, malha: pd.DataFrame, alfa: float) -> dict:
    """Frações (por contagem de pontos da malha viável) de cada classe de Bradley.

    ``borda_robusta`` diz qual fronteira limita a região robusta: "inferior" se
    algum ponto robusto vizinha (4-vizinhança) um conservador, "superior" se
    vizinha um liberal, "ambas" se os dois, "nenhuma" se nenhum.
    """
    taxa = prever(ajuste, malha["g1"].to_numpy(), malha["g2"].to_numpy())
    cls = classificar(taxa, alfa)
    xs, ys, _, ix, iy = _grade_regular(malha, taxa)
    cod = np.full((len(xs), len(ys)), -1)
    cod[ix, iy] = pd.Series(cls).map({"conservador": 0, "robusto": 1, "liberal": 2}).to_numpy()

    def vizinha(a: int, b: int) -> bool:
        m = cod == a
        viz = np.zeros_like(m)
        viz[1:, :] |= cod[:-1, :] == b
        viz[:-1, :] |= cod[1:, :] == b
        viz[:, 1:] |= cod[:, :-1] == b
        viz[:, :-1] |= cod[:, 1:] == b
        return bool((m & viz).any())

    inf = vizinha(1, 0)
    sup = vizinha(1, 2)
    borda = "ambas" if inf and sup else "inferior" if inf else "superior" if sup else "nenhuma"
    n = len(cls)
    return {
        "liberal": float((cls == "liberal").sum() / n),
        "robusto": float((cls == "robusto").sum() / n),
        "conservador": float((cls == "conservador").sum() / n),
        "borda_robusta": borda,
    }
