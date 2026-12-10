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
from pathlib import Path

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

from robustez2m.analise import ic_clopper_pearson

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
    aviso_descartados: str = ""  # avisos dos d não escolhidos (``aviso`` traz só os do d escolhido)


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
    por_d: dict[int, list[str]] = {}
    boas: list[tuple[int, object]] = []
    ruins: list[tuple[int, object]] = []
    for d in GRAUS:
        res, ok, av, info = _tentar(dados, y, d)
        avisos += av
        por_d[d] = av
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

    escolhidos = list(por_d.get(d, []))
    descartados = [m for dd, av in por_d.items() if dd != d for m in av]
    disp = _dispersao(res)
    if np.isfinite(disp) and disp > LIMITE_DISPERSAO:
        # Escala numérica = Pearson chi2 / gl. Não se usa scale="X2": com resposta
        # de duas colunas o statsmodels divide essa escala pelo número de ensaios
        # e encolhe os erros-padrão em vez de inflá-los. Coeficientes idênticos.
        res2, _, av, _ = _tentar(dados, y, d, scale=disp)
        if res2 is not None:
            res = res2
        else:
            escolhidos += av
    return Ajuste(teste, n1, n2, alfa, d, float(res.aic), disp, convergiu,
                  "; ".join(escolhidos), res, agregada, info,
                  "; ".join(descartados))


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


def borda_inferior(regiao: pd.DataFrame):
    """Devolve ``f(g1)``: menor g2 viável, interpolado linearmente entre as colunas da grade."""
    v = regiao[regiao["viavel"].astype(bool)].groupby("g1")["g2"].min().sort_index()
    xs = v.index.to_numpy(float)
    ys = v.to_numpy(float)
    return lambda g1: np.interp(np.asarray(g1, float), xs, ys)


def malha_viavel(
    regiao: pd.DataFrame, passo_g1: float = 0.01, passo_g2: float = 0.05, g2_max: float = 20.0
) -> pd.DataFrame:
    """Malha regular de (g1, g2) restrita à região viável.

    A borda inferior em cada g1 é a interpolação linear, entre as colunas da
    grade, do menor g2 viável; pontos abaixo dela saem. Os valores são
    múltiplos inteiros dos passos (sem acúmulo de erro de ponto flutuante).
    """
    i = np.arange(int(round(G1_MAX / passo_g1)) + 1)
    g1 = np.round(i * passo_g1, 10)
    borda = borda_inferior(regiao)(g1)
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


SEMENTE_BOOT = 2002  # semente da banda bootstrap (registrada em ajustes.csv)


def banda_bootstrap(
    ajuste, malha: pd.DataFrame, alfa: float, n_boot: int = 500, semente: int = SEMENTE_BOOT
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


# ---------------------------------------------------------------------------
# Validação fora da amostra e sensibilidade aos pontos não monótonos
# ---------------------------------------------------------------------------

G2_MAX = 20.0
_CHAVE = ["teste", "n1", "n2", "alfa"]


def mascara_retidos(resumo_k0: pd.DataFrame, pontos: pd.DataFrame, retido: pd.Series) -> pd.Series:
    """Leva a marca de retido por ponto (índice de ``pontos``) às linhas do resumo.

    Casa por (g1, g2) arredondados a 6 casas decimais. Devolve série booleana com o
    índice de ``resumo_k0``, no formato exigido pelas funções abaixo.
    """
    chaves = set(zip(
        pontos.loc[retido.to_numpy(bool), "g1"].round(6), pontos.loc[retido.to_numpy(bool), "g2"].round(6)
    ))
    m = [(a, b) in chaves for a, b in zip(resumo_k0["g1"].round(6), resumo_k0["g2"].round(6))]
    return pd.Series(m, index=resumo_k0.index, name="retido")


def _mascara_estrita(retido: pd.Series, resumo: pd.DataFrame) -> pd.Series:
    if retido.dtype != bool or not retido.index.equals(resumo.index):
        raise ValueError(
            "retido deve ser booleana com o mesmo indice do resumo; use mascara_retidos"
        )
    return retido


def _so_k0(resumo: pd.DataFrame) -> pd.DataFrame:
    return resumo[resumo["k"] == 0] if "k" in resumo.columns else resumo


def ajustar_todos(resumo_k0: pd.DataFrame, retido: pd.Series, ajustar_fn=ajustar) -> list[Ajuste]:
    """Ajusta cada (teste, n1, n2, alfa) usando SÓ as linhas não retidas.

    ``retido`` é booleana e alinhada pelo índice a ``resumo_k0`` (ver
    ``mascara_retidos``). ``ajustar_fn`` é injetável (testes).
    """
    r = _mascara_estrita(retido, resumo_k0)
    treino = _so_k0(resumo_k0[~r])
    out: list[Ajuste] = []
    for (teste, n1, n2, alfa), g in treino.groupby(_CHAVE, sort=True):
        out.append(ajustar_fn(g[["g1", "g2", "n_rej", "n_rep"]], teste, int(n1), int(n2), float(alfa)))
    return out


def _ic99(n_rej: np.ndarray, n_rep: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    ics = [ic_clopper_pearson(int(x), int(n)) for x, n in zip(n_rej, n_rep)]
    return np.array([c[0] for c in ics], float), np.array([c[1] for c in ics], float)


def _avaliar(ajuste: Ajuste, linhas: pd.DataFrame) -> pd.DataFrame:
    """Compara a previsão do ajuste com as taxas observadas de ``linhas``."""
    n_rej = linhas["n_rej"].to_numpy(float)
    n_rep = linhas["n_rep"].to_numpy(float)
    lo, hi = _ic99(n_rej, n_rep)
    obs = n_rej / n_rep
    prev = prever(ajuste, linhas["g1"].to_numpy(float), linhas["g2"].to_numpy(float))
    a = ajuste.alfa
    c_obs, c_prev = classificar(obs, a), classificar(prev, a)
    c_lo, c_hi = classificar(lo, a), classificar(hi, a)
    out = pd.DataFrame({
        "teste": ajuste.teste, "n1": ajuste.n1, "n2": ajuste.n2, "alfa": a,
        "g1": linhas["g1"].to_numpy(float), "g2": linhas["g2"].to_numpy(float),
        "taxa_obs": obs, "ic99_lo": lo, "ic99_hi": hi, "taxa_prev": prev,
        "classe_obs": c_obs, "classe_prev": c_prev,
        "acerto_estrito": c_obs == c_prev,
        # erro tolerante: o IC inteiro numa só classe, diferente da prevista
        "acerto_tolerante": ~((c_lo == c_hi) & (c_lo != c_prev)),
    })
    return out


def _linhas(resumo: pd.DataFrame, ajuste: Ajuste) -> pd.DataFrame:
    m = (resumo["teste"] == ajuste.teste) & (resumo["n1"] == ajuste.n1) \
        & (resumo["n2"] == ajuste.n2) & np.isclose(resumo["alfa"].astype(float), ajuste.alfa)
    return resumo[m]


def validar_retidos(ajustes: list[Ajuste], resumo_k0: pd.DataFrame, retido: pd.Series) -> pd.DataFrame:
    """Uma linha por (teste, n1, n2, alfa, ponto retido).

    ``retido`` é booleana alinhada pelo índice a ``resumo_k0``.
    """
    r = _mascara_estrita(retido, resumo_k0)
    ret = _so_k0(resumo_k0[r])
    partes = [_avaliar(a, l) for a in ajustes if len(l := _linhas(ret, a))]
    return pd.concat(partes, ignore_index=True) if partes else pd.DataFrame()


def dentro_do_dominio(g1: float, g2: float, regiao: pd.DataFrame) -> bool:
    """0 <= g1 <= 3, g2 <= 20 e g2 maior ou igual à borda inferior interpolada."""
    if not (0.0 <= g1 <= G1_MAX) or g2 > G2_MAX:
        return False
    return bool(g2 >= float(borda_inferior(regiao)(g1)) - 1e-9)


def validar_externas(ajustes: list[Ajuste], resumo_validacao_k0: pd.DataFrame, regiao: pd.DataFrame) -> pd.DataFrame:
    """Como ``validar_retidos``, nas populações externas (g1, g2 teóricos).

    Acrescenta ``populacao`` e ``dominio`` ("dentro" ou "extrapolacao").
    ``ajustes`` deve vir de ``ajustar_todos`` com a máscara de retidos, para
    nunca terem visto pontos retidos.
    """
    res = _so_k0(resumo_validacao_k0)
    partes = []
    for a in ajustes:
        l = _linhas(res, a)
        if not len(l):
            continue
        p = _avaliar(a, l)
        p.insert(0, "populacao", l["populacao"].to_numpy())
        p["dominio"] = [
            "dentro" if dentro_do_dominio(x, y, regiao) else "extrapolacao"
            for x, y in zip(p["g1"], p["g2"])
        ]
        partes.append(p)
    return pd.concat(partes, ignore_index=True) if partes else pd.DataFrame()


def acuracias(df: pd.DataFrame) -> pd.DataFrame:
    """Acurácia estrita e tolerante por teste, combinação (n1, n2), alfa e total.

    Colunas: nivel, chave, n, acuracia_estrita, acuracia_tolerante. O filtro
    de domínio (validação externa) é responsabilidade de quem chama.
    """
    d = df.assign(combinacao=df["n1"].astype(str) + "x" + df["n2"].astype(str), todos="total")
    linhas = []
    for nivel, col in [("teste", "teste"), ("combinacao", "combinacao"), ("alfa", "alfa"), ("total", "todos")]:
        for chave, g in d.groupby(col, sort=False):
            linhas.append({
                "nivel": nivel, "chave": str(chave), "n": len(g),
                "acuracia_estrita": float(g["acerto_estrito"].mean()),
                "acuracia_tolerante": float(g["acerto_tolerante"].mean()),
            })
    return pd.DataFrame(linhas, columns=["nivel", "chave", "n", "acuracia_estrita", "acuracia_tolerante"])


def _chave_pt(g1, g2):
    return list(zip(np.round(np.asarray(g1, float), 6), np.round(np.asarray(g2, float), 6)))


def sensibilidade_nao_monotonas(
    resumo_k0_treino: pd.DataFrame,
    regiao: pd.DataFrame,
    resumo_k0_retidos: pd.DataFrame | None = None,
    ajustar_fn=ajustar,
    passo_g1: float = 0.01,
    passo_g2: float = 0.05,
) -> pd.DataFrame:
    """Reajusta sem os pontos não monótonos (viavel e não monotona na região).

    ``resumo_k0_treino`` traz só pontos de treino; ``resumo_k0_retidos`` (opcional)
    traz os retidos, usados para ``delta_acuracia_retidos`` = acurácia estrita
    sem os não monótonos menos a acurácia com eles (NaN se não fornecido).
    ``max_abs_delta_taxa`` é a maior |taxa prevista sem - com| na malha viável
    (passos default 0,01 x 0,05). Uma linha por (teste, n1, n2, alfa).
    """
    if resumo_k0_retidos is not None:
        comum = set(_chave_pt(resumo_k0_treino["g1"], resumo_k0_treino["g2"])) & set(
            _chave_pt(resumo_k0_retidos["g1"], resumo_k0_retidos["g2"])
        )
        if comum:
            raise ValueError(f"{len(comum)} pontos retidos aparecem no treino (vazamento)")
    nm = regiao[regiao["viavel"].astype(bool) & ~regiao["monotona"].astype(bool)]
    nm_chaves = set(_chave_pt(nm["g1"], nm["g2"]))
    treino = _so_k0(resumo_k0_treino)
    eh_nm = pd.Series([c in nm_chaves for c in _chave_pt(treino["g1"], treino["g2"])], index=treino.index)
    malha = malha_viavel(regiao, passo_g1, passo_g2)
    mg1, mg2 = malha["g1"].to_numpy(), malha["g2"].to_numpy()
    linhas = []
    for (teste, n1, n2, alfa), g in treino.groupby(_CHAVE, sort=True):
        cols = ["g1", "g2", "n_rej", "n_rep"]
        n1, n2, alfa = int(n1), int(n2), float(alfa)
        com = ajustar_fn(g[cols], teste, n1, n2, alfa)
        sem = ajustar_fn(g[~eh_nm.loc[g.index]][cols], teste, n1, n2, alfa)
        delta = float(np.max(np.abs(prever(sem, mg1, mg2) - prever(com, mg1, mg2))))
        dacc = float("nan")
        if resumo_k0_retidos is not None:
            ret = _linhas(_so_k0(resumo_k0_retidos), com)
            if len(ret):
                dacc = float(_avaliar(sem, ret)["acerto_estrito"].mean() - _avaliar(com, ret)["acerto_estrito"].mean())
        linhas.append({
            "teste": teste, "n1": n1, "n2": n2, "alfa": alfa,
            "n_nao_monotonos": int(eh_nm.loc[g.index].sum()),
            "max_abs_delta_taxa": delta, "delta_acuracia_retidos": dacc,
        })
    return pd.DataFrame(linhas)


# ---------------------------------------------------------------------------
# Regra de decisão, tabelas de leitura, figuras e execução completa
# ---------------------------------------------------------------------------

PASSO_FIG = (0.02, 0.1)  # malha mais grossa (g1, g2) usada nas figuras e nas frações de classe
NIVEIS_BANDA = (0.025, 0.975)  # contornos de P(robusto) que delimitam a banda nas figuras
COR_CLASSES = {"conservador": "#6baed6", "robusto": "#a1d99b", "liberal": "#fd8d3c"}
GAMA1_TAB = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0)
GAMA2_TAB = (0.0, 2.0, 5.0, 10.0, 20.0)


def _do_combo(ajustes: list[Ajuste], n1: int, n2: int, alfa: float) -> list[Ajuste]:
    return [a for a in ajustes if a.n1 == n1 and a.n2 == n2 and np.isclose(a.alfa, alfa)]


def regra(ajustes: list[Ajuste], g1: float, g2: float, n1: int, n2: int, alfa: float,
          n_boot: int = 200) -> pd.DataFrame:
    """Taxa prevista e classe de cada teste num ponto (g1, g2), do mais próximo de alfa ao mais distante.

    Colunas: teste, rotulo, taxa_prev, p_robusto (bootstrap paramétrico), classe.
    """
    ponto = pd.DataFrame({"g1": [float(g1)], "g2": [float(g2)]})
    linhas = []
    for a in _do_combo(ajustes, n1, n2, alfa):
        taxa = float(prever(a, ponto["g1"].to_numpy(), ponto["g2"].to_numpy())[0])
        p = (float(banda_bootstrap(a, ponto, alfa, n_boot=n_boot)["p_robusto"].iloc[0])
             if n_boot > 0 else float("nan"))
        linhas.append({
            "teste": a.teste, "rotulo": TESTES_ROTULOS.get(a.teste, a.teste), "taxa_prev": taxa,
            "p_robusto": p, "classe": str(classificar(np.array([taxa]), alfa)[0]),
        })
    df = pd.DataFrame(linhas, columns=["teste", "rotulo", "taxa_prev", "p_robusto", "classe"])
    ordem = np.argsort(np.abs(df["taxa_prev"].to_numpy() - alfa), kind="stable")
    return df.iloc[ordem].reset_index(drop=True)


def _virgula(x: float, casas: int = 1) -> str:
    return f"{x:.{casas}f}".replace(".", ",")


def tabela_leitura(ajustes: list[Ajuste], resumo: pd.DataFrame, n1: int, n2: int, alfa: float,
                   regiao: pd.DataFrame | None = None) -> str:
    """Tabelas em markdown: testes robustos por ponto e poder observado em k = 2.

    Linhas g1 em GAMA1_TAB, colunas g2 em GAMA2_TAB; "—" onde o ponto é inviável
    (exige ``regiao``; sem ela nenhum ponto é tratado como inviável). O poder é a
    taxa observada n_rej/n_rep em k = 2 no ponto simulado mais próximo (distância
    euclidiana em (g1, g2)).
    """
    aj = _do_combo(ajustes, n1, n2, alfa)
    k2 = resumo[(resumo["k"] == 2) & (resumo["n1"] == n1) & (resumo["n2"] == n2)
                & np.isclose(resumo["alfa"].astype(float), alfa)]
    cab = "| γ₁ \\ γ₂ | " + " | ".join(_virgula(g, 0) for g in GAMA2_TAB) + " |\n"
    cab += "|---|" + "---|" * len(GAMA2_TAB) + "\n"
    rob, pod = [], []
    for g1 in GAMA1_TAB:
        cr, cp = [], []
        for g2 in GAMA2_TAB:
            if regiao is None or not dentro_do_dominio(g1, g2, regiao):
                cr.append("—")
                cp.append("—")
                continue
            r = regra(aj, g1, g2, n1, n2, alfa, n_boot=0)
            ok = r[r["classe"] == "robusto"]["teste"].tolist()
            cr.append(", ".join(ok) if ok else "nenhum")
            partes = []
            for t in ok:
                s = k2[k2["teste"] == t]
                if len(s):
                    d = (s["g1"] - g1) ** 2 + (s["g2"] - g2) ** 2
                    l = s.loc[d.idxmin()]
                    partes.append(f"{t} {_virgula(100 * l['n_rej'] / l['n_rep'])}%")
            cp.append("; ".join(partes) if partes else "nenhum")
        rob.append(f"| {_virgula(g1)} | " + " | ".join(cr) + " |")
        pod.append(f"| {_virgula(g1)} | " + " | ".join(cp) + " |")
    tit = f"n₁ = {n1}, n₂ = {n2}, α = {_virgula(100 * alfa)}%"
    return (
        f"## Testes robustos ({tit})\n\nCritério de Bradley sobre a taxa prevista; "
        "\"—\" indica ponto fora da região viável.\n\n" + cab + "\n".join(rob)
        + f"\n\n## Poder observado em k = 2 ({tit})\n\nTaxa de rejeição observada no ponto "
        "simulado mais próximo, só dos testes robustos.\n\n" + cab + "\n".join(pod) + "\n"
    )


def _ajustar_grupo(args):
    dados, teste, n1, n2, alfa = args
    a = ajustar(dados, teste, n1, n2, alfa)
    a.design_info = None  # o DesignInfo do patsy não é serializável; o pai o reconstrói
    return a


def _restaurar_design(a: Ajuste, dados: pd.DataFrame) -> Ajuste:
    """Refaz o DesignInfo (nós das splines) a partir dos mesmos dados de treino."""
    if a.resultado is not None and a.design_info is None:
        formula = f"te(cr(g1, df={a.df}), cr(g2, df={a.df})) - 1"
        a.design_info = dmatrix(formula, dados.reset_index(drop=True)).design_info
    return a


def ajustar_paralelo(resumo_k0: pd.DataFrame, retido: pd.Series, processos: int = 1) -> list[Ajuste]:
    """Como ``ajustar_todos`` (só treino, ordem de grupos ordenada), com opção de processos."""
    if processos <= 1:
        return ajustar_todos(resumo_k0, retido)
    from concurrent.futures import ProcessPoolExecutor

    r = _mascara_estrita(retido, resumo_k0)
    treino = _so_k0(resumo_k0[~r])
    tarefas = [
        (g[["g1", "g2", "n_rej", "n_rep"]], teste, int(n1), int(n2), float(alfa))
        for (teste, n1, n2, alfa), g in treino.groupby(_CHAVE, sort=True)
    ]
    with ProcessPoolExecutor(max_workers=processos) as ex:
        feitos = list(ex.map(_ajustar_grupo, tarefas))
    return [_restaurar_design(a, t[0]) for a, t in zip(feitos, tarefas)]


def _painel(ax, aj: Ajuste, malha, banda, curv, ext: pd.DataFrame, alfa: float, titulo: str):
    # cores pela taxa prevista (a mesma das curvas e das tabelas); a banda entra só como contorno
    cls = classificar(prever(aj, malha["g1"].to_numpy(), malha["g2"].to_numpy()), alfa)
    cod = pd.Series(cls).map({"conservador": 0, "robusto": 1, "liberal": 2}).to_numpy(float)
    xs, ys, z, _, _ = _grade_regular(malha, cod)
    from matplotlib.colors import ListedColormap

    cmap = ListedColormap([COR_CLASSES["conservador"], COR_CLASSES["robusto"], COR_CLASSES["liberal"]])
    ax.pcolormesh(xs, ys, np.ma.masked_invalid(z).T, cmap=cmap, vmin=0, vmax=2, shading="nearest")
    for nome, estilo in (("inferior", "--"), ("superior", "-")):
        for linha in curv[nome]:
            ax.plot(linha[:, 0], linha[:, 1], estilo, color="k", lw=0.9)
    _, _, pz, _, _ = _grade_regular(malha, banda["p_robusto"].to_numpy())
    pz = np.ma.masked_invalid(pz).T
    for nivel in NIVEIS_BANDA:
        if pz.min() < nivel < pz.max():
            ax.contour(xs, ys, pz, levels=[nivel], colors="0.25", linewidths=0.7, linestyles=":")
    if len(ext):
        hit = ext["acerto_tolerante"].to_numpy(bool)
        ax.scatter(ext["g1"][hit], ext["g2"][hit], marker="o", s=22, facecolors="none",
                   edgecolors="k", linewidths=1.0, zorder=5)
        ax.scatter(ext["g1"][~hit], ext["g2"][~hit], marker="x", s=26, c="k", linewidths=1.2, zorder=5)
    ax.set_title(titulo, fontsize=9)
    ax.set_xlim(0, G1_MAX)
    ax.set_ylim(float(malha["g2"].min()), G2_MAX)


def figura_fronteira(ajustes: list[Ajuste], malha: pd.DataFrame, externas: pd.DataFrame,
                     n1: int, n2: int, alfa: float, caminho: Path, n_boot: int = 500) -> list[dict]:
    """Figura de painéis (um por teste presente, 3 colunas). Devolve as frações de classe por teste."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    aj = _do_combo(ajustes, n1, n2, alfa)
    ordem = {t: i for i, t in enumerate(TESTES_ROTULOS)}
    aj = sorted(aj, key=lambda a: ordem.get(a.teste, 99))
    nc = 3
    nl = max(1, -(-len(aj) // nc))
    fig, eixos = plt.subplots(nl, nc, figsize=(4.2 * nc, 3.6 * nl + 0.8), squeeze=False,
                              sharex=True, sharey=True)
    fracoes = []
    for ax, a in zip(eixos.ravel(), aj):
        banda = banda_bootstrap(a, malha, alfa, n_boot=n_boot)
        curv = curvas(a, malha, alfa)
        e = externas[(externas["teste"] == a.teste) & (externas["n1"] == n1) & (externas["n2"] == n2)
                     & np.isclose(externas["alfa"], alfa) & (externas["dominio"] == "dentro")] \
            if len(externas) else externas
        _painel(ax, a, malha, banda, curv, e, alfa, TESTES_ROTULOS.get(a.teste, a.teste))
        fr = resumo_classes(a, malha, alfa)
        fr.update(teste=a.teste, n1=n1, n2=n2, alfa=alfa)
        fracoes.append(fr)
    for ax in eixos.ravel()[len(aj):]:
        ax.axis("off")
    for ax in eixos[-1]:
        ax.set_xlabel("γ₁ (assimetria)")
    for ax in eixos[:, 0]:
        ax.set_ylabel("γ₂ (curtose excessiva)")
    leg = [Patch(color=COR_CLASSES["conservador"], label="conservador"),
           Patch(color=COR_CLASSES["robusto"], label="robusto"),
           Patch(color=COR_CLASSES["liberal"], label="liberal"),
           Line2D([], [], color="k", ls="--", label="curva 0,5α"),
           Line2D([], [], color="k", ls="-", label="curva 1,5α"),
           Line2D([], [], color="0.25", ls=":", label="banda: P(robusto) = 0,025 e 0,975"),
           Line2D([], [], marker="o", mfc="none", mec="k", ls="", label="externa: acerto"),
           Line2D([], [], marker="x", color="k", ls="", label="externa: erro")]
    fig.legend(handles=leg, loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.suptitle(f"Fronteiras de robustez: n₁ = {n1}, n₂ = {n2}, α = {_virgula(100 * alfa)}%", fontsize=11)
    fig.tight_layout(rect=(0, 0.08, 1, 0.97))
    fig.savefig(caminho, dpi=150)
    plt.close(fig)
    return fracoes


def _tabela_md(df: pd.DataFrame) -> str:
    cab = "| " + " | ".join(df.columns) + " |\n|" + "---|" * len(df.columns) + "\n"
    return cab + "\n".join("| " + " | ".join(
        f"{v:.3f}" if isinstance(v, float) else str(v) for v in r) + " |" for r in df.itertuples(index=False)) + "\n"


def _leiame(acc_ret: pd.DataFrame, acc_ext: pd.DataFrame, n_aj: int, n_avisos: int, comando: str) -> str:
    def tot(a):
        t = a[a["nivel"] == "total"]
        if not len(t):
            return "sem pontos"
        r = t.iloc[0]
        return (f"n = {int(r['n'])}; estrita {_virgula(100 * r['acuracia_estrita'])}%; "
                f"tolerante {_virgula(100 * r['acuracia_tolerante'])}%")
    return (
        "# Fronteiras de robustez (fase 3)\n\n"
        "Gerado por código (`robustez2m fronteira`); não editar à mão.\n\n"
        "## Arquivos\n\n"
        "- `ajustes.csv`: um ajuste do metamodelo (probit com splines em produto tensorial) por "
        "teste, n₁, n₂ e α: graus d, AIC, dispersão de Pearson, convergência, avisos do d escolhido (`aviso`) e dos descartados (`aviso_descartados`), sorteios do bootstrap das figuras (`n_boot`, semente `semente_boot`) e frações de "
        "classe de Bradley na malha das figuras.\n"
        "- `validacao_retidos.csv`: previsão contra observado nos pontos retidos (nunca usados nos ajustes).\n"
        "- `validacao_externa.csv`: o mesmo nas populações externas, com a marca de domínio "
        "(`dentro` ou `extrapolacao`).\n"
        "- `sensibilidade.csv`: efeito de retirar os pontos não monótonos do ajuste.\n"
        "- `acuracias_retidos.csv` e `acuracias_externas.csv`: acurácias por teste, combinação, α e total.\n"
        "- `tabela_leitura_<n1>x<n2>_a<alfa>.md`: testes robustos por (γ₁, γ₂) e poder observado em k = 2.\n"
        "- `fig_fronteira_<n1>x<n2>_a<alfa>.png`: classes, curvas 0,5α e 1,5α, banda bootstrap e "
        "pontos externos (○ acerto tolerante, × erro).\n\n"
        "## Acurácias principais\n\n"
        f"- Ajustes: {n_aj}, dos quais {n_avisos} com aviso.\n"
        f"- Pontos retidos: {tot(acc_ret)}.\n"
        f"- Populações externas dentro do domínio: {tot(acc_ext)}.\n\n"
        "## Observações\n\n"
        "- Figuras e frações de classe usam malha de passo (0,02; 0,1) em (γ₁, γ₂), mais grossa que a "
        "padrão (0,01; 0,05), por custo.\n"
        "- Acurácia estrita: classe prevista igual à observada; tolerante: só erra se o IC de 99% "
        "inteiro está noutra classe.\n\n"
        f"## Como regenerar\n\n```\n{comando}\n```\n"
    )


def executar(resumo_path: Path, validacao_path: Path, regiao_path: Path, saida: Path,
             processos: int = 2, n_boot: int = 500) -> None:
    """Roda todo o pipeline sobre os resumos presentes e grava ``saida``.

    Os testes e as combinações (n1, n2) vêm dos dados; nada presume 9 x 6.
    """
    saida = Path(saida)
    saida.mkdir(parents=True, exist_ok=True)
    resumo = pd.read_parquet(resumo_path)
    val = pd.read_parquet(validacao_path)
    regiao = pd.read_csv(regiao_path)
    k0 = resumo[resumo["k"] == 0]
    pontos = k0[["g1", "g2"]].round(6).drop_duplicates().reset_index(drop=True)
    retido = mascara_retidos(k0, pontos, dividir_pontos(pontos))
    ajustes = ajustar_paralelo(k0, retido, processos)

    ret = validar_retidos(ajustes, k0, retido)
    ext = validar_externas(ajustes, val, regiao)
    ret.to_csv(saida / "validacao_retidos.csv", index=False)
    ext.to_csv(saida / "validacao_externa.csv", index=False)
    acc_ret = acuracias(ret) if len(ret) else pd.DataFrame(
        columns=["nivel", "chave", "n", "acuracia_estrita", "acuracia_tolerante"])
    ext_in = ext[ext["dominio"] == "dentro"] if len(ext) else ext
    acc_ext = acuracias(ext_in) if len(ext_in) else acc_ret.iloc[0:0]
    acc_ret.to_csv(saida / "acuracias_retidos.csv", index=False)
    acc_ext.to_csv(saida / "acuracias_externas.csv", index=False)

    sens = sensibilidade_nao_monotonas(k0[~retido], regiao, k0[retido],
                                       passo_g1=PASSO_FIG[0], passo_g2=PASSO_FIG[1])
    sens.to_csv(saida / "sensibilidade.csv", index=False)

    malha = malha_viavel(regiao, *PASSO_FIG)
    fracoes = []
    for (n1, n2, alfa), _ in k0.groupby(["n1", "n2", "alfa"], sort=True):
        n1, n2, alfa = int(n1), int(n2), float(alfa)
        nome = f"{n1}x{n2}_a{alfa:g}"
        fracoes += figura_fronteira(ajustes, malha, ext, n1, n2, alfa,
                                    saida / f"fig_fronteira_{nome}.png", n_boot=n_boot)
        (saida / f"tabela_leitura_{nome}.md").write_text(
            tabela_leitura(ajustes, resumo, n1, n2, alfa, regiao), encoding="utf-8")
    fr = pd.DataFrame(fracoes).set_index(_CHAVE)
    linhas = [{
        "teste": a.teste, "n1": a.n1, "n2": a.n2, "alfa": a.alfa, "df": a.df, "aic": a.aic,
        "dispersao": a.pearson_dispersao, "convergiu": a.convergiu, "aviso": a.aviso, "aviso_descartados": a.aviso_descartados,
        "n_boot": n_boot, "semente_boot": SEMENTE_BOOT,
        **{c: fr.loc[(a.teste, a.n1, a.n2, a.alfa), c] for c in ("liberal", "robusto", "conservador", "borda_robusta")},
    } for a in ajustes]
    pd.DataFrame(linhas).to_csv(saida / "ajustes.csv", index=False)
    cmd = (f"uv run python -m robustez2m.cli fronteira --resumo {Path(resumo_path).as_posix()} "
           f"--validacao {Path(validacao_path).as_posix()} --regiao {Path(regiao_path).as_posix()} "
           f"--saida {Path(saida).as_posix()} --processos {processos}")
    n_av = sum(1 for a in ajustes if a.aviso or not a.convergiu)
    (saida / "LEIAME.md").write_text(_leiame(acc_ret, acc_ext, len(ajustes), n_av, cmd), encoding="utf-8")


def regra_ponto(resumo_path: Path, g1: float, g2: float, n1: int, n2: int, alfa: float,
                n_boot: int = 200) -> pd.DataFrame:
    """Regra de decisão num ponto: ajusta os testes da combinação (n1, n2, alfa) nos pontos
    de treino (a mesma divisão de ``executar``) e devolve a tabela de ``regra``."""
    resumo = pd.read_parquet(resumo_path)
    k0 = resumo[resumo["k"] == 0]
    pontos = k0[["g1", "g2"]].round(6).drop_duplicates().reset_index(drop=True)
    retido = mascara_retidos(k0, pontos, dividir_pontos(pontos))
    sel = (k0["n1"] == n1) & (k0["n2"] == n2) & np.isclose(k0["alfa"].astype(float), alfa)
    if not sel.any():
        raise ValueError(f"combinação ({n1}, {n2}) com alfa = {alfa} ausente do resumo")
    ajustes = ajustar_todos(k0[sel], retido[sel])
    return regra(ajustes, g1, g2, n1, n2, alfa, n_boot=n_boot)
