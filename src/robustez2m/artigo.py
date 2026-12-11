"""Dados do artigo: variáveis (``_variables.yml``), tabelas em markdown e figuras.

Tudo o que o texto do artigo cita como número sai daqui, calculado a partir do
código (catálogos de cenários, grade de Fleishman, constantes do metamodelo) ou
das saídas gravadas em ``saidas/``. O texto usa ``{{< var chave >}}`` e
``{{< include tabelas/x.md >}}``; nenhum número é digitado à mão.

As saídas da grade (``saidas/grade/resumo_*.parquet``) e das fronteiras
(``saidas/fronteira/*``) são lidas quando existem; na ausência delas as chaves
correspondentes simplesmente não são geradas.
"""

from __future__ import annotations

import json
import re
import shutil
from math import sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import binomtest

from . import cenarios, fleishman, fronteira, geradores, referencia, testes
from .analise import bradley, ic_nominal, poder_teorico_t_agrupado
from .geradores import Exponencial, LogNormal, Normal, Weibull
from .relatorio import base_concordancia

# Combinações listadas no texto de Silva e Ferreira (2002), seção Material e Métodos.
# A Tabela 1 publicada traz outro conjunto, lido de ``dados/``.
COMBINACOES_TEXTO_ARTIGO = [(5, 5), (5, 20), (5, 60), (20, 20), (60, 60)]
N_COMB_DECLARADO_ARTIGO = 6  # "foram simuladas 6 combinações" (mesma seção)
ROTULO_DIST = {"normal": "normal", "exponencial": "exponencial", "lognormal": "lognormal",
               "weibull": "Weibull"}
ROTULO_COLUNA = {"t_satt": "t(Satt)", "t_glmin": "t(Glmin)", "t_boot": "t(Boot)"}
FIGURAS_REPRODUCAO = ("figura1.png", "figura2.png", "achado3.png")
# figuras de fronteira que o artigo usa (as demais ficam só em saidas/fronteira)
FIGURAS_FRONTEIRA_ARTIGO = ("fig_fronteira_5x5_a0.05.png", "fig_fronteira_5x60_a0.05.png",
                            "fig_fronteira_60x60_a0.05.png")
LEITURA = ((5, 5, 0.05), (60, 60, 0.05))
ALFAS = (0.05, 0.01)


def _padroes(f) -> dict:
    """Valores padrão dos parâmetros de ``f`` (fonte única dos números do método)."""
    import inspect

    return {k: p.default for k, p in inspect.signature(f).parameters.items()
            if p.default is not inspect.Parameter.empty}


# ------------------------------------------------------------------ formatação
def num(x: float, casas: int = 2) -> str:
    """Decimal com vírgula e milhar com ponto (pt-BR)."""
    s = f"{x:,.{casas}f}"
    s = s.replace(",", "§").replace(".", ",").replace("§", ".")
    return "−" + s[1:] if s.startswith("-") else s  # sinal de menos tipográfico


def inteiro(n: int) -> str:
    return num(int(n), 0)


def pct(fracao: float, casas: int = 1) -> str:
    return num(100.0 * fracao, casas)


def pct_acc(fracao: float, casas: int = 1) -> str:
    """Como ``pct``, mas sem arredondar para 100 um valor menor que 1 (acurácias)."""
    while fracao < 1 and round(100.0 * fracao, casas) >= 100 and casas < 4:
        casas += 1
    return num(100.0 * fracao, casas)


def cientifico(x: float, casas: int = 1) -> str:
    """``1,9 × 10⁻⁹``."""
    m, e = f"{x:.{casas}e}".split("e")
    sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{m.replace('.', ',')} × 10{str(int(e)).translate(sup)}"


def par(n1: int, n2: int) -> str:
    return f"({n1}, {n2})"


def lista_pt(itens: list[str]) -> str:
    itens = list(itens)
    if not itens:
        return ""
    return itens[0] if len(itens) == 1 else ", ".join(itens[:-1]) + " e " + itens[-1]


def _md(cab: list[str], linhas: list[list[str]], alinhar: str | None = None,
        larguras: list[int] | None = None) -> str:
    """Tabela pipe; ``larguras`` (em traços) fixa a largura relativa das colunas no PDF."""
    al = alinhar or ("l" + "r" * (len(cab) - 1))
    lg = larguras or [3] * len(cab)
    sep = ["-" * w + ":" if a == "r" else ":" + "-" * w for a, w in zip(al, lg)]
    out = ["| " + " | ".join(cab) + " |", "|" + "|".join(sep) + "|"]
    out += ["| " + " | ".join(l) + " |" for l in linhas]
    return "\n".join(out) + "\n"


# ------------------------------------------------------------------ desenho (código)
def variaveis_desenho() -> dict[str, str]:
    v: dict[str, str] = {}
    reg = fleishman.regiao_viavel()
    viav = reg[reg.viavel]
    pontos = fleishman.pontos_grade()
    grade = cenarios.grade_fleishman()
    val = cenarios.validacao_externa()
    combs = cenarios.COMBINACOES
    pops_val = list(dict.fromkeys(b.pop.id for b in val))

    v["n_testes"] = inteiro(len(cenarios.TESTES_TODOS))
    v["n_testes_fase1"] = inteiro(len(cenarios.TESTES_FASE1))
    v["n_combinacoes"] = inteiro(len(combs))
    v["lista_combinacoes"] = lista_pt([par(*c) for c in combs])
    ks = grade[0].ks
    v["k_min"], v["k_max"], v["n_k"] = inteiro(min(ks)), inteiro(max(ks)), inteiro(len(ks))
    v["n_rep_grade"] = inteiro(grade[0].n_rep)
    v["B_grade"] = inteiro(grade[0].B)
    rep = cenarios.reproducao_artigo(1.0)
    v["n_rep_reproducao"] = inteiro(rep[0].n_rep)
    v["B_reproducao"] = inteiro(rep[0].B)
    v["n_blocos_reproducao"] = inteiro(len(rep))
    v["semente_raiz"] = str(cenarios.SEMENTE_RAIZ)
    v["media_pop"] = num(geradores.MEDIA, 0)
    v["desvio_pop"] = num(geradores.DESVIO, 0)
    v["cv_pop"] = num(100 * geradores.DESVIO / geradores.MEDIA, 0)
    v["yuen_corte"] = num(100 * _padroes(testes.p_yuen)["corte"], 0)

    rv = _padroes(fleishman.regiao_viavel)
    v["passo_g1"] = num(rv["passo_g1"], 2)
    v["passo_g2"] = num(rv["passo_g2"], 1)
    v["g1_max"] = num(float(reg.g1.max()), 0)
    v["g2_max"] = num(float(reg.g2.max()), 0)
    v["n_valores_g1"] = inteiro(reg.g1.nunique())
    v["n_pontos_candidatos"] = inteiro(len(reg))
    v["n_pontos_inviaveis"] = inteiro(int((~reg.viavel).sum()))
    v["n_pontos_viaveis"] = inteiro(len(pontos))
    v["n_nao_monotonos"] = inteiro(int((reg.viavel & ~reg.monotona).sum()))
    v["g2_min_viavel_simetrica"] = num(float(viav[viav.g1 == 0].g2.min()), 1)
    v["n_blocos_grade"] = inteiro(len(grade))
    v["n_populacoes_externas"] = inteiro(len(pops_val))
    ids_artigo = {p.id for p in (Normal(), Exponencial(), Weibull(2.0))}
    novas = [i for i in pops_val if i not in ids_artigo and not i.startswith("lognormal")]
    v["n_externas_novas"] = inteiro(len(novas))
    v["n_externas_artigo"] = inteiro(len(pops_val) - len(novas))
    v["n_blocos_validacao"] = inteiro(len(val))
    v["n_blocos_total"] = inteiro(len(grade) + len(val))

    # erro-padrão de uma taxa de 5% com as repetições da reprodução e da grade
    a5 = 0.05
    v["ep_taxa_reproducao"] = num(100 * sqrt(a5 * (1 - a5) / rep[0].n_rep), 2)
    v["ep_taxa_grade"] = num(100 * sqrt(a5 * (1 - a5) / grade[0].n_rep), 2)

    # metamodelo
    v["graus_spline"] = lista_pt([str(d) for d in fronteira.GRAUS])
    v["limite_dispersao"] = num(fronteira.LIMITE_DISPERSAO, 1)
    div = _padroes(fronteira.dividir_pontos)
    n_ret = int(fronteira.dividir_pontos(pd.DataFrame(pontos, columns=["g1", "g2"])).sum())
    v["n_retidos"] = inteiro(n_ret)
    v["n_treino"] = inteiro(len(pontos) - n_ret)
    v["frac_retidos"] = num(100 * div["frac"], 0)
    v["semente_retidos"] = str(div["semente"])
    v["n_alfas"] = inteiro(len(ALFAS))
    v["n_ajustes"] = inteiro(len(cenarios.TESTES_TODOS) * len(combs) * len(ALFAS))
    v["n_boot_banda"] = inteiro(_padroes(fronteira.banda_bootstrap)["n_boot"])
    mv = _padroes(fronteira.malha_viavel)
    v["passo_malha_g1"], v["passo_malha_g2"] = num(mv["passo_g1"], 2), num(mv["passo_g2"], 2)
    v["passo_fig_g1"], v["passo_fig_g2"] = num(fronteira.PASSO_FIG[0], 2), num(fronteira.PASSO_FIG[1], 1)
    for alfa in ALFAS:
        nome = num(100 * alfa, 0)
        lo, hi = bradley(alfa)
        v[f"bradley_lo_{nome}"] = num(100 * lo, 1)
        v[f"bradley_hi_{nome}"] = num(100 * hi, 1)
        lo, hi = ic_nominal(alfa)
        v[f"ic99_nominal_lo_{nome}"] = num(100 * lo, 2)
        v[f"ic99_nominal_hi_{nome}"] = num(100 * hi, 2)

    # distribuições do artigo no plano (γ1, γ2)
    ex, wb = Exponencial(), Weibull(2.0)
    v["exp_g1"], v["exp_g2"] = num(ex.assimetria, 0), num(ex.curtose, 0)
    v["weibull_g1"], v["weibull_g2"] = num(wb.assimetria, 2), num(wb.curtose, 2)
    from math import gamma

    v["weibull_forma"] = num(wb.forma, 0)
    v["banda_lo"] = num(100 * fronteira.NIVEIS_BANDA[0], 1)
    v["banda_hi"] = num(100 * fronteira.NIVEIS_BANDA[1], 1)
    v["weibull_sigma_eps"] = num(sqrt(gamma(2.0) - gamma(1.5) ** 2), 2)
    beta_cv = sqrt(np.log(1 + 0.1 ** 2))
    ln_cv = LogNormal(beta_cv)
    v["beta_cv10"] = num(beta_cv, 4)
    v["lognormal_cv10_g1"] = num(ln_cv.assimetria, 2)
    v["lognormal_cv10_g2"] = num(ln_cv.curtose, 2)

    # t crítico do achado 4 com n1 = n2 = 5
    n = 5
    v["t_crit_glmin_5x5"] = num(float(stats.t.ppf(0.975, n - 1)), 3)
    v["gl_glmin_5x5"] = inteiro(n - 1)
    v["gl_agrupado_5x5"] = inteiro(2 * n - 2)
    v["t_crit_agrupado_5x5"] = num(float(stats.t.ppf(0.975, 2 * n - 2)), 3)
    return v


def rotulo_populacao(p) -> str:
    """Nome da população com parâmetros em notação pt-BR (sem zeros supérfluos)."""
    def g(x):
        return num(float(x), 2).rstrip("0").rstrip(",")
    nome = type(p).__name__
    if nome == "TStudent":
        return f"t de Student (ν = {g(p.gl)})"
    if nome == "Gama":
        return f"gama (forma {g(p.forma)})"
    if nome == "Beta":
        return f"beta ({g(p.a)}; {g(p.b)})"
    if nome == "LogNormal":
        return f"lognormal (β = {g(p.beta)})"
    if nome == "Weibull":
        return f"Weibull (forma {g(p.forma)})"
    return nome.lower()


def tabela_externas(regiao: pd.DataFrame) -> str:
    linhas = []
    vistos = set()
    for b in cenarios.validacao_externa():
        p = b.pop
        if p.id in vistos:
            continue
        vistos.add(p.id)
        dentro = fronteira.dentro_do_dominio(p.assimetria, p.curtose, regiao)
        linhas.append([rotulo_populacao(p), num(p.assimetria, 2), num(p.curtose, 2),
                       "dentro" if dentro else "extrapolação"])
    return _md(["População", "γ₁", "γ₂", "Domínio"], linhas, "lrrl")


# ------------------------------------------------------------------ reprodução (fase 1)
def variaveis_reproducao(pasta: Path) -> tuple[dict[str, str], dict[str, str]]:
    v: dict[str, str] = {}
    tab: dict[str, str] = {}
    t1 = pd.read_csv(pasta / "tabela1.csv")
    t2 = pd.read_csv(pasta / "tabela2.csv")

    # achado 1: combinações do texto e da Tabela 1 publicada
    pub1 = referencia.tabela1()
    comb_tab = sorted({(int(a), int(b)) for a, b in zip(pub1.n1, pub1.n2)})
    texto = sorted(COMBINACOES_TEXTO_ARTIGO)
    uniao = sorted(set(comb_tab) | set(texto))
    v["n_comb_texto_artigo"] = inteiro(len(texto))
    v["n_comb_tabela_artigo"] = inteiro(len(comb_tab))
    v["n_comb_uniao"] = inteiro(len(uniao))
    v["n_comb_declarado_artigo"] = inteiro(N_COMB_DECLARADO_ARTIGO)
    v["comb_texto_artigo"] = lista_pt([par(*c) for c in texto])
    v["comb_tabela_artigo"] = lista_pt([par(*c) for c in comb_tab])
    v["comb_so_texto"] = lista_pt([par(*c) for c in texto if c not in comb_tab])
    v["comb_so_tabela"] = lista_pt([par(*c) for c in comb_tab if c not in texto])

    # concordância
    tudo = pd.concat([t1.assign(tabela="1"), t2.assign(tabela="2")], ignore_index=True)
    v["n_celulas_tabela1"] = inteiro(len(t1))
    v["n_celulas_tabela2"] = inteiro(len(t2))
    v["n_celulas_total"] = inteiro(len(tudo))
    v["n_concorda_total"] = inteiro(int(tudo.concorda.sum()))
    v["pct_concorda_total"] = pct(tudo.concorda.mean())
    base = base_concordancia()
    v["pct_concorda_esperada"] = pct(base)
    v["n_concorda_esperada"] = num(base * len(tudo), 1)
    v["z_99"] = num(float(stats.norm.ppf(0.995)), 3)
    linhas = []
    for d in ["normal", "exponencial", "lognormal", "weibull"]:
        a, b = t1[t1.dist == d], t2[t2.dist == d]
        linhas.append([ROTULO_DIST[d], f"{int(a.concorda.sum())}/{len(a)}",
                       f"{int(b.concorda.sum())}/{len(b)}",
                       num(float(np.sqrt((a.discrepancia ** 2).mean())), 2),
                       num(float(np.sqrt((b.discrepancia ** 2).mean())), 2)])
        v[f"concorda_t1_{d}"] = f"{int(a.concorda.sum())}/{len(a)}"
        v[f"concorda_t2_{d}"] = f"{int(b.concorda.sum())}/{len(b)}"
    linhas.append(["total", f"{int(t1.concorda.sum())}/{len(t1)}",
                   f"{int(t2.concorda.sum())}/{len(t2)}",
                   num(float(np.sqrt((t1.discrepancia ** 2).mean())), 2),
                   num(float(np.sqrt((t2.discrepancia ** 2).mean())), 2)])
    tab["concordancia"] = _md(
        ["Distribuição", "T1: dentro do IC", "T2: dentro do IC",
         "T1: REQM (p.p.)", "T2: REQM (p.p.)"], linhas)
    v["pct_concorda_t1"] = pct(t1.concorda.mean())
    v["pct_concorda_t2"] = pct(t2.concorda.mean())

    # normal, k = 0: quantas fora, e de qual coluna
    n0 = t1[t1.dist == "normal"]
    v["normal_t1_concorda"] = f"{int(n0.concorda.sum())}/{len(n0)}"
    fora = n0[~n0.concorda]
    v["normal_t1_fora"] = inteiro(len(fora))
    v["normal_t1_fora_glmin"] = inteiro(int((fora.coluna == "t_glmin").sum()))
    # t(Glmin) simulado como gl mínimo, sob a normal a 5% (k = 0): faixa
    g = n0[(n0.coluna == "t_glmin") & np.isclose(n0.alfa, 0.05)]
    v["glmin_normal5_sim_min"] = num(float(g.simulado.min()), 2)
    v["glmin_normal5_sim_max"] = num(float(g.simulado.max()), 2)
    v["glmin_normal5_pub_min"] = num(float(g.publicado.min()), 2)
    v["glmin_normal5_pub_max"] = num(float(g.publicado.max()), 2)
    v["glmin_normal5_sim_5x5"] = num(float(g[(g.n1 == 5) & (g.n2 == 5)].simulado.iloc[0]), 2)
    gmax = g.loc[g.simulado.idxmax()]
    v["glmin_normal5_sim_max_comb"] = par(int(gmax.n1), int(gmax.n2))

    # divergências não explicadas: exponencial na T2, sobretudo t(Boot)
    ex2 = t2[t2.dist == "exponencial"]
    v["exp_t2_n"] = inteiro(len(ex2))
    v["exp_t2_fora"] = inteiro(int((~ex2.concorda).sum()))
    v["exp_t2_fora_manly"] = inteiro(int((~ex2.concorda & (ex2.coluna == "t_boot")).sum()))
    ce = ex2[(ex2.n1 == 5) & (ex2.n2 == 20) & (ex2.k == 1) & np.isclose(ex2.alfa, 0.01)
             & (ex2.coluna == "t_boot")].iloc[0]
    v["exp_manly_ex_sim"] = num(float(ce.simulado), 2)
    v["exp_manly_ex_pub"] = num(float(ce.publicado), 2)

    # achado 4: empates publicados t(Satt) = t(Glmin) na normal a 5%
    w = pub1[(pub1.dist == "normal") & np.isclose(pub1.alfa, 0.05)].pivot_table(
        index=["n1", "n2"], columns="coluna", values="valor")
    v["pub_satt_5x5"] = num(float(w.loc[(5, 5), "t_satt"]), 2)
    v["pub_glmin_5x5"] = num(float(w.loc[(5, 5), "t_glmin"]), 2)
    v["pub_satt_5x20"] = num(float(w.loc[(5, 20), "t_satt"]), 2)
    v["pub_glmin_5x20"] = num(float(w.loc[(5, 20), "t_glmin"]), 2)
    iguais = w[(w.index.get_level_values(0) == w.index.get_level_values(1))
               & np.isclose(w.t_satt, w.t_glmin)]
    v["comb_empate_satt_glmin"] = lista_pt([par(int(a), int(b)) for a, b in iguais.index])
    v["n_comb_empate_satt_glmin"] = inteiro(len(iguais))
    # padrão de sinais no publicado (n1 = n2, sem lognormal)
    pub = pd.concat([referencia.tabela1(), referencia.tabela2()], ignore_index=True)
    p = pub[(pub.n1 == pub.n2) & (pub.dist != "lognormal") & pub.coluna.isin(["t_satt", "t_glmin"])]
    ww = p.pivot_table(index=["n1", "n2", "k", "dist", "alfa"], columns="coluna", values="valor")
    dif = ww.t_glmin - ww.t_satt
    menor, maior = int((dif < 0).sum()), int((dif > 0).sum())
    v["sinal_n"] = inteiro(len(ww))
    v["sinal_menor"] = inteiro(menor)
    v["sinal_maior"] = inteiro(maior)
    v["sinal_igual"] = inteiro(int((dif == 0).sum()))
    v["sinal_p"] = cientifico(binomtest(menor, menor + maior, 0.5).pvalue)

    a4 = pd.read_csv(pasta / "achado4.csv")
    s = a4[a4.amostra == "sem celulas incoerentes"]
    nomes_cand = {"t_clas": "t clássico", "t_satt": "t de Welch–Satterthwaite",
                  "t_min": "t com gl mínimo"}
    linhas = []
    for sub in ["n1=n2", "n1≠n2"]:
        for col in ["t_satt", "t_glmin"]:
            for cand in ["t_clas", "t_satt", "t_min"]:
                r = s[(s.subconjunto == sub) & (s.coluna == col) & (s.candidato == cand)].iloc[0]
                linhas.append([sub.replace("n1", "n₁").replace("n2", "n₂"),
                               ROTULO_COLUNA[col], nomes_cand[cand],
                               f"{int(r.n_concorda)}/{int(r.n_celulas)}", num(r.rmse, 2)])
                chave = f"a4_{'igual' if sub == 'n1=n2' else 'dif'}_{col}_{cand}"
                v[chave + "_conc"] = f"{int(r.n_concorda)}/{int(r.n_celulas)}"
                v[chave + "_rmse"] = num(r.rmse, 2)
    tab["achado4"] = _md(["Subconjunto", "Coluna publicada", "Candidato",
                          "Dentro do IC", "REQM (p.p.)"], linhas, "lllrr")
    comp = a4[(a4.amostra == "completa") & (a4.subconjunto == "todas") & (a4.coluna == "t_glmin")
              & (a4.candidato == "t_clas")].iloc[0]
    semi = s[(s.subconjunto == "todas") & (s.coluna == "t_glmin") & (s.candidato == "t_clas")].iloc[0]
    v["a4_rmse_com_incoerente"] = num(comp.rmse, 2)
    v["a4_rmse_sem_incoerente"] = num(semi.rmse, 2)

    # achado 5: Tabela 2, normal, (5, 5), k = 4
    c5 = t2[(t2.dist == "normal") & (t2.n1 == 5) & (t2.n2 == 5) & (t2.k == 4)]
    linhas = []
    for col in ["t_satt", "t_glmin", "t_boot"]:
        lin = [ROTULO_COLUNA[col]]
        for alfa in (0.05, 0.01):
            r = c5[(c5.coluna == col) & np.isclose(c5.alfa, alfa)].iloc[0]
            lin += [num(r.publicado, 2), num(r.simulado, 2), num(r.teorico, 2)]
            sufixo = "5" if alfa == 0.05 else "1"
            v[f"a5_{col}_pub_{sufixo}"] = num(r.publicado, 2)
            v[f"a5_{col}_sim_{sufixo}"] = num(r.simulado, 2)
        linhas.append(lin)
    tab["achado5"] = _md(["Coluna", "5%: publicado", "5%: simulado", "5%: teórico",
                          "1%: publicado", "1%: simulado", "1%: teórico"], linhas)
    v["a5_teorico_1"] = num(poder_teorico_t_agrupado(5, 5, 4, 0.01) * 100, 2)
    v["a5_teorico_5"] = num(poder_teorico_t_agrupado(5, 5, 4, 0.05) * 100, 2)
    v["a5_gl"] = inteiro(5 + 5 - 2)
    out = t2[(t2.dist != "normal") & (t2.n1 == 5) & (t2.n2 == 5) & (t2.k == 4)
             & np.isclose(t2.alfa, 0.01)]
    v["a5_outras_pub_1_min"] = num(float(out.publicado.min()), 2)
    v["a5_outras_pub_1_max"] = num(float(out.publicado.max()), 2)
    a5_1 = c5[np.isclose(c5.alfa, 0.01)]
    v["a5_concorda_1"] = f"{int(a5_1.concorda.sum())}/{len(a5_1)}"

    # achado 3: β da lognormal
    a3 = pd.read_csv(pasta / "achado3.csv")
    cj = a3[(a3.mapa == "primario") & (a3.curva == "conjunta")]
    best = cj.loc[cj.sse.idxmin()]
    beta = float(best.beta)
    v["beta_lognormal"] = num(beta, 2)
    v["n_celulas_lognormal"] = inteiro(int(best.n_celulas))
    ln = LogNormal(beta)
    v["lognormal_g1"] = num(ln.assimetria, 1)
    v["lognormal_g2"] = num(ln.curtose, 0)
    v["sse_conjunto"] = num(float(best.sse), 1)
    t1c = a3[(a3.mapa == "primario") & (a3.curva == "tabela1")]
    t2c = a3[(a3.mapa == "primario") & (a3.curva == "tabela2")]
    v["beta_tabela1"] = num(float(t1c.loc[t1c.sse.idxmin()].beta), 2)
    v["beta_tabela2"] = num(float(t2c.loc[t2c.sse.idxmin()].beta), 2)
    v["n_betas_varridos"] = inteiro(cj.beta.nunique())
    v["beta_varredura_min"] = num(float(cj.beta.min()), 2)
    v["beta_varredura_max"] = num(float(cj.beta.max()), 2)
    # piso de ruído, faixa e desvio: da tabela do achado3.md (gerada por código)
    md = (pasta / "achado3.md").read_text(encoding="utf-8")
    m = re.search(r"\| primario \| conjunta[^|]*\| (\d+) \| ([\d,]+) \| ([\d,]+) \| ([\d,]+) \| "
                  r"([\d,]+) \| ([\d,]+) a ([\d,]+)", md)
    if m:
        f = lambda s_: float(s_.replace(",", "."))  # noqa: E731
        piso = f(m.group(4))
        v["piso_ruido_conjunto"] = num(piso, 1)
        v["beta_faixa_lo"] = m.group(6)
        v["beta_faixa_hi"] = m.group(7)
    m2 = re.search(r"No β\* conjunto o SSE \([\d,]+\) é ([\d,]+) vezes o piso de ruído "
                   r"\([\d,]+\), ou ([\d,]+) dp acima dele", md)
    if m2:
        v["razao_sse_piso"] = m2.group(1)
        v["dp_acima_piso"] = m2.group(2)
    # taxas publicadas lognormal que pedem β grande
    pl = pub1[(pub1.dist == "lognormal") & np.isclose(pub1.alfa, 0.05)]
    v["pub_lognormal_5x5_satt"] = num(float(pl[(pl.n1 == 5) & (pl.n2 == 5) & (pl.coluna == "t_satt")].valor.iloc[0]), 2)
    v["pub_lognormal_5x20_glmin"] = num(float(pl[(pl.n1 == 5) & (pl.n2 == 20) & (pl.coluna == "t_glmin")].valor.iloc[0]), 2)
    lt1 = t1[t1.dist == "lognormal"]
    lt2 = t2[t2.dist == "lognormal"]
    v["lognormal_concorda_t1"] = f"{int(lt1.concorda.sum())}/{len(lt1)}"
    v["lognormal_concorda_t2"] = f"{int(lt2.concorda.sum())}/{len(lt2)}"
    return v, tab


# ------------------------------------------------------------------ grade e fronteiras (fase 2/3)
def variaveis_grade(pasta: Path) -> dict[str, str]:
    """Chaves dos resumos da grade, se existirem."""
    v: dict[str, str] = {}
    for nome, prefixo in (("resumo_grade.parquet", "grade"), ("resumo_validacao.parquet", "validacao")):
        arq = pasta / nome
        if not arq.exists():
            continue
        r = pd.read_parquet(arq)
        v[f"{prefixo}_n_blocos_simulados"] = inteiro(r["bloco_id"].nunique())
        v[f"{prefixo}_n_rep_simulado"] = inteiro(int(r["n_rep"].max()))
        if prefixo == "grade":
            k0 = r[r["k"] == 0]
            v["grade_n_pontos_simulados"] = inteiro(len(k0[["g1", "g2"]].round(6).drop_duplicates()))
    return v


def _rot(t: str) -> str:
    return fronteira.TESTES_ROTULOS.get(t, t)


SIGLAS = {"t_clas": "t clás.", "t_satt": "Welch", "t_min": "gl mín.", "manly": "Manly",
          "perm": "perm.", "yuen": "Yuen", "yuen_boot": "Yuen-B", "wmw": "WMW", "bm": "BM"}


def _sufixo_alfa(alfa: float) -> str:
    return str(int(round(alfa * 100)))


def tabela_leitura_artigo(texto: str) -> str:
    """Reescreve a tabela de leitura de ``fronteira`` numa linha por ponto (γ₁, γ₂) viável.

    Colunas: γ₁, γ₂ e um teste por coluna (siglas de ``SIGLAS``). A célula traz o poder
    observado em k = 2 (%) quando o teste é robusto no ponto, e "·" quando não é.
    """
    secoes = re.split(r"^## ", texto, flags=re.M)
    poder = next(s_ for s_ in secoes if s_.startswith("Poder"))
    linhas_tab = [l for l in poder.splitlines() if l.startswith("|")]
    cab = [c.strip() for c in linhas_tab[0].strip("|").split("|")]
    g2s = cab[1:]
    saida = []
    for l in linhas_tab[2:]:
        cel = [c.strip() for c in l.strip("|").split("|")]
        g1, valores = cel[0], cel[1:]
        for g2, c in zip(g2s, valores):
            if c == "—":
                continue
            pods = {}
            if c != "nenhum":
                for parte in c.split(";"):
                    t, val = parte.strip().rsplit(" ", 1)
                    pods[t] = val.rstrip("%")
            saida.append([g1, num(float(g2.replace(",", ".")), 0)]
                         + [pods.get(t, "·") for t in SIGLAS])
    return _md(["γ₁", "γ₂"] + list(SIGLAS.values()), saida)


def variaveis_postos(n1: int = 5, n2: int = 5) -> dict[str, str]:
    """Tamanho exato do WMW assintótico e do Brunner–Munzel por enumeração dos postos.

    Sob H0 com populações contínuas idênticas, as C(n1+n2, n1) alocações de postos são
    equiprováveis e as duas estatísticas só dependem delas: o tamanho não depende da forma.
    """
    import itertools
    from math import comb

    n = n1 + n2
    x, y = [], []
    for c in itertools.combinations(range(n), n1):
        x.append(c)
        y.append(sorted(set(range(n)) - set(c)))
    x, y = np.array(x, float), np.array(y, float)
    pw, pb = testes.p_wmw(x, y), testes.p_brunner_munzel(x, y)
    nome = f"{n1}x{n2}"
    v = {f"n_alocacoes_{nome}": inteiro(comb(n, n1)),
         f"wmw_pmin_{nome}": num(100 * float(pw.min()), 2),
         f"bm_p_separacao_{nome}": num(100 * 2 / comb(n, n1), 2)}
    for alfa in ALFAS:
        sx = _sufixo_alfa(alfa)
        v[f"wmw_tam_exato_{nome}_a{sx}"] = num(100 * float((pw <= alfa).mean()), 2)
        v[f"bm_tam_exato_{nome}_a{sx}"] = num(100 * float((pb <= alfa).mean()), 2)
    return v


def variaveis_resumo_k0(arq: Path) -> dict[str, str]:
    """Faixas das taxas observadas em k = 0 na grade (por teste, combinação e α)."""
    v: dict[str, str] = {}
    if not arq.exists():
        return v
    r = pd.read_parquet(arq)
    k0 = r[r["k"] == 0]
    for (t, n1, n2, alfa), g in k0.groupby(["teste", "n1", "n2", "alfa"]):
        ch = f"{t}_{n1}x{n2}_a{_sufixo_alfa(alfa)}"
        taxa = g["n_rej"] / g["n_rep"]
        v[f"taxa_min_{ch}"] = pct(float(taxa.min()), 2)
        v[f"taxa_max_{ch}"] = pct(float(taxa.max()), 2)
        v[f"n_rej_total_{ch}"] = inteiro(int(g["n_rej"].sum()))
        v[f"n_pontos_{ch}"] = inteiro(len(g))
        v[f"n_obs_abaixo_{ch}"] = inteiro(int((taxa < 0.5 * alfa).sum()))
        v[f"n_obs_acima_{ch}"] = inteiro(int((taxa > 1.5 * alfa).sum()))
        abaixo = taxa[taxa < 0.5 * alfa]
        if len(abaixo):
            v[f"taxa_max_abaixo_{ch}"] = pct(float(abaixo.max()), 2)
    return v


def _lista_erros(d: pd.DataFrame) -> str:
    """"Yuen em (5, 20) a 5%" para cada linha (teste, n1, n2, alfa), na ordem dos testes."""
    ordem = {t: i for i, t in enumerate(fronteira.TESTES_ROTULOS)}
    d = d.assign(_o=d["teste"].map(ordem)).sort_values(["_o", "n1", "n2", "alfa"])
    return lista_pt([f"{_rot(r.teste)} em {par(int(r.n1), int(r.n2))} a {num(100 * r.alfa, 0)}%"
                     for r in d.itertuples()])


def _pop_externa(pid: str):
    return next((b_.pop for b_ in cenarios.validacao_externa() if b_.pop.id == pid), None)


def variaveis_fronteira(pasta: Path) -> tuple[dict[str, str], dict[str, str], list[Path]]:
    """Chaves, tabelas e figuras de ``saidas/fronteira``; vazio se a pasta não existir."""
    v: dict[str, str] = {}
    tab: dict[str, str] = {}
    figs: list[Path] = []
    if not pasta.exists():
        return v, tab, figs

    def total(arq: Path, prefixo: str):
        if not arq.exists():
            return None
        a = pd.read_csv(arq)
        t = a[a["nivel"] == "total"]
        if len(t):
            r = t.iloc[0]
            v[f"{prefixo}_n"] = inteiro(int(r["n"]))
            v[f"{prefixo}_estrita"] = pct_acc(float(r["acuracia_estrita"]))
            v[f"{prefixo}_tolerante"] = pct_acc(float(r["acuracia_tolerante"]))
        return a

    acc_ret = total(pasta / "acuracias_retidos.csv", "acuracia_retidos")
    acc_ext = total(pasta / "acuracias_externas.csv", "acuracia_externa")
    for acc, pref in ((acc_ret, "acc_ret"), (acc_ext, "acc_ext")):
        if acc is None:
            continue
        for _, r in acc[acc["nivel"].isin(["combinacao", "alfa", "teste"])].iterrows():
            chave = str(r["chave"]).replace(".", "")
            v[f"{pref}_{chave}_estrita"] = pct_acc(float(r["acuracia_estrita"]))
            v[f"{pref}_{chave}_tolerante"] = pct_acc(float(r["acuracia_tolerante"]))
    if acc_ret is not None:
        r = acc_ret[acc_ret["nivel"] == "teste"].set_index("chave")
        e = acc_ext[acc_ext["nivel"] == "teste"].set_index("chave") if acc_ext is not None else None
        linhas = []
        for t in fronteira.TESTES_ROTULOS:
            if t not in r.index:
                continue
            lin = [_rot(t), pct_acc(r.loc[t, "acuracia_estrita"]), pct_acc(r.loc[t, "acuracia_tolerante"])]
            if e is not None and t in e.index:
                lin += [pct_acc(e.loc[t, "acuracia_estrita"]), pct_acc(e.loc[t, "acuracia_tolerante"])]
            else:
                lin += ["—", "—"]
            linhas.append(lin)
        tab["acuracia_testes"] = _md(
            ["Teste", "Retidos: estrita (%)", "Retidos: tolerante (%)",
             "Externas: estrita (%)", "Externas: tolerante (%)"], linhas)

    vr = pasta / "validacao_retidos.csv"
    if vr.exists():
        d = pd.read_csv(vr)
        err = d[~d["acerto_tolerante"].astype(bool)]
        v["n_erros_tol_retidos"] = inteiro(len(err))
        v["erros_tol_retidos"] = _lista_erros(err) if len(err) else "nenhum"
        perm = d[d["teste"] == "perm"] if "perm" in set(d["teste"]) else d.iloc[0:0]
        v["perm_n_retidos_fora_estrito"] = inteiro(int((~perm["acerto_estrito"].astype(bool)).sum()))

    ve = pasta / "validacao_externa.csv"
    if ve.exists():
        d = pd.read_csv(ve)
        pops = d.drop_duplicates("populacao")
        v["n_externas_dentro"] = inteiro(int((pops["dominio"] == "dentro").sum()))
        v["n_externas_extrapolacao"] = inteiro(int((pops["dominio"] == "extrapolacao").sum()))
        dentro = d[d["dominio"] == "dentro"]
        erros = dentro[~dentro["acerto_tolerante"].astype(bool)]
        v["n_erros_externos"] = inteiro(len(erros))
        if len(erros) == 1:
            r = erros.iloc[0]
            pop = _pop_externa(r["populacao"])
            lim = bradley(float(r["alfa"]))
            v["erro_ext_populacao"] = rotulo_populacao(pop) if pop else str(r["populacao"])
            v["erro_ext_teste"] = _rot(r["teste"])
            v["erro_ext_comb"] = par(int(r["n1"]), int(r["n2"]))
            v["erro_ext_alfa"] = num(100 * r["alfa"], 0)
            v["erro_ext_obs"] = pct(float(r["taxa_obs"]), 2)
            v["erro_ext_lo"] = pct(float(r["ic99_lo"]), 2)
            v["erro_ext_hi"] = pct(float(r["ic99_hi"]), 2)
            v["erro_ext_prev"] = pct(float(r["taxa_prev"]), 2)
            v["erro_ext_limite"] = pct(lim[1], 1)
            v["erro_ext_dist_prev"] = num(100 * (lim[1] - r["taxa_prev"]), 2)
            # diferença entre os valores como aparecem no texto (duas casas)
            v["erro_ext_dist_ic"] = num(round(100 * r["ic99_lo"], 2) - round(100 * r["taxa_prev"], 2), 2)
            v["erro_ext_classe_obs"] = str(r["classe_obs"])
            v["erro_ext_classe_prev"] = str(r["classe_prev"])
        for r in d[d["populacao"] == "exponencial"].itertuples():
            v[f"ext_exp_{r.teste}_{r.n1}x{r.n2}_a{_sufixo_alfa(r.alfa)}"] = pct(float(r.taxa_obs), 2)
        fora = d[d["dominio"] == "extrapolacao"]
        nomes = []
        for pid, g in fora.groupby("populacao"):
            pop = _pop_externa(pid)
            chave = type(pop).__name__.lower() if pop else re.sub(r"\W+", "_", str(pid))
            nomes.append(rotulo_populacao(pop) if pop else str(pid))
            v[f"extrap_{chave}_n"] = inteiro(len(g))
            v[f"extrap_{chave}_estrita"] = pct(float(g["acerto_estrito"].mean()))
            v[f"extrap_{chave}_tolerante"] = pct(float(g["acerto_tolerante"].mean()))
            v[f"extrap_{chave}_prev_extrema"] = inteiro(int(((g["taxa_prev"] < 1e-6)
                                                            | (g["taxa_prev"] > 1 - 1e-6)).sum()))
        v["extrap_populacoes"] = lista_pt(nomes)
        for pid, g in fora.groupby("populacao"):
            pop = _pop_externa(pid)
            chave = type(pop).__name__.lower() if pop else re.sub(r"\W+", "_", str(pid))
            err = g[~g["acerto_tolerante"].astype(bool)]
            v[f"extrap_{chave}_n_erros_tol"] = inteiro(len(err))
            v[f"extrap_{chave}_erros_tol"] = _lista_erros(err) if len(err) else "nenhum"
        linhas = [[rotulo_populacao(_pop_externa(r.populacao)) if _pop_externa(r.populacao)
                   else str(r.populacao), _rot(r.teste), par(int(r.n1), int(r.n2)), num(100 * r.alfa, 0),
                   num(100 * r.taxa_obs, 2), f"[{num(100 * r.ic99_lo, 2)}; {num(100 * r.ic99_hi, 2)}]",
                   num(100 * r.taxa_prev, 2), str(r.classe_obs), str(r.classe_prev)]
                  for r in erros.sort_values(["populacao", "teste", "n1", "n2", "alfa"]).itertuples()]
        tab["erros_externos"] = _md(
            ["População", "Teste", "(n₁, n₂)", "α (%)", "Obs. (%)", "IC 99% (%)",
             "Prev. (%)", "Classe obs.", "Classe prev."], linhas, "lllrrrrll",
            [16, 6, 8, 6, 7, 13, 7, 8, 8]) \
            if linhas else "Nenhum erro tolerante nas populações externas dentro do domínio.\n"

    aj = pasta / "ajustes.csv"
    if aj.exists():
        a = pd.read_csv(aj)
        v["n_ajustes_feitos"] = inteiro(len(a))
        v["n_ajustes_aviso"] = inteiro(int(((a["aviso"].astype("string").fillna("") != "")
                                            | ~a["convergiu"].astype(bool)).sum()))
        v["n_ajustes_nao_convergiu"] = inteiro(int((~a["convergiu"].astype(bool)).sum()))
        n_quase = int((a["dispersao"] > fronteira.LIMITE_DISPERSAO).sum())
        v["n_ajustes_quase"] = inteiro(n_quase)
        lim_d = num(fronteira.LIMITE_DISPERSAO, 1)
        v["frase_quase"] = (
            f"nenhum ajuste apresentou dispersão de Pearson acima de {lim_d}, e a escala "
            "quase-binomial não foi necessária" if n_quase == 0 else
            f"em {inteiro(n_quase)} {'ajuste' if n_quase == 1 else 'ajustes'} a dispersão "
            f"de Pearson excedeu {lim_d}, e a escala quase-binomial foi adotada")
        for dd in fronteira.GRAUS:
            v[f"n_ajustes_d{dd}"] = inteiro(int((a["df"] == dd).sum()))
        if "robusto" in a.columns:
            combs = sorted({(int(x), int(y)) for x, y in zip(a["n1"], a["n2"])})
            for alfa in sorted(a["alfa"].unique(), reverse=True):
                sx = _sufixo_alfa(alfa)
                aa = a[np.isclose(a["alfa"], alfa)]
                linhas = []
                sempre = []
                for t in fronteira.TESTES_ROTULOS:
                    st = aa[aa["teste"] == t]
                    if not len(st):
                        continue
                    lin = [_rot(t)]
                    for n1, n2 in combs:
                        r = st[(st["n1"] == n1) & (st["n2"] == n2)].iloc[0]
                        ch = f"{t}_{n1}x{n2}_a{sx}"
                        for col, nome in (("robusto", "rob"), ("liberal", "lib"),
                                          ("conservador", "con")):
                            v[f"frac_{nome}_{ch}"] = pct(float(r[col]))
                        marca = ("l" if round(100 * r["liberal"], 1) > 0 else "") + ("c" if round(100 * r["conservador"], 1) > 0 else "")
                        lin.append(pct(float(r["robusto"])) + (f" {marca}" if marca else ""))
                    if (st["robusto"] >= 1.0).all():
                        sempre.append(_rot(t))
                    linhas.append(lin)
                tab[f"fracoes_a{sx}"] = _md(["Teste"] + [par(*c) for c in combs], linhas)
                v[f"testes_sempre_robustos_a{sx}"] = lista_pt(sempre) if sempre else "nenhum"
                v[f"n_testes_sempre_robustos_a{sx}"] = inteiro(len(sempre))
            todos = [c for c in combs
                     if (a[(a["n1"] == c[0]) & (a["n2"] == c[1])]["robusto"] >= 1.0).all()]
            v["combs_todos_robustos"] = lista_pt([par(*c) for c in todos]) if todos else "nenhuma"
            for t in fronteira.TESTES_ROTULOS:
                for alfa in sorted(a["alfa"].unique()):
                    st = a[(a["teste"] == t) & np.isclose(a["alfa"], alfa)]
                    lib = [par(int(r.n1), int(r.n2)) for r in st.itertuples() if r.liberal >= 1.0]
                    v[f"combs_liberal_total_{t}_a{_sufixo_alfa(alfa)}"] = (
                        lista_pt(lib) if lib else "nenhuma")
            deg = a[~a["convergiu"].astype(bool)]
            if len(deg):
                r = deg.iloc[0]
                v["ajuste_degenerado"] = f"{_rot(r['teste'])} em {par(int(r['n1']), int(r['n2']))} a {num(100 * r['alfa'], 0)}%"

    se = pasta / "sensibilidade.csv"
    if se.exists():
        s = pd.read_csv(se)
        v["sens_max_delta_taxa"] = num(100 * float(s["max_abs_delta_taxa"].max()), 2)
        v["sens_mediana_delta_taxa"] = num(100 * float(s["max_abs_delta_taxa"].median()), 2)
        r = s.loc[s["max_abs_delta_taxa"].idxmax()]
        v["sens_max_teste"] = _rot(r["teste"])
        v["sens_max_comb"] = par(int(r["n1"]), int(r["n2"]))
        v["sens_max_alfa"] = num(100 * r["alfa"], 0)
        v["sens_n_nao_monotonos_treino"] = inteiro(int(s["n_nao_monotonos"].max()))
        v["sens_n_ajustes_delta_menor_1pp"] = inteiro(int((s["max_abs_delta_taxa"] < 0.01).sum()))
        v["sens_n_ajustes_delta_1pp_ou_mais"] = inteiro(int((s["max_abs_delta_taxa"] >= 0.01).sum()))
        quedas = s[s["delta_acuracia_retidos"] <= -0.03].sort_values("delta_acuracia_retidos")
        v["sens_quedas_3pp"] = lista_pt([
            f"{_rot(r.teste)} em {par(int(r.n1), int(r.n2))} a {num(100 * r.alfa, 0)}% "
            f"({num(100 * r.delta_acuracia_retidos, 1)})" for r in quedas.itertuples()]) or "nenhum"
        v["sens_n_quedas_3pp"] = inteiro(len(quedas))
        v["sens_n_ajustes"] = inteiro(len(s))
        if s["delta_acuracia_retidos"].notna().any():
            r = s.loc[s["delta_acuracia_retidos"].idxmin()]
            v["sens_min_acc_teste"] = _rot(r["teste"])
            v["sens_min_acc_comb"] = par(int(r["n1"]), int(r["n2"]))
            v["sens_min_acc_alfa"] = num(100 * r["alfa"], 0)
            v["sens_min_acc_delta_taxa"] = num(100 * float(r["max_abs_delta_taxa"]), 2)
            v["sens_n_ajustes_acc_igual"] = inteiro(int((s["delta_acuracia_retidos"].abs() < 1e-12).sum()))
        dacc = s["delta_acuracia_retidos"].dropna()
        if len(dacc):
            v["sens_min_delta_acuracia"] = num(100 * float(dacc.min()), 1)
            v["sens_max_delta_acuracia"] = num(100 * float(dacc.max()), 1)

    for n1, n2, alfa in LEITURA:
        arq = pasta / f"tabela_leitura_{n1}x{n2}_a{alfa:g}.md"
        if arq.exists():
            texto = arq.read_text(encoding="utf-8")
            tab[f"leitura_{n1}x{n2}_a{_sufixo_alfa(alfa)}"] = tabela_leitura_artigo(texto)
    figs = [pasta / f for f in FIGURAS_FRONTEIRA_ARTIGO if (pasta / f).exists()]
    return v, tab, figs


# ------------------------------------------------------------------ escrita
def escrever_variaveis(v: dict[str, str], caminho: Path) -> None:
    linhas = ["# Gerado por `robustez2m artigo-dados`; não editar à mão."]
    linhas += [f"{k}: {json.dumps(str(v[k]), ensure_ascii=False)}" for k in sorted(v)]
    caminho.write_text("\n".join(linhas) + "\n", encoding="utf-8")


def gerar(saida: Path, raiz: Path = Path(".")) -> dict[str, str]:
    """Grava ``_variables.yml``, ``tabelas/*.md`` e ``figuras/*.png`` em ``saida``."""
    raiz, saida = Path(raiz), Path(saida)
    rep, grade, fr = raiz / "saidas/reproducao", raiz / "saidas/grade", raiz / "saidas/fronteira"
    (saida / "tabelas").mkdir(parents=True, exist_ok=True)
    (saida / "figuras").mkdir(parents=True, exist_ok=True)

    v = variaveis_desenho()
    v_rep, tab = variaveis_reproducao(rep)
    v.update(v_rep)
    v.update(variaveis_grade(grade))
    v.update(variaveis_resumo_k0(grade / "resumo_grade.parquet"))
    v.update(variaveis_postos(5, 5))
    regiao = pd.read_csv(grade / "regiao_viavel.csv")
    tab["externas"] = tabela_externas(regiao)
    dom = [fronteira.dentro_do_dominio(p.assimetria, p.curtose, regiao)
           for p in dict((b.pop.id, b.pop) for b in cenarios.validacao_externa()).values()]
    v["n_externas_dominio"] = inteiro(sum(dom))
    v["n_externas_fora_dominio"] = inteiro(len(dom) - sum(dom))
    v_fr, tab_fr, figs = variaveis_fronteira(fr)
    v.update(v_fr)
    tab.update(tab_fr)

    escrever_variaveis(v, saida / "_variables.yml")
    for nome, texto in tab.items():
        (saida / "tabelas" / f"{nome}.md").write_text(texto, encoding="utf-8")
    for velha in (saida / "figuras").glob("fig_fronteira_*.png"):
        if velha.name not in FIGURAS_FRONTEIRA_ARTIGO:
            velha.unlink()
    copiar = [grade / "regiao_viavel.png"] + [rep / f for f in FIGURAS_REPRODUCAO] + figs
    for arq in copiar:
        if arq.exists():
            shutil.copy2(arq, saida / "figuras" / arq.name)
    return v
