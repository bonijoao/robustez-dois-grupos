"""Relatório da reprodução: Tabelas 1 e 2, Figuras 1 e 2 (simulado x publicado)."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from math import sqrt  # noqa: E402

from scipy.stats import binomtest, norm  # noqa: E402

from . import analise, execucao, referencia  # noqa: E402
from .formato import virgula_nos_eixos  # noqa: E402

# Mapeamento nominal (primário): cada coluna publicada vai ao teste de mesmo nome.
MAPA_PRIMARIO = {"t_satt": "t_satt", "t_glmin": "t_min", "t_boot": "manly"}
# Mapeamento alternativo: t(Satt) e t(Glmin) = t agrupado (hipótese da especificação).
MAPA_ALTERNATIVO = {"t_satt": "t_clas", "t_glmin": "t_clas", "t_boot": "manly"}
MAPA_PADRAO = MAPA_PRIMARIO
ORDEM_DIST = ["normal", "exponencial", "lognormal", "weibull"]
N_REP_ARTIGO = 2000
LIMITE_INCOERENTE = 10.0
_NOME_DIST = {"normal": "normal", "exponencial": "exponencial", "lognormal": "lognormal",
              "weibull": "Weibull"}
_NOME_MAPA = {"primario": "nominal", "alternativo": "alternativo"}
_ROTULO = {"t_satt": "t(Satt)", "t_glmin": "t(Glmin)", "t_boot": "t(Boot)",
           "t_min": "t(Glmin)", "manly": "t(Boot)"}


def br(x: float, d: int = 2) -> str:
    """Número com vírgula decimal (para a prosa dos relatórios)."""
    return f"{x:.{d}f}".replace(".", ",")


def brs(x: float, d: int = 2) -> str:
    """Como ``br``, com sinal explícito."""
    return f"{x:+.{d}f}".replace(".", ",")


def base_concordancia(conf: float = 0.99) -> float:
    """Fração esperada de células dentro do IC do *publicado* quando as taxas verdadeiras
    são idênticas: a diferença de duas estimativas independentes tem desvio sqrt(2) vezes
    o de uma, logo P(|Z| < z/sqrt(2)) com z o quantil bilateral do IC."""
    z = float(norm.ppf(1 - (1 - conf) / 2))
    return float(2 * norm.cdf(z / sqrt(2)) - 1)


def texto_base_concordancia(n: int | None = None, conf: float = 0.99) -> str:
    """Parágrafo da linha de base de concordância (números calculados)."""
    z = float(norm.ppf(1 - (1 - conf) / 2))
    b = base_concordancia(conf)
    esperado = f", ou seja, cerca de {br(b * n, 1)} de {n} células" if n else ""
    return (f"Linha de base: o critério confronta o valor simulado apenas com o IC de "
            f"{conf:.0%} do valor publicado. Mesmo com taxas verdadeiras idênticas, a diferença "
            f"entre duas estimativas independentes tem desvio √2 vezes o de uma, e só cerca de "
            f"{br(100 * b, 1)}% das células cairia dentro do IC (|Z| < {br(z, 3)}/√2)"
            f"{esperado}. Uma concordância de {br(100 * b, 0)}% é, portanto, o esperado de "
            "uma reprodução exata, não 100%.")


def piso_ruido(comp: pd.DataFrame, n_rep: int = N_REP_ARTIGO) -> float:
    """E[SSE] (p.p.^2) sob taxas verdadeiras iguais: soma das variâncias binomiais do
    simulado e do publicado (ambos com ``n_rep`` repetições), com p estimado pela média
    entre simulado e publicado em cada célula."""
    p = ((comp["simulado"] + comp["publicado"]) / 200).clip(0, 1)
    return float((2 * p * (1 - p) / n_rep * 1e4).sum())


def dp_ruido(comp: pd.DataFrame, n_rep: int = N_REP_ARTIGO) -> float:
    """Desvio-padrão do SSE sob taxas verdadeiras iguais. Em cada célula a diferença
    simulado - publicado é aproximadamente N(0, v), com v a variância binomial da diferença
    (a mesma de ``piso_ruido``); então d^2 tem variância 2 v^2, e as células são
    independentes."""
    p = ((comp["simulado"] + comp["publicado"]) / 200).clip(0, 1)
    v = 2 * p * (1 - p) / n_rep * 1e4
    return float((2 * v ** 2).sum() ** 0.5)


def comparar(resumo: pd.DataFrame, publicado: pd.DataFrame,
             mapa: dict[str, str] = MAPA_PADRAO) -> pd.DataFrame:
    """Une as células publicadas às taxas simuladas e julga a concordância."""
    if "populacao" in resumo.columns:
        n_pop = resumo.groupby("dist")["populacao"].nunique()
        if (n_pop > 1).any():
            raise ValueError(
                "mais de uma populacao por dist em 'resumo' (ambiguo): "
                f"{n_pop[n_pop > 1].index.tolist()}"
            )
        resumo = resumo.drop(columns="populacao")
    pub = publicado.copy()
    pub["teste"] = pub["coluna"].map(mapa)
    pub = pub.dropna(subset=["teste"]).rename(columns={"valor": "publicado"})
    chaves = ["dist", "n1", "n2", "k", "alfa", "teste"]
    comp = pub.merge(resumo[chaves + ["taxa"]], on=chaves, how="inner")
    comp = comp.rename(columns={"taxa": "simulado"})
    comp["discrepancia"] = comp["simulado"] - comp["publicado"]
    ics = [
        analise.ic_clopper_pearson(int(round(p / 100 * N_REP_ARTIGO)), N_REP_ARTIGO, 0.99)
        for p in comp["publicado"]
    ]
    comp["ic99_lo"] = [100 * lo for lo, _ in ics]
    comp["ic99_hi"] = [100 * hi for _, hi in ics]
    comp["concorda"] = (comp["ic99_lo"] <= comp["simulado"]) & (comp["simulado"] <= comp["ic99_hi"])
    comp["teorico"] = [
        100 * analise.poder_teorico_t_agrupado(int(r.n1), int(r.n2), r.k, r.alfa)
        if (r.dist == "normal" and r.k > 0) else float("nan")
        for r in comp.itertuples()
    ]
    return comp.reset_index(drop=True)


def tabela_formato_artigo(comp: pd.DataFrame) -> str:
    """Markdown no layout das Tabelas 1 e 2; célula 'simulado (publicado)'."""
    colunas = [("t_satt", 0.05), ("t_glmin", 0.05), ("t_boot", 0.05),
               ("t_satt", 0.01), ("t_glmin", 0.01), ("t_boot", 0.01)]
    inv = {"t_satt": "t_satt", "t_min": "t_glmin", "manly": "t_boot"}
    c = comp.copy()
    c["col"] = c["teste"].map(lambda t: inv.get(t, t))
    idx = {(r.dist, r.n1, r.n2, r.k, r.col, r.alfa): r for r in c.itertuples()}
    blocos = sorted(c[["n1", "n2", "k"]].drop_duplicates().itertuples(index=False))
    linhas = []
    for n1, n2, k in blocos:
        linhas.append(f"### n1 = {n1}, n2 = {n2}, k = {k}\n")
        linhas.append("| Distribuição | " + " | ".join(
            f"{_ROTULO[col]} {int(a * 100)}%" for col, a in colunas) + " |")
        linhas.append("|---|" + "---|" * len(colunas))
        for d in ORDEM_DIST:
            cel = []
            for col, a in colunas:
                r = idx.get((d, n1, n2, k, col, a))
                if r is None:
                    cel.append("-")
                else:
                    cel.append(f"{r.simulado:.1f} ({r.publicado:.1f})" + ("" if r.concorda else "*"))
            if any(x != "-" for x in cel):
                linhas.append(f"| {d} | " + " | ".join(cel) + " |")
        linhas.append("")
    return "\n".join(linhas)


def figura1(resumo: pd.DataFrame, caminho: Path, n1: int = 5, n2: int = 60) -> None:
    """Taxa x k a 5%: um painel por teste, uma curva por distribuição."""
    r = resumo[(resumo.n1 == n1) & (resumo.n2 == n2) & (resumo.alfa == 0.05)]
    testes = [("t_satt", "t(Satt)"), ("t_min", "t(Glmin)"), ("manly", "t(Boot)")]
    fig, eixos = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, (t, nome) in zip(eixos, testes):
        for d in ORDEM_DIST:
            s = r[(r.teste == t) & (r.dist == d)].sort_values("k")
            if len(s):
                ax.plot(s.k, s.taxa, marker="o", label=_NOME_DIST.get(d, d))
        ax.axhline(5, color="gray", linestyle="--", linewidth=1)
        ax.set_title(nome)
        ax.set_xlabel("Diferenças padronizadas (k)")
        ax.set_xticks(range(5))
    virgula_nos_eixos(*eixos)
    eixos[0].set_ylabel("Taxa de rejeição (%)")
    eixos[0].legend()
    fig.tight_layout()
    fig.savefig(caminho, dpi=150)
    plt.close(fig)


def figura2(resumo: pd.DataFrame, caminho: Path, n1: int = 5, n2: int = 60) -> None:
    """Taxa x k a 5%: painéis normal e lognormal, uma curva por teste."""
    r = resumo[(resumo.n1 == n1) & (resumo.n2 == n2) & (resumo.alfa == 0.05)]
    testes = [("t_satt", "t(Satt)"), ("t_min", "t(Glmin)"), ("manly", "t(Boot)")]
    fig, eixos = plt.subplots(1, 2, figsize=(9, 4), sharey=True)
    for ax, d in zip(eixos, ["normal", "lognormal"]):
        for t, nome in testes:
            s = r[(r.teste == t) & (r.dist == d)].sort_values("k")
            if len(s):
                ax.plot(s.k, s.taxa, marker="o", label=nome)
        ax.axhline(5, color="gray", linestyle="--", linewidth=1)
        ax.set_title(_NOME_DIST.get(d, d))
        ax.set_xlabel("Diferenças padronizadas (k)")
        ax.set_xticks(range(5))
    virgula_nos_eixos(*eixos)
    eixos[0].set_ylabel("Taxa de rejeição (%)")
    eixos[0].legend()
    fig.tight_layout()
    fig.savefig(caminho, dpi=150)
    plt.close(fig)


def identificar_colunas(resumo: pd.DataFrame, publicado: pd.DataFrame,
                        colunas=("t_satt", "t_glmin"),
                        candidatos=("t_clas", "t_satt", "t_min"),
                        excluir_dist=("lognormal",),
                        subconjunto: str = "todas",
                        excluir_celulas=()) -> pd.DataFrame:
    """Confronta cada coluna publicada com cada teste candidato (uma linha por par).

    ``subconjunto``: "todas", "n1=n2" ou "n1≠n2" (filtra as combinações amostrais).
    ``excluir_celulas``: tuplas (n1, n2, k, dist, alfa) a descartar.
    """
    pub = publicado[~publicado["dist"].isin(excluir_dist)]
    if len(excluir_celulas):
        chave = list(zip(pub.n1, pub.n2, pub.k, pub.dist, pub.alfa))
        pub = pub[[c not in set(excluir_celulas) for c in chave]]
    linhas = []
    for col in colunas:
        for cand in candidatos:
            c = comparar(resumo, pub, {col: cand})
            if subconjunto == "n1=n2":
                c = c[c.n1 == c.n2]
            elif subconjunto == "n1≠n2":
                c = c[c.n1 != c.n2]
            d = c["discrepancia"]
            linhas.append({
                "subconjunto": subconjunto, "coluna": col, "candidato": cand,
                "n_celulas": len(c), "n_concorda": int(c["concorda"].sum()),
                "rmse": float((d ** 2).mean() ** 0.5) if len(c) else float("nan"),
                "vies": float(d.mean()) if len(c) else float("nan"),
            })
    return pd.DataFrame(linhas)


SUBCONJUNTOS = ("todas", "n1=n2", "n1≠n2")


def celulas_incoerentes(resumo: pd.DataFrame, publicado: pd.DataFrame,
                        limite: float = LIMITE_INCOERENTE) -> list[tuple]:
    """Células normais (k>0) cujo valor publicado destoa do poder teórico exato do t
    agrupado por mais de ``limite`` p.p. em alguma coluna t (provável erro do artigo)."""
    pub = publicado[(publicado["dist"] == "normal") & (publicado["k"] > 0)
                    & publicado["coluna"].isin(["t_satt", "t_glmin"])]
    c = comparar(resumo, pub, {"t_satt": "t_satt", "t_glmin": "t_min"})
    c = c[(c["publicado"] - c["teorico"]).abs() > limite]
    return sorted(set(zip(c.n1, c.n2, c.k, c.dist, c.alfa)))


def achado4(resumo: pd.DataFrame, publicado: pd.DataFrame,
            excluir_celulas=()) -> pd.DataFrame:
    """``identificar_colunas`` nos três subconjuntos amostrais."""
    return pd.concat([identificar_colunas(resumo, publicado, subconjunto=s,
                                          excluir_celulas=excluir_celulas)
                      for s in SUBCONJUNTOS], ignore_index=True)


def evidencia_lognormal(resumo: pd.DataFrame, tabela1: pd.DataFrame) -> pd.DataFrame:
    """Células lognormais da Tabela 1 (k = 0) por coluna publicada x candidato:
    células dentro do IC e SSE (p.p.^2). Não entra na identificação do Achado 4."""
    pub = tabela1[tabela1["dist"] == "lognormal"]
    linhas = []
    for col in ("t_satt", "t_glmin"):
        for cand in ("t_clas", "t_satt", "t_min"):
            c = comparar(resumo, pub[pub["coluna"] == col], {col: cand})
            linhas.append({"coluna": col, "candidato": cand, "n_celulas": len(c),
                           "n_concorda": int(c["concorda"].sum()),
                           "sse": float((c["discrepancia"] ** 2).sum())})
    return pd.DataFrame(linhas)


def gerar_achado4(pasta: Path, saida: Path) -> pd.DataFrame:
    """Escreve ``achado4.csv`` e ``achado4.md`` (Tabelas 1 e 2 reunidas, sem lognormal)."""
    saida = Path(saida)
    saida.mkdir(parents=True, exist_ok=True)
    resumo = analise.resumir(execucao.ler(pasta))
    pub = pd.concat([referencia.tabela1(), referencia.tabela2()], ignore_index=True)
    res = achado4(resumo, pub)
    res.insert(0, "amostra", "completa")
    inc = celulas_incoerentes(resumo, pub)
    sem = achado4(resumo, pub, inc)
    sem.insert(0, "amostra", "sem celulas incoerentes")
    res = pd.concat([res, sem], ignore_index=True)
    res.to_csv(saida / "achado4.csv", index=False)
    ev = evidencia_lognormal(resumo, referencia.tabela1())
    pops = sorted(resumo.loc[resumo["dist"] == "lognormal", "populacao"].unique())
    (saida / "achado4.md").write_text(
        texto_achado4(res, inc, sinais_n1_igual(resumo, pub), LIMITE_INCOERENTE,
                      evidencia=ev, beta=_beta_de(pops[0]) if len(pops) == 1 else None),
        encoding="utf-8")
    return res


def sinais_n1_igual(resumo: pd.DataFrame, pub: pd.DataFrame) -> dict:
    """Com n1 = n2 (sem lognormal, todos os k): sinal de t(Glmin) - t(Satt) publicado e
    de t_clas - t_satt simulado (deterministico >= 0 nas mesmas amostras)."""
    p = pub[(pub.n1 == pub.n2) & (pub.dist != "lognormal")
            & pub.coluna.isin(["t_satt", "t_glmin"])]
    ch = ["n1", "n2", "k", "dist", "alfa"]
    w = p.pivot_table(index=ch, columns="coluna", values="valor")
    sm = resumo[(resumo.n1 == resumo.n2) & (resumo.dist != "lognormal")]
    sm = sm.pivot_table(index=ch, columns="teste", values="taxa").add_prefix("sim_")
    w = w.join(sm, how="left")
    d = w["t_glmin"] - w["t_satt"]
    menor, maior = int((d < 0).sum()), int((d > 0).sum())
    pv = binomtest(menor, menor + maior, 0.5).pvalue if menor + maior else float("nan")
    return {"n": len(w), "menor": menor, "maior": maior, "igual": int((d == 0).sum()),
            "p_sinal": float(pv), "dif_pub": float(d.mean()),
            "n_sim": int(w["sim_t_clas"].notna().sum()),
            "sim_ge": int((w["sim_t_clas"] >= w["sim_t_satt"]).sum()),
            "dif_clas": float((w["sim_t_clas"] - w["sim_t_satt"]).mean()),
            "dif_min": float((w["sim_t_min"] - w["sim_t_satt"]).mean()),
            "min_le": int((w["sim_t_min"] <= w["sim_t_satt"]).sum()),
            "ks": sorted(w.index.get_level_values("k").unique().tolist())}


def _md_tabela(df: pd.DataFrame) -> str:
    rot = {"t_satt": "t(Satt)", "t_glmin": "t(Glmin)", "t_clas": "t agrupado (t_clas)",
           "t_satt_c": "Welch/Satterthwaite (t_satt)", "t_min": "t com gl mínimo (t_min)"}
    linhas = ["| Subconjunto | Coluna publicada | Candidato | Células | Dentro do IC | RMSE (p.p.) | Viés (p.p.) |",
              "|---|---|---|---|---|---|---|"]
    for r in df.itertuples():
        cand = {"t_clas": rot["t_clas"], "t_satt": rot["t_satt_c"], "t_min": rot["t_min"]}[r.candidato]
        linhas.append(f"| {r.subconjunto} | {rot[r.coluna]} | {cand} | {r.n_celulas} | "
                      f"{r.n_concorda} | {r.rmse:.2f} | {r.vies:+.2f} |")
    return "\n".join(linhas)


def _n_conc(d: pd.DataFrame, col: str, cand: str, sub: str) -> str:
    r = d[(d.coluna == col) & (d.candidato == cand) & (d.subconjunto == sub)].iloc[0]
    return f"{r.n_concorda}/{r.n_celulas}"


def _rmse_melhor(d: pd.DataFrame) -> float:
    return float(d[d.subconjunto == "todas"].groupby(["coluna", "candidato"]).rmse.min().min())


def _melhor(df: pd.DataFrame, coluna: str, sub: str) -> pd.Series:
    d = df[(df.coluna == coluna) & (df.subconjunto == sub)]
    return d.sort_values(["n_concorda", "rmse"], ascending=[False, True]).iloc[0]


def _texto_evidencia_lognormal(ev: pd.DataFrame | None, beta: float | None) -> list[str]:
    if ev is None or ev.empty:
        return []
    rot = {"t_clas": "t agrupado", "t_satt": "Welch", "t_min": "gl mínimo"}
    n = int(ev["n_celulas"].iloc[0])
    cel = []
    for col, nome in (("t_satt", "t(Satt)"), ("t_glmin", "t(Glmin)")):
        d = ev[ev["coluna"] == col]
        cel.append(f"{nome}: " + ", ".join(
            f"{rot[r.candidato]} {r.n_concorda}/{r.n_celulas} (SSE {br(r.sse, 1)})"
            for r in d.itertuples()))
    nom = ev[((ev.coluna == "t_satt") & (ev.candidato == "t_satt"))
             | ((ev.coluna == "t_glmin") & (ev.candidato == "t_min"))]
    poo = ev[ev.candidato == "t_clas"]
    onde = f" (β = {br(beta)})" if beta is not None else ""
    return ["### Evidência da lognormal (fora da identificação)\n",
            f"As {n} células lognormais por coluna da Tabela 1{onde}, excluídas acima, dão "
            + "; ".join(cel) + ". "
            f"Somando as duas colunas, o pareamento nominal (t(Satt) = Welch, t(Glmin) = gl "
            f"mínimo) soma {int(nom.n_concorda.sum())}/{int(nom.n_celulas.sum())} células e "
            f"SSE {br(nom.sse.sum(), 1)}; o pareamento agrupado (ambas = t agrupado) soma "
            f"{int(poo.n_concorda.sum())}/{int(poo.n_celulas.sum())} e SSE "
            f"{br(poo.sse.sum(), 1)}. A lognormal favorece o pareamento "
            f"{'nominal' if nom.sse.sum() < poo.sse.sum() else 'agrupado'} (menor SSE). Ressalva: "
            "o β foi ajustado sob o mapeamento nominal, o que o favorece de partida; a "
            "comparação é feita em blocos de Monte Carlo diferentes dos da varredura."]


def texto_achado4(res: pd.DataFrame, inc: list, sinais: dict,
                  limite: float = LIMITE_INCOERENTE, n_rep: int = N_REP_ARTIGO,
                  evidencia: pd.DataFrame | None = None, beta: float | None = None) -> str:
    """Markdown do achado 4: tabelas e parágrafo de conclusão (números vindos de ``res``)."""
    comp = res[res.amostra == "completa"]
    sem = res[res.amostra != "completa"]

    def f(d, col, cand, sub):
        r = d[(d.coluna == col) & (d.candidato == cand) & (d.subconjunto == sub)].iloc[0]
        return f"{r.n_concorda}/{r.n_celulas} (RMSE {br(r.rmse)} p.p.)"

    celula = ", ".join(f"(n1={a}, n2={b}, k={k}, {d}, {al:.0%})" for a, b, k, d, al in inc)
    t = ["# Achado 4: a quem pertencem as colunas t(Satt) e t(Glmin)\n",
         "Cada coluna publicada (Tabelas 1 e 2 reunidas) é confrontada com os três testes "
         "simulados. A lognormal fica fora desta identificação porque o β dela é ajustado sob "
         "um mapeamento de colunas (Achado 3); incluí-la tornaria a identificação circular. "
         "\"Dentro do IC\" = taxa "
         "simulada no IC de 99% de Clopper-Pearson do valor publicado (" + f"{n_rep:,}".replace(",", ".") + " repetições). "
         "RMSE e viés são de simulado menos publicado, em pontos percentuais (nas tabelas, "
         "números com ponto decimal).\n",
         texto_base_concordancia() + " Ao ler as contagens x/N abaixo, compare-as com essa "
         "fração, não com N.\n",
         "## Todas as células publicadas\n", _md_tabela(comp), "",
         f"## Sem as células incoerentes com a teoria\n\nCélulas descartadas: {celula}. "
         f"O valor publicado destoa em mais de {limite:g} p.p. do poder teórico exato do "
         "t agrupado (normal, k > 0), o que sugere erro de impressão no artigo. Nestes dados "
         f"o RMSE do melhor candidato cai de {br(_rmse_melhor(comp))} para "
         f"{br(_rmse_melhor(sem))} p.p. ao descartá-las.\n",
         _md_tabela(sem), "", "## Conclusão\n"]
    for col, nome in (("t_satt", "t(Satt)"), ("t_glmin", "t(Glmin)")):
        m = _melhor(sem, col, "todas")
        t.append(
            f"- **{nome}**: no conjunto todo, o melhor candidato é `{m.candidato}` "
            f"({m.n_concorda}/{m.n_celulas} dentro do IC, RMSE {br(m.rmse)} p.p. sem a célula "
            f"incoerente). Com n1 = n2: t agrupado {f(sem, col, 't_clas', 'n1=n2')}, "
            f"Welch {f(sem, col, 't_satt', 'n1=n2')}, gl mínimo {f(sem, col, 't_min', 'n1=n2')}. "
            f"Com n1 ≠ n2: t agrupado {f(sem, col, 't_clas', 'n1≠n2')}, "
            f"Welch {f(sem, col, 't_satt', 'n1≠n2')}, gl mínimo {f(sem, col, 't_min', 'n1≠n2')}.")
    s = sinais
    ks = ", ".join(str(k) for k in s["ks"])
    gl_min = {c: _n_conc(sem, c, "t_min", "n1≠n2") for c in ("t_satt", "t_glmin")}
    t += ["",
          "Com n1 = n2 as estatísticas do t agrupado e do t de Welch coincidem; nestes dados os "
          "dois candidatos ficam com "
          f"{_n_conc(sem, 't_glmin', 't_clas', 'n1=n2')} e {_n_conc(sem, 't_glmin', 't_satt', 'n1=n2')} "
          "células dentro do IC para t(Glmin), de modo que a separação vem do caso n1 ≠ n2. "
          f"No t de gl mínimo, {gl_min['t_satt']} e {gl_min['t_glmin']} células n1 ≠ n2 dentro do "
          "IC (t(Satt) e t(Glmin)).",
          "",
          "### Sinal t(Glmin) - t(Satt) com n1 = n2\n",
          f"Fato determinístico: com n1 = n2 as estatísticas do t agrupado e de Welch são "
          "idênticas e ν_agrupado ≥ ν_Satt; nas mesmas amostras, o t agrupado rejeita ao menos "
          f"tanto quanto Welch. A simulação confirma: t agrupado ≥ Welch em {s['sim_ge']} de "
          f"{s['n_sim']} células com n1 = n2 (média {brs(s['dif_clas'])} p.p.); o t de gl "
          f"mínimo ≤ Welch em {s['min_le']} de {s['n_sim']} (média {brs(s['dif_min'])} p.p.).",
          "",
          f"No artigo (n1 = n2, k ∈ {{{ks}}}, sem lognormal, {s['n']} células), t(Glmin) < t(Satt) "
          f"em {s['menor']}, t(Glmin) > t(Satt) em {s['maior']} e iguais em {s['igual']}; diferença "
          f"média {brs(s['dif_pub'])} p.p.; teste do sinal bilateral (binomial, p = 0,5 para "
          f"cada sinal, empates descartados): p = {f'{s['p_sinal']:.2g}'.replace('.', ',')}.",
          "",
          "Se o artigo calculou as duas colunas nas mesmas amostras, esse padrão de sinais é "
          "incompatível com o par (t(Satt) = Welch, t(Glmin) = t agrupado). Ele combina melhor "
          "com uma coluna de teste que rejeita no máximo tanto quanto Welch com n1 = n2, "
          "como o t de gl mínimo; porém esse candidato falha nos níveis "
          f"({_n_conc(sem, 't_glmin', 't_min', 'todas')} células dentro do IC para t(Glmin)). "
          "Nestes dados, nenhum pareamento de candidatos explica ao mesmo tempo os níveis e o "
          "padrão de sinais: fica como ponto em aberto do Achado 4.",
          ""] + _texto_evidencia_lognormal(evidencia, beta) + [
          "",
          "Veredito sobre a hipótese da especificação (coluna t(Glmin) = t agrupado): "
          "apoiada só em parte e sem especificidade. Em n1 ≠ n2 o t agrupado é o melhor "
          "candidato para t(Glmin), mas também para t(Satt); os níveis não distinguem as duas "
          "colunas publicadas entre si. O padrão de sinais com n1 = n2 vai contra o t agrupado "
          "em t(Glmin) quando t(Satt) é Welch. A hipótese não pode ser tomada como confirmada.\n"]
    return "\n".join(t)




def _beta_final(populacoes) -> float | None:
    """β da lognormal realmente presente nos dados (None se não há ou há mais de um)."""
    betas = sorted({_beta_de(p) for p in populacoes if p.startswith("lognormal")})
    return betas[0] if len(betas) == 1 else None


def _tem_blocos(p: Path | None) -> bool:
    return p is not None and Path(p).exists() and any(Path(p).glob("bloco_*.parquet"))


def _janela_refinada(d: pd.DataFrame) -> tuple[float, float] | None:
    """Janela do passo 0,01: extremos dos β fora da grade de 0,05, alargados em 0,01."""
    fino = d[((d["beta"] / 0.05).round() * 0.05 - d["beta"]).abs() > 1e-6]["beta"]
    if fino.empty:
        return None
    return round(float(fino.min()) - 0.01, 2), round(float(fino.max()) + 0.01, 2)


def gerar(pasta: Path, saida: Path, varredura: Path | None = None,
          varredura_k: Path | None = None) -> None:
    """Lê os resultados e escreve CSVs, markdowns, figuras e o LEIAME em ``saida``.

    ``varredura``: pasta da varredura de β (Achado 3); se existir, o LEIAME resume-a.
    ``varredura_k``: a varredura com k = 1 e 4; com ela o LEIAME traz o β* conjunto.
    """
    saida = Path(saida)
    saida.mkdir(parents=True, exist_ok=True)
    df = execucao.ler(pasta)
    populacoes = sorted(df["populacao"].unique())
    beta = _beta_final(populacoes)
    resumo = analise.resumir(df)
    comps = {}
    lognormal = (f"lognormal com beta = {beta:g} (o usado nesta reproducao; estimado no achado 3)"
                 if beta is not None else "lognormal: mais de um beta nos dados")
    for nome, pub in (("tabela1", referencia.tabela1()), ("tabela2", referencia.tabela2())):
        comp = comparar(resumo, pub)
        comps[nome] = comp
        comp.to_csv(saida / f"{nome}.csv", index=False)
        cab = (f"<!-- populacoes simuladas: {', '.join(populacoes)}; {lognormal} -->\n\n"
               "Formato da celula: simulado (publicado); * = fora do IC de 99% "
               "(Clopper-Pearson) do valor publicado.\n\n")
        (saida / f"{nome}.md").write_text(cab + tabela_formato_artigo(comp), encoding="utf-8")
    figura1(resumo, saida / "figura1.png")
    figura2(resumo, saida / "figura2.png")
    curvas = None
    conjunto = janela = curva_conj = None
    if _tem_blocos(varredura):
        curvas = _curvas_varredura(varredura)[1]
        if _tem_blocos(varredura_k):
            r1, r2, cj = curvas_conjuntas(varredura, varredura_k)
            conjunto = {c: resumo_curva(cj["primario"], c, r1, r2, MAPA_PRIMARIO) for c in CURVAS}
            janela = _janela_refinada(cj["primario"])
            curva_conj = cj["primario"]
    (saida / "LEIAME.md").write_text(texto_leiame(comps, beta, curvas, conjunto, janela, curva_conj),
                                     encoding="utf-8")


def _curvas_varredura(pasta: Path, mapas: dict[str, dict[str, str]] | None = None):
    """(resumo, {mapa: curva de SSE por β}, {mapa: linha do mínimo}) da varredura."""
    mapas = mapas or {"primario": MAPA_PRIMARIO, "alternativo": MAPA_ALTERNATIVO}
    resumo = analise.resumir(execucao.ler(pasta))
    t1 = referencia.tabela1()
    curvas = {}
    for nome, mapa in mapas.items():
        d = discrepancia_lognormal(resumo, t1, mapa)
        d.insert(0, "mapa", nome)
        curvas[nome] = d
    return resumo, curvas


def _piso_em(resumo: pd.DataFrame, beta: float, mapa: dict[str, str]) -> float:
    t1 = referencia.tabela1()
    r = resumo[resumo["populacao"] == f"lognormal(beta={beta:g})"]
    return piso_ruido(comparar(r, t1[t1["dist"] == "lognormal"], mapa))


def _fora(c: pd.DataFrame) -> str:
    """Lista as células fora do IC, agrupadas por teste."""
    rot = {"t_satt": "t(Satt)", "t_min": "t(Glmin)", "manly": "t(Boot)"}
    partes = []
    for t in ("t_satt", "t_min", "manly"):
        d = c[(c["teste"] == t) & ~c["concorda"]]
        if len(d):
            itens = ", ".join(f"({r.n1},{r.n2}) a {r.alfa:.0%}"
                              + (f" com k = {r.k}" if r.k else "")
                              + f" ({br(r.simulado)} contra {br(r.publicado)})"
                              for r in d.itertuples())
            partes.append(f"{rot[t]}, {len(d)}: {itens}")
    return "; ".join(partes) if partes else "nenhuma"


PASTA_FINAL = "resultados/reproducao_final_conjunto"


def texto_leiame(comps: dict[str, pd.DataFrame], beta: float | None,
                 curvas: dict[str, pd.DataFrame] | None,
                 conjunto: dict[str, dict] | None = None,
                 janela: tuple[float, float] | None = None,
                 curva_conjunta: pd.DataFrame | None = None) -> str:
    """LEIAME das saídas; todo número vem dos quadros ``comps`` (tabela1, tabela2) e das curvas."""
    t1, t2 = comps["tabela1"], comps["tabela2"]
    lin = ["# Reprodução de Silva e Ferreira (2002): saídas\n",
           "Arquivos:\n",
           "- `tabela1.csv`, `tabela2.csv`: uma linha por célula publicada, com `publicado`,",
           "  `simulado`, `discrepancia` (simulado menos publicado, em pontos percentuais),",
           "  `ic99_lo`/`ic99_hi` (Clopper-Pearson de 99% do valor publicado, n = 2000),",
           "  `concorda` e, para a normal com k > 0, `teorico` (poder do t agrupado, em %).",
           "- `tabela1.md`, `tabela2.md`: o mesmo no layout do artigo; célula \"simulado (publicado)\",",
           "  com `*` quando a simulação cai fora do IC de 99% do valor publicado.",
           "- `figura1.png`: n1 = 5, n2 = 60, 5%; um painel por teste, uma curva por distribuição.",
           "- `figura2.png`: mesmas condições; painéis normal e lognormal, uma curva por teste.",
           "  O par (5, 60) não consta nas tabelas publicadas (só nas figuras do artigo), então",
           "  as figuras mostram apenas os resultados simulados.",
           "- `achado3.*`: varredura do β da lognormal. `achado4.*`: a quem pertencem as colunas",
           "  t(Satt) e t(Glmin).\n",
           "Mapeamento de colunas das tabelas: t(Satt) = Welch/Satterthwaite, t(Glmin) = t com "
           "gl mínimo, t(Boot) = Manly (o mapeamento nominal; `achado4.md` examina se ele se "
           "sustenta).\n",
           "## Julgamento de concordância\n",
           texto_base_concordancia(len(t1) + len(t2)) + "\n"]
    if curvas is not None:
        c = curvas["primario"]
        m = c.loc[c["sse"].idxmin()]
        ca = curvas["alternativo"]
        ma = ca.loc[ca["sse"].idxmin()]
        lin += ["## β da lognormal (Achado 3)\n",
                "O artigo não informa o β (desvio-padrão na escala log). Ele foi estimado por "
                "varredura (`achado3.md`, `achado3.csv`, `achado3.png`). Só com as 30 células "
                f"lognormais da Tabela 1 (k = 0): β* = {br(m['beta'])} (SSE {br(m['sse'], 1)}) "
                f"no mapeamento primário (nominal) e β* = {br(ma['beta'])} (SSE {br(ma['sse'], 1)}) "
                "no alternativo (t(Satt) e t(Glmin) = t agrupado).\n"]
        if conjunto is not None:
            a, b, j = (conjunto[k] for k in CURVAS)
            lin += ["O poder em k = 1 é muito mais sensível a β do que o erro tipo I, então o β final "
                    f"vem do ajuste conjunto das Tabelas 1 e 2 ({j['n_celulas']} células lognormais), "
                    f"no mapeamento primário: β*(Tabela 1) = {br(a['beta'])} (faixa "
                    f"{br(a['faixa_lo'])} a {br(a['faixa_hi'])}), β*(Tabela 2) = {br(b['beta'])} "
                    f"(faixa {br(b['faixa_lo'])} a {br(b['faixa_hi'])}) e β* conjunto = "
                    f"{br(j['beta'])} (SSE {br(j['sse'], 1)} contra piso de ruído "
                    f"{br(j['piso'], 1)}; faixa SSE ≤ mínimo + 2 dp: {br(j['faixa_lo'])} a "
                    f"{br(j['faixa_hi'])}). Em β* conjunto, {j['n_t1']}/{j['n_cel_t1']} células da "
                    f"Tabela 1 e {j['n_t2']}/{j['n_cel_t2']} da Tabela 2 ficam dentro do IC. A "
                    "comparação com as tabelas usa o mesmo mapeamento da estimativa. O piso de "
                    "ruído e as faixas estão em `achado3.md`.\n"]
            ln = {k: comps[k][comps[k]["dist"] == "lognormal"] for k in ("tabela1", "tabela2")}
            fin = {"t1": int(ln["tabela1"]["concorda"].sum()), "t2": int(ln["tabela2"]["concorda"].sum())}
            lin += [x + "\n" for x in texto_ajuste(conjunto, curva_conjunta, fin)]
        else:
            lin += ["O piso de ruído de Monte Carlo e a faixa plana da curva estão em `achado3.md`.\n"]
    if beta is not None:
        from .geradores import LogNormal
        g = LogNormal(beta)
        lin += [f"A reprodução usa β = {br(beta)} (identificador `lognormal(beta={beta:g})`; "
                f"γ1 = {br(g.assimetria)}, γ2 = {br(g.curtose)}).\n"]
    cli = "uv run python -m robustez2m.cli"
    pf = PASTA_FINAL
    if conjunto is not None:
        passos = [f"    {cli} achado3 --betas 0.1:2.0:0.05 --pasta resultados/varredura_lognormal "
                  "--pasta-k resultados/varredura_lognormal_k --saida saidas/reproducao --processos 2"]
        if janela is not None:
            passos.append(f"    {cli} achado3 --betas {janela[0]:.2f}:{janela[1]:.2f}:0.01 "
                          "--pasta resultados/varredura_lognormal "
                          "--pasta-k resultados/varredura_lognormal_k --saida saidas/reproducao --processos 2")
    else:
        passos = [f"    {cli} achado3 --pasta resultados/varredura_lognormal --saida saidas/reproducao --processos 2"]
    bt = f"{beta:g}" if beta is not None else "<beta>"
    kk = " --varredura-k resultados/varredura_lognormal_k" if conjunto is not None else ""
    lin += ["## Como regenerar\n",
            "Na raiz do repositório, nesta ordem (a varredura do β precede a reprodução final, "
            "que usa o β encontrado; cada `achado3` roda também a varredura com k = 1 e 4 "
            "(`--pasta-k`)"
            + (", e a segunda varredura refina a grade em passo 0,01 em torno do mínimo" if janela else "")
            + "):\n",
            "    uv sync", *passos,
            f"    {cli} reproducao --beta-lognormal {bt} --pasta {pf} --processos 2",
            f"    {cli} relatorio-reproducao --pasta {pf} --saida saidas/reproducao{kk}",
            f"    {cli} achado4 --pasta {pf} --saida saidas/reproducao\n",
            "R = B = 2000 em todos os passos; `--processos` limita o paralelismo.\n",
            "## Fluxo de números aleatórios\n",
            "Cada bloco tem uma semente derivada do seu identificador (não da ordem de execução) e "
            "consome o gerador nesta ordem: x1, x2 e, por fim, a distribuição nula do t(Boot) "
            "(Manly). Qualquer teste novo com reamostragem deve usar fluxos filhos próprios "
            "(`SeedSequence.spawn`), para não deslocar esse consumo e mudar os resultados já "
            "publicados aqui.\n",
            "## Concordância geral (células dentro do IC de 99% do publicado)\n",
            "| Distribuição | Tabela 1 | Tabela 2 |", "|---|---|---|"]
    for d in ORDEM_DIST:
        def fr(c):
            x = c[c["dist"] == d]
            return f"{int(x['concorda'].sum())}/{len(x)}"
        nome = d if d != "lognormal" or beta is None else f"lognormal (β = {br(beta)})"
        lin.append(f"| {nome} | {fr(t1)} | {fr(t2)} |")
    n1c = t1[(t1["dist"] == "normal") & (t1["k"] == 0)]
    fora = n1c[~n1c["concorda"]]
    nom_lo, nom_hi = {}, {}
    for a in (0.05, 0.01):
        lo, hi = analise.ic_nominal(a)
        nom_lo[a], nom_hi[a] = 100 * lo, 100 * hi
    fora_nom = n1c[[not (nom_lo[r.alfa] <= r.simulado <= nom_hi[r.alfa]) for r in n1c.itertuples()]]
    lin += ["",
            f"Normal, k = 0: {int(n1c['concorda'].sum())} das {len(n1c)} células simuladas ficam "
            f"dentro do IC de 99% do valor publicado (coluna `concorda`). As {len(fora)} de fora: "
            f"{_fora(n1c)}. Contra os IC nominais fixos [{br(nom_lo[0.05])}; {br(nom_hi[0.05])}] "
            f"(5%) e [{br(nom_lo[0.01])}; {br(nom_hi[0.01])}] (1%), são {len(fora_nom)} fora: "
            + ", ".join(f"{ {'t_satt': 't(Satt)', 't_min': 't(Glmin)', 'manly': 't(Boot)'}[r.teste]} em "
                        f"({r.n1},{r.n2}) a {r.alfa:.0%} ({br(r.simulado)})" for r in fora_nom.itertuples())
            + ".\n"]
    ln1 = t1[t1["dist"] == "lognormal"]
    ln2 = t2[t2["dist"] == "lognormal"]
    por_col = ", ".join(
        f"{n} {int(ln1[ln1['teste'] == t]['concorda'].sum())}/{len(ln1[ln1['teste'] == t])}"
        for t, n in (("t_satt", "t(Satt)"), ("t_min", "t(Glmin)"), ("manly", "t(Boot)")))
    lin += [f"Lognormal, Tabela 1: {int(ln1['concorda'].sum())} de {len(ln1)} dentro do IC "
            f"({por_col}). Fora: {_fora(ln1)}.\n",
            f"Lognormal, Tabela 2: {int(ln2['concorda'].sum())} de {len(ln2)}. "
            f"Fora: {_fora(ln2)}.\n"]
    lin += _achado5(t2)
    lin += ["",
            "## Mapeamento das colunas t(Satt) e t(Glmin)\n",
            "Se a coluna \"Glmin\" do artigo corresponde mesmo ao teste de gl mínimo é a questão "
            "tratada em `achado4.md`, que confronta cada coluna publicada com os três testes "
            "simulados e mostra por que o pareamento fica em aberto.\n"]
    return "\n".join(lin)


def _achado5(t2: pd.DataFrame) -> list[str]:
    c = t2[(t2["dist"] == "normal") & (t2["n1"] == 5) & (t2["n2"] == 5)
           & (t2["k"] == 4) & (t2["alfa"] == 0.01)].set_index("teste")
    if len(c) != 3:
        return []
    ordem = ["t_satt", "t_min", "manly"]
    pub = " / ".join(br(c.loc[t, "publicado"]) for t in ordem)
    sim = " / ".join(br(c.loc[t, "simulado"]) for t in ordem)
    teo = c["teorico"].iloc[0]
    a5 = t2[(t2["dist"] == "normal") & (t2["n1"] == 5) & (t2["n2"] == 5)
            & (t2["k"] == 4) & (t2["alfa"] == 0.05)].set_index("teste")
    pub5 = " / ".join(br(a5.loc[t, "publicado"]) for t in ordem) if len(a5) == 3 else None
    n = t2[(t2["dist"] == "normal")]
    perto = (n["simulado"] - n["teorico"]).abs() <= 2
    dentro = int(((c["simulado"] >= c["ic99_lo"]) & (c["simulado"] <= c["ic99_hi"])).sum())
    lin = ["",
           "## Achado 5: Tabela 2, normal, (5,5), k = 4, α = 1%\n",
           f"O artigo publica {pub} (Satt / Glmin / Boot). A simulação dá {sim}, e o poder "
           f"teórico do t agrupado (t não central, gl = 8, ncp = 4) é {br(teo)}%. "
           + (f"A 5%, para o mesmo cenário, o artigo publica {pub5}. " if pub5 else "")
           + f"Os valores publicados a 1% estão muito abaixo do teórico e das demais células; "
           f"trata-se, provavelmente, de erro tipográfico do artigo. Valores simulados dentro do "
           f"IC do publicado: {dentro} de 3.\n",
           f"Das {len(n)} células normais da Tabela 2, {int(perto.sum())} ficam a menos de 2 p.p. do "
           f"poder teórico. As {int((~perto).sum())} que ficam fora (simulado contra teórico):\n"]
    rot = {"t_satt": "t(Satt)", "t_min": "t(Glmin)", "manly": "t(Boot)"}
    for t in ordem:
        d = n[(n["teste"] == t) & ~perto]
        if len(d):
            lin.append(f"- {rot[t]}, {len(d)} células: " + "; ".join(
                f"({r.n1},{r.n2}) k = {r.k} a {r.alfa:.0%} ({br(r.simulado)} contra {br(r.teorico)})"
                for r in d.itertuples()) + ".")
        else:
            lin.append(f"- {rot[t]}: nenhuma.")
    return lin


def _beta_de(populacao: str) -> float:
    return float(populacao.split("beta=")[1].rstrip(")"))


def discrepancia_lognormal(resumo: pd.DataFrame, tabela1: pd.DataFrame,
                           mapa: dict[str, str]) -> pd.DataFrame:
    """Uma linha por beta: soma dos quadrados das discrepancias (p.p.) e celulas dentro do IC."""
    pub = tabela1[tabela1["dist"] == "lognormal"]
    linhas = []
    for pop, r in resumo[resumo["dist"] == "lognormal"].groupby("populacao"):
        c = comparar(r, pub, mapa)
        linhas.append({"beta": _beta_de(pop), "sse": float((c["discrepancia"] ** 2).sum()),
                       "n_concorda": int(c["concorda"].sum()), "n_celulas": len(c)})
    return pd.DataFrame(linhas).sort_values("beta").reset_index(drop=True)


def discrepancia_lognormal_conjunta(resumo_t1: pd.DataFrame, resumo_t2: pd.DataFrame,
                                    mapa: dict[str, str]) -> pd.DataFrame:
    """Uma linha por beta presente nas duas varreduras: SSE da Tabela 1 (k = 0), da Tabela 2
    (k = 1 e 4) e a soma (66 células lognormais)."""
    d1 = discrepancia_lognormal(resumo_t1, referencia.tabela1(), mapa)
    d2 = discrepancia_lognormal(resumo_t2, referencia.tabela2(), mapa)
    d = d1.merge(d2, on="beta", suffixes=("_t1", "_t2"))
    d["sse"] = d["sse_t1"] + d["sse_t2"]
    d["n_concorda"] = d["n_concorda_t1"] + d["n_concorda_t2"]
    d["n_celulas"] = d["n_celulas_t1"] + d["n_celulas_t2"]
    d = d.rename(columns={"n_concorda_t1": "n_t1", "n_concorda_t2": "n_t2"})
    return d[["beta", "sse_t1", "n_t1", "sse_t2", "n_t2", "sse", "n_concorda",
              "n_celulas"]].sort_values("beta").reset_index(drop=True)


def _faixa_plana(d: pd.DataFrame, fator: float = 1.5) -> tuple[float, float]:
    ok = d[d["sse"] <= fator * d["sse"].min()]["beta"]
    return float(ok.min()), float(ok.max())


def gerar_achado3(pasta: Path, saida: Path,
                  mapas: dict[str, dict[str, str]] | None = None,
                  pasta_k: Path | None = None) -> dict:
    """Escreve achado3.csv/png/md; devolve {nome_do_mapa: linha do minimo}.

    ``pasta_k``: varredura com k = 1 e 4 (Tabela 2); se existir, o relatório passa a trazer
    as curvas só da Tabela 1, só da Tabela 2 e conjunta (``gerar_achado3_conjunto``)."""
    if pasta_k is not None and Path(pasta_k).exists() and any(Path(pasta_k).glob("bloco_*.parquet")):
        return gerar_achado3_conjunto(pasta, pasta_k, saida, mapas)
    from .geradores import LogNormal

    mapas = mapas or {"primario": MAPA_PRIMARIO, "alternativo": MAPA_ALTERNATIVO}
    saida = Path(saida)
    saida.mkdir(parents=True, exist_ok=True)
    resumo, curvas = _curvas_varredura(pasta, mapas)
    t1 = referencia.tabela1()
    pd.concat(curvas.values(), ignore_index=True).to_csv(saida / "achado3.csv", index=False)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    minimos = {}
    for (nome, d), cor in zip(curvas.items(), ("C0", "C1")):
        m = d.loc[d["sse"].idxmin()]
        minimos[nome] = m
        ax.plot(d["beta"], d["sse"], marker="o", ms=3, color=cor,
                label=f"{_NOME_MAPA.get(nome, nome)} ({', '.join(f'{k} → {v}' for k, v in mapas[nome].items())})")
        ax.plot([m["beta"]], [m["sse"]], marker="*", ms=14, color=cor, mec="k")
    ax.set_yscale("log")
    ax.set_xlabel("β (desvio-padrão na escala logarítmica)")
    ax.set_ylabel("SQD (p.p.²), Tabela 1 lognormal")
    ax.legend(fontsize=7)
    virgula_nos_eixos(ax)
    fig.tight_layout()
    fig.savefig(saida / "achado3.png", dpi=150)
    plt.close(fig)

    pisos = {nome: _piso_em(resumo, float(m["beta"]), mapas[nome]) for nome, m in minimos.items()}
    nome0 = next(iter(curvas))
    n_cel = int(minimos[nome0]["n_celulas"])
    t = ["# Achado 3: beta da lognormal por engenharia reversa\n",
         "Por invariância de posição e escala, só o parâmetro de forma β (desvio-padrão na "
         "escala log) importa; o artigo não o informa. Variamos β em "
         f"{br(curvas[nome0]['beta'].min())} a {br(curvas[nome0]['beta'].max())} "
         f"({len(curvas[nome0])} valores), com k = 0, R = B = 2000, nas cinco combinações "
         f"da Tabela 1, e comparamos as {n_cel} células lognormais (5 combinações x 2 níveis x 3 "
         "colunas). SSE = soma dos quadrados das discrepâncias simulado menos publicado, em p.p.^2. "
         "A estimativa de β depende do mapeamento colunas publicadas -> testes simulados; o "
         "primário é o nominal (o mesmo usado nas comparações de `tabela1.csv`), e o alternativo "
         "é a hipótese de t(Satt) e t(Glmin) = t agrupado.\n",
         "| Mapeamento | Colunas publicadas -> teste simulado | β* | SSE mínimo | Piso de ruído E[SSE] | Dentro do IC em β* | γ1 | γ2 | β com SSE ≤ 1,5 x mínimo |",
         "|---|---|---|---|---|---|---|---|---|"]
    for nome, m in minimos.items():
        g = LogNormal(float(m["beta"]))
        lo, hi = _faixa_plana(curvas[nome])
        mp = "; ".join(f"{k} -> {v}" for k, v in mapas[nome].items())
        t.append(f"| {nome} | {mp} | {br(m['beta'])} | {br(m['sse'], 1)} | {br(pisos[nome], 1)} | "
                 f"{int(m['n_concorda'])}/{int(m['n_celulas'])} | {br(g.assimetria)} | "
                 f"{br(g.curtose)} | {br(lo)} a {br(hi)} |")
    t += ["",
          "O piso de ruído é o valor esperado do SSE se as taxas verdadeiras do artigo e da "
          "simulação fossem idênticas: soma, nas células, das variâncias binomiais do simulado e "
          "do publicado (2.000 repetições cada), com a taxa de cada célula estimada pela média "
          "entre simulado e publicado em β*. Um SSE mínimo próximo do piso significa que o "
          "mapeamento reproduz as células até o ruído de Monte Carlo. SSE mínimo: "
          + "; ".join(f"{nome} {br(m['sse'], 1)} contra piso {br(pisos[nome], 1)}"
                      for nome, m in minimos.items()) + ".\n",
          texto_base_concordancia(n_cel) + " As contagens `Dentro do IC` acima devem ser lidas "
          "contra essa fração.\n"]
    dp = curvas[nome0]
    dif = dp["sse"].diff().dropna()
    t.append(f"- A curva de SSE do mapeamento {nome0} não é monótona: {int((dif > 0).sum())} "
             f"subidas e {int((dif < 0).sum())} descidas entre valores vizinhos da grade; em "
             f"β = {br(dp['beta'].max())}, o SSE é {br(dp['sse'].iloc[-1], 1)}, contra o mínimo "
             f"de {br(minimos[nome0]['sse'], 1)}.")
    mp0 = minimos[nome0]
    for nome in list(curvas)[1:]:
        d = curvas[nome]
        lin = d.loc[(d["beta"] - mp0["beta"]).abs().idxmin()]
        t.append(f"- Em β = {br(lin['beta'])} (β* do mapeamento {nome0}), o mapeamento {nome} dá "
                 f"SSE {br(lin['sse'], 1)} e {int(lin['n_concorda'])}/{int(lin['n_celulas'])} "
                 f"células dentro do IC, contra {br(mp0['sse'], 1)} e "
                 f"{int(mp0['n_concorda'])}/{int(mp0['n_celulas'])} do {nome0}.")
    for nome, m in minimos.items():
        d = curvas[nome]
        lo, hi = _faixa_plana(d)
        n_in = int(((d["sse"] <= 1.5 * d["sse"].min())).sum())
        sse_ref = d.loc[(d["beta"] - 0.10).abs().idxmin()]
        t.append(f"- **{nome}**: β* = {br(m['beta'])}, SSE = {br(m['sse'], 1)}; "
                 f"{n_in} dos {len(d)} valores da grade ficam com SSE ≤ 1,5 x mínimo, na faixa "
                 f"[{br(lo)}; {br(hi)}]" + (" (limite superior = fim da grade)" if hi >= d["beta"].max() - 1e-9 else "") +
                 f". Em β = {br(sse_ref['beta'])} o SSE é {br(sse_ref['sse'], 1)} "
                 f"({int(sse_ref['n_concorda'])}/{int(sse_ref['n_celulas'])} dentro do IC).")
    g0 = LogNormal(0.0998)
    t += ["",
          "## Contraste com a leitura literal de CV = 10%\n",
          "Se a lognormal tivesse coeficiente de variação 10% (σ/μ = 0,1), β ≈ 0,0998 e a "
          f"assimetria seria γ1 = {br(g0.assimetria)} (γ2 = {br(g0.curtose)}), quase simétrica. "
          "A varredura mostra que as taxas de rejeição publicadas pedem uma população bem mais "
          "assimétrica, com os γ1 e γ2 de β* na tabela acima.\n"]
    (saida / "achado3.md").write_text("\n".join(t), encoding="utf-8")
    return minimos


CURVAS = ("tabela1", "tabela2", "conjunta")
_COL_CURVA = {"tabela1": ("sse_t1", "n_t1"), "tabela2": ("sse_t2", "n_t2"),
              "conjunta": ("sse", "n_concorda")}
_ROT_CURVA = {"tabela1": "Tabela 1 (k = 0)", "tabela2": "Tabela 2 (k = 1 e 4)",
              "conjunta": "conjunta (Tabelas 1 e 2)"}


def curvas_conjuntas(pasta: Path, pasta_k: Path,
                     mapas: dict[str, dict[str, str]] | None = None):
    """(resumo_t1, resumo_t2, {mapa: DataFrame de ``discrepancia_lognormal_conjunta``})."""
    mapas = mapas or {"primario": MAPA_PRIMARIO, "alternativo": MAPA_ALTERNATIVO}
    r1 = analise.resumir(execucao.ler(pasta))
    r2 = analise.resumir(execucao.ler(pasta_k))
    return r1, r2, {n: discrepancia_lognormal_conjunta(r1, r2, m) for n, m in mapas.items()}


def _comps_em(r1: pd.DataFrame, r2: pd.DataFrame, beta: float, mapa: dict[str, str]):
    pop = f"lognormal(beta={beta:g})"
    t1, t2 = referencia.tabela1(), referencia.tabela2()
    return {"tabela1": comparar(r1[r1["populacao"] == pop], t1[t1["dist"] == "lognormal"], mapa),
            "tabela2": comparar(r2[r2["populacao"] == pop], t2[t2["dist"] == "lognormal"], mapa)}


def resumo_curva(d: pd.DataFrame, curva: str, r1: pd.DataFrame, r2: pd.DataFrame,
                 mapa: dict[str, str], k_dp: float = 2.0) -> dict:
    """β*, SSE mínimo, piso de ruído, dp do ruído e faixa {SSE <= mínimo + k_dp * dp}."""
    col, ncol = _COL_CURVA[curva]
    i = d[col].idxmin()
    beta = float(d.loc[i, "beta"])
    comps = _comps_em(r1, r2, beta, mapa)
    comp = (pd.concat(list(comps.values())) if curva == "conjunta" else comps[curva])
    piso, dp = piso_ruido(comp), dp_ruido(comp)
    mn = float(d.loc[i, col])
    ok = d[d[col] <= mn + k_dp * dp]["beta"]
    return {"curva": curva, "beta": beta, "sse": mn, "piso": piso, "dp": dp,
            "lim": mn + k_dp * dp, "faixa_lo": float(ok.min()), "faixa_hi": float(ok.max()),
            "n_faixa": int(len(ok)), "n_concorda": int(d.loc[i, ncol]), "n_celulas": len(comp),
            "n_t1": int(d.loc[i, "n_t1"]), "n_t2": int(d.loc[i, "n_t2"]),
            "n_cel_t1": len(comps["tabela1"]), "n_cel_t2": len(comps["tabela2"]),
            "sse_t1": float(d.loc[i, "sse_t1"]), "sse_t2": float(d.loc[i, "sse_t2"]),
            "grade_lo": float(d["beta"].min()), "grade_hi": float(d["beta"].max())}


def texto_ajuste(res: dict[str, dict], d: pd.DataFrame,
                 comps_final: dict | None = None) -> list[str]:
    """Parágrafos sobre o desajuste do modelo e a sensibilidade a β (tudo calculado).

    ``res``: {curva: resumo_curva} do mapeamento primário; ``d``: curva conjunta."""
    a, b, j = (res[k] for k in CURVAS)
    razao = j["sse"] / j["piso"]
    n_dp = (j["sse"] - j["piso"]) / j["dp"]
    razao2 = b["sse"] / b["piso"]
    n_dp2 = (b["sse"] - b["piso"]) / b["dp"]
    razao1 = a["sse"] / a["piso"]
    parte_t2 = b["sse"] / j["sse"]
    sens = []
    for dlt in (-0.05, 0.05):
        ponto = d.loc[(d["beta"] - (j["beta"] + dlt)).abs().idxmin()]
        sens.append((ponto["beta"], ponto["sse_t1"], ponto["sse_t2"]))
    sens_txt = "; ".join(f"em β = {br(x)}, Tabela 1 {br(s1, 1)} e Tabela 2 {br(s2, 1)}"
                         for x, s1, s2 in sens)
    razoes = [s2 / s1 for _, s1, s2 in sens]
    lin = [f"Ajuste do modelo. No β* conjunto o SSE ({br(j['sse'], 1)}) é {br(razao, 1)} vezes o piso "
           f"de ruído ({br(j['piso'], 1)}), ou {br(n_dp, 1)} dp acima dele. Na Tabela 2 sozinha, "
           f"{br(razao2, 1)} vezes ({br(n_dp2, 1)} dp acima); na Tabela 1, {br(razao1, 1)} vezes. Logo "
           "a família lognormal(β) não reproduz a Tabela 2 no nível do ruído de Monte Carlo, e a faixa "
           "SSE ≤ mínimo + 2 dp mede só o ruído: ela é condicional ao modelo e subestima a incerteza "
           "sobre β, não é um intervalo de confiança.",
           f"O mínimo conjunto vem quase todo da Tabela 2: {br(b['sse'], 1)} dos {br(j['sse'], 1)} "
           f"({br(100 * parte_t2, 0)}%). Por isso β*(Tabela 1) = β*(Tabela 2) pouco significa: a curva da "
           f"Tabela 1 é plana (faixa {br(a['faixa_lo'])} a {br(a['faixa_hi'])}) e qualquer β nessa faixa "
           "lhe serve, de modo que a Tabela 2 escolhe sozinha.",
           f"Sensibilidade do poder em k = 1 e 4 a β: {sens_txt}. A razão SSE da Tabela 2 sobre a da "
           f"Tabela 1 nesses pontos é {br(razoes[0], 0)} e {br(razoes[1], 0)}.",
           ]
    if comps_final is not None:
        lin.append(
            f"Contagens de concordância em β = {br(j['beta'])}: {j['n_t1']}/{j['n_cel_t1']} (Tabela 1) e "
            f"{j['n_t2']}/{j['n_cel_t2']} (Tabela 2) vêm dos blocos da varredura; a tabela de "
            f"concordância geral deste LEIAME ({comps_final['t1']}/{j['n_cel_t1']} e "
            f"{comps_final['t2']}/{j['n_cel_t2']}) vem dos blocos da reprodução final. Os dois "
            "conjuntos de blocos têm sementes distintas (a semente depende do identificador do "
            "bloco), isto é, realizações diferentes de Monte Carlo para o mesmo β; a diferença é "
            "ruído de simulação.")
    return lin


def _figura_conjunta(cj: dict[str, pd.DataFrame], res: dict, mapas, caminho: Path) -> None:
    fig, eixos = plt.subplots(1, len(cj), figsize=(6.5 * len(cj), 4.8), sharey=True)
    for ax, (nome, d) in zip(eixos if len(cj) > 1 else [eixos], cj.items()):
        for cor, curva in zip(("C0", "C1", "C2"), CURVAS):
            col, _ = _COL_CURVA[curva]
            r = res[nome][curva]
            ax.plot(d["beta"], d[col], marker="o", ms=3, color=cor, label=_ROT_CURVA[curva])
            ax.plot([r["beta"]], [r["sse"]], marker="*", ms=14, color=cor, mec="k")
            ax.axhline(r["piso"], color=cor, ls="--", lw=0.8, alpha=0.7)
        ax.set_yscale("log")
        ax.set_xlabel("β (desvio-padrão na escala logarítmica)")
        ax.set_title(f"mapeamento {_NOME_MAPA.get(nome, nome)}", fontsize=9)
        ax.legend(fontsize=7, title="tracejado: piso de ruído", title_fontsize=7)
    virgula_nos_eixos(*(eixos if len(cj) > 1 else [eixos]))
    eixos[0].set_ylabel("SQD (p.p.²), células lognormais")
    fig.tight_layout()
    fig.savefig(caminho, dpi=150)
    plt.close(fig)


def gerar_achado3_conjunto(pasta: Path, pasta_k: Path, saida: Path,
                           mapas: dict[str, dict[str, str]] | None = None) -> dict:
    """achado3.* com três curvas de SSE x β (Tabela 1, Tabela 2, conjunta). Devolve
    {mapa: {curva: resumo_curva}}."""
    from .geradores import LogNormal

    mapas = mapas or {"primario": MAPA_PRIMARIO, "alternativo": MAPA_ALTERNATIVO}
    saida = Path(saida)
    saida.mkdir(parents=True, exist_ok=True)
    r1, r2, cj = curvas_conjuntas(pasta, pasta_k, mapas)
    res = {n: {c: resumo_curva(d, c, r1, r2, mapas[n]) for c in CURVAS} for n, d in cj.items()}

    linhas = []
    for n, d in cj.items():
        for c in CURVAS:
            col, ncol = _COL_CURVA[c]
            cel = res[n][c]["n_celulas"]
            linhas.append(pd.DataFrame({"mapa": n, "curva": c, "beta": d["beta"],
                                        "sse": d[col], "n_concorda": d[ncol], "n_celulas": cel}))
    pd.concat(linhas, ignore_index=True).to_csv(saida / "achado3.csv", index=False)
    _figura_conjunta(cj, res, mapas, saida / "achado3.png")

    p = res["primario"]
    d0 = cj["primario"]
    t = ["# Achado 3: beta da lognormal por engenharia reversa (Tabelas 1 e 2)\n",
         "Por invariância de posição e escala, só o parâmetro de forma β (desvio-padrão na "
         "escala log) importa; o artigo não o informa. Variamos β com R = B = 2000 e comparamos "
         "as células lognormais publicadas: a Tabela 1 (k = 0; 5 combinações x 2 níveis x 3 "
         f"colunas = {p['tabela1']['n_celulas']} células) e a Tabela 2 (k = 1 e 4; 3 combinações "
         f"x 2 níveis x 2 k x 3 colunas = {p['tabela2']['n_celulas']} células). SSE = soma dos "
         "quadrados das discrepâncias simulado menos publicado, em p.p.^2, por tabela e somado "
         f"({p['conjunta']['n_celulas']} células). O poder em k = 1 é muito mais sensível a β do "
         "que a taxa de erro tipo I (k = 0), por isso a Tabela 2 entra no ajuste. A grade é de "
         f"{br(d0['beta'].min())} a {br(d0['beta'].max())} ({len(d0)} valores), refinada com passo "
         "0,01 em torno do mínimo. O mapeamento primário é o nominal; o alternativo é a hipótese "
         "de t(Satt) e t(Glmin) = t agrupado.\n",
         "O piso de ruído é o E[SSE] se as taxas verdadeiras do artigo e da simulação fossem "
         "idênticas: soma, nas células, das variâncias binomiais do simulado e do publicado "
         "(2.000 repetições cada), com a taxa de cada célula estimada pela média entre ambos em "
         "β*. O desvio-padrão desse SSE de ruído (dp) soma, célula a célula, a variância de d^2 "
         "com d ~ N(0, v), isto é, 2 v^2, em que v é a variância binomial da diferença. A faixa "
         "plana é o conjunto de β da grade com SSE ≤ mínimo + 2 dp.\n",
         "| Mapeamento | Curva | Células | β* | SSE mínimo | Piso E[SSE] | dp | Faixa SSE ≤ mín + 2 dp | Dentro do IC em β* | γ1 em β* | γ2 em β* |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for n in res:
        for c in CURVAS:
            r = res[n][c]
            g = LogNormal(r["beta"])
            borda = []
            if r["faixa_lo"] <= r["grade_lo"] + 1e-9:
                borda.append("início da grade")
            if r["faixa_hi"] >= r["grade_hi"] - 1e-9:
                borda.append("fim da grade")
            t.append(f"| {n} | {_ROT_CURVA[c]} | {r['n_celulas']} | {br(r['beta'])} | "
                     f"{br(r['sse'], 1)} | {br(r['piso'], 1)} | {br(r['dp'], 1)} | "
                     f"{br(r['faixa_lo'])} a {br(r['faixa_hi'])} ({r['n_faixa']} {'valor' if r['n_faixa'] == 1 else 'valores'}"
                     + (f"; {', '.join(borda)}" if borda else "") + ") | "
                     f"{r['n_concorda']}/{r['n_celulas']} | {br(g.assimetria)} | {br(g.curtose)} |")
    t.append("")
    for n in res:
        a, b, c = (res[n][k] for k in CURVAS)
        dif = a["beta"] - b["beta"]
        sup = a["faixa_lo"] <= b["faixa_hi"] and b["faixa_lo"] <= a["faixa_hi"]
        t.append(f"- **{n}**: β*(Tabela 1) = {br(a['beta'])} e β*(Tabela 2) = {br(b['beta'])} "
                 f"(diferença {brs(dif)}); as faixas planas "
                 + ("se sobrepõem" if sup else "não se sobrepõem")
                 + f" ({br(a['faixa_lo'])} a {br(a['faixa_hi'])} contra {br(b['faixa_lo'])} a "
                 f"{br(b['faixa_hi'])}). O β* conjunto é {br(c['beta'])}, com faixa "
                 f"{br(c['faixa_lo'])} a {br(c['faixa_hi'])}; nele a Tabela 1 tem SSE "
                 f"{br(c['sse_t1'], 1)} ({c['n_t1']}/{c['n_cel_t1']} dentro do IC) e a Tabela 2 "
                 f"{br(c['sse_t2'], 1)} ({c['n_t2']}/{c['n_cel_t2']}).")
    t += ["", *[x + "\n" for x in texto_ajuste(res["primario"], cj["primario"])]]
    j = res["primario"]["conjunta"]
    t.append(f"Os β*, as faixas e as contagens acima ({j['n_t1']}/{j['n_cel_t1']} na Tabela 1 e "
             f"{j['n_t2']}/{j['n_cel_t2']} na Tabela 2 em β = {br(j['beta'])}) vêm dos blocos da "
             "varredura. A reprodução final usa blocos novos, com outra realização de Monte Carlo "
             "(a semente depende do identificador do bloco); suas contagens de concordância para o "
             "mesmo β, em `LEIAME.md`, podem diferir das da varredura por ruído de simulação.\n")
    # estado em beta = 1,65 (valor anterior), se estiver na grade
    c0 = cj["primario"]
    if (c0["beta"] - 1.65).abs().min() < 1e-9:
        l = c0.loc[(c0["beta"] - 1.65).abs().idxmin()]
        t.append(f"- Em β = 1,65 (o valor estimado só pela Tabela 1, mapeamento primário): "
                 f"Tabela 1 SSE {br(l['sse_t1'], 1)} ({int(l['n_t1'])}/{p['tabela1']['n_celulas']}), "
                 f"Tabela 2 SSE {br(l['sse_t2'], 1)} ({int(l['n_t2'])}/{p['tabela2']['n_celulas']}).")
    g0 = LogNormal(0.0998)
    t += ["",
          "## Contraste com a leitura literal de CV = 10%\n",
          "Se a lognormal tivesse coeficiente de variação 10% (σ/μ = 0,1), β ≈ 0,0998 e a "
          f"assimetria seria γ1 = {br(g0.assimetria)} (γ2 = {br(g0.curtose)}), quase simétrica. "
          "As taxas de rejeição publicadas pedem uma população bem mais assimétrica, com os γ1 "
          "e γ2 de β* na tabela acima.\n"]
    (saida / "achado3.md").write_text("\n".join(t), encoding="utf-8")
    return res
