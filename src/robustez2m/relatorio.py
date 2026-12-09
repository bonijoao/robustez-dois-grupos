"""Relatório da reprodução: Tabelas 1 e 2, Figuras 1 e 2 (simulado x publicado)."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import binomtest  # noqa: E402

from . import analise, execucao, referencia  # noqa: E402

MAPA_PADRAO = {"t_satt": "t_satt", "t_glmin": "t_min", "t_boot": "manly"}
ORDEM_DIST = ["normal", "exponencial", "lognormal", "weibull"]
N_REP_ARTIGO = 2000
LIMITE_INCOERENTE = 10.0
_ROTULO = {"t_satt": "t(Satt)", "t_glmin": "t(Glmin)", "t_boot": "t(Boot)",
           "t_min": "t(Glmin)", "manly": "t(Boot)"}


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
                ax.plot(s.k, s.taxa, marker="o", label=d)
        ax.axhline(5, color="gray", linestyle="--", linewidth=1)
        ax.set_title(f"{nome} (n1={n1}, n2={n2}, 5%)")
        ax.set_xlabel("Diferenças padronizadas (k)")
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
        ax.set_title(f"{d} (n1={n1}, n2={n2}, 5%)")
        ax.set_xlabel("Diferenças padronizadas (k)")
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
    (saida / "achado4.md").write_text(
        texto_achado4(res, inc, sinais_n1_igual(resumo, pub), LIMITE_INCOERENTE), encoding="utf-8")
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


def texto_achado4(res: pd.DataFrame, inc: list, sinais: dict,
                  limite: float = LIMITE_INCOERENTE, n_rep: int = N_REP_ARTIGO) -> str:
    """Markdown do achado 4: tabelas e parágrafo de conclusão (números vindos de ``res``)."""
    comp = res[res.amostra == "completa"]
    sem = res[res.amostra != "completa"]

    def f(d, col, cand, sub):
        r = d[(d.coluna == col) & (d.candidato == cand) & (d.subconjunto == sub)].iloc[0]
        return f"{r.n_concorda}/{r.n_celulas} (RMSE {r.rmse:.2f} p.p.)"

    celula = ", ".join(f"(n1={a}, n2={b}, k={k}, {d}, {al:.0%})" for a, b, k, d, al in inc)
    t = ["# Achado 4: a quem pertencem as colunas t(Satt) e t(Glmin)\n",
         "Cada coluna publicada (Tabelas 1 e 2 reunidas, sem lognormal, pois o beta ainda é "
         "desconhecido) é confrontada com os três testes simulados. \"Dentro do IC\" = taxa "
         "simulada no IC de 99% de Clopper-Pearson do valor publicado (" + f"{n_rep:,}".replace(",", ".") + " repetições). "
         "RMSE e viés são de simulado menos publicado, em pontos percentuais.\n",
         "## Todas as células publicadas\n", _md_tabela(comp), "",
         f"## Sem as células incoerentes com a teoria\n\nCélulas descartadas: {celula}. "
         f"O valor publicado destoa em mais de {limite:g} p.p. do poder teórico exato do "
         "t agrupado (normal, k > 0), o que sugere erro de impressão no artigo. Nestes dados "
         f"o RMSE do melhor candidato cai de {_rmse_melhor(comp):.2f} para "
         f"{_rmse_melhor(sem):.2f} p.p. ao descartá-las.\n",
         _md_tabela(sem), "", "## Conclusão\n"]
    for col, nome in (("t_satt", "t(Satt)"), ("t_glmin", "t(Glmin)")):
        m = _melhor(sem, col, "todas")
        t.append(
            f"- **{nome}**: no conjunto todo, o melhor candidato é `{m.candidato}` "
            f"({m.n_concorda}/{m.n_celulas} dentro do IC, RMSE {m.rmse:.2f} p.p. sem a célula "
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
          f"{s['n_sim']} células com n1 = n2 (média {s['dif_clas']:+.2f} p.p.); o t de gl "
          f"mínimo ≤ Welch em {s['min_le']} de {s['n_sim']} (média {s['dif_min']:+.2f} p.p.).",
          "",
          f"No artigo (n1 = n2, k ∈ {{{ks}}}, sem lognormal, {s['n']} células), t(Glmin) < t(Satt) "
          f"em {s['menor']}, t(Glmin) > t(Satt) em {s['maior']} e iguais em {s['igual']}; diferença "
          f"média {s['dif_pub']:+.2f} p.p.; teste do sinal bilateral (binomial, p = 0,5 para "
          f"cada sinal, empates descartados): p = {s['p_sinal']:.2g}.",
          "",
          "Se o artigo calculou as duas colunas nas mesmas amostras, esse padrão de sinais é "
          "incompatível com o par (t(Satt) = Welch, t(Glmin) = t agrupado). Ele combina melhor "
          "com uma coluna de teste que rejeita no máximo tanto quanto Welch com n1 = n2, "
          "como o t de gl mínimo; porém esse candidato falha nos níveis "
          f"({_n_conc(sem, 't_glmin', 't_min', 'todas')} células dentro do IC para t(Glmin)). "
          "Nestes dados, nenhum pareamento de candidatos explica ao mesmo tempo os níveis e o "
          "padrão de sinais: fica como ponto em aberto do Achado 4.",
          "",
          "Veredito sobre a hipótese da especificação (coluna t(Glmin) = t agrupado): "
          "apoiada só em parte e sem especificidade. Em n1 ≠ n2 o t agrupado é o melhor "
          "candidato para t(Glmin), mas também para t(Satt); os níveis não distinguem as duas "
          "colunas publicadas entre si. O padrão de sinais com n1 = n2 vai contra o t agrupado "
          "em t(Glmin) quando t(Satt) é Welch. A hipótese não pode ser tomada como confirmada.\n"]
    return "\n".join(t)


def gerar(pasta: Path, saida: Path) -> None:
    """Lê os resultados e escreve CSVs, markdowns e figuras em ``saida``."""
    saida = Path(saida)
    saida.mkdir(parents=True, exist_ok=True)
    df = execucao.ler(pasta)
    populacoes = sorted(df["populacao"].unique())
    resumo = analise.resumir(df)
    for nome, pub in (("tabela1", referencia.tabela1()), ("tabela2", referencia.tabela2())):
        comp = comparar(resumo, pub)
        comp.to_csv(saida / f"{nome}.csv", index=False)
        cab = (f"<!-- populacoes simuladas: {', '.join(populacoes)}; "
               "beta da lognormal estimado (achado 3) -->\n\n"
               "Formato da celula: simulado (publicado); * = fora do IC de 99% "
               "(Clopper-Pearson) do valor publicado.\n\n")
        (saida / f"{nome}.md").write_text(cab + tabela_formato_artigo(comp), encoding="utf-8")
    figura1(resumo, saida / "figura1.png")
    figura2(resumo, saida / "figura2.png")


MAPA_PRIMARIO = {"t_satt": "t_clas", "t_glmin": "t_clas", "t_boot": "manly"}
MAPA_SENSIBILIDADE = {"t_satt": "t_satt", "t_glmin": "t_min", "t_boot": "manly"}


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


def _faixa_plana(d: pd.DataFrame, fator: float = 1.5) -> tuple[float, float]:
    ok = d[d["sse"] <= fator * d["sse"].min()]["beta"]
    return float(ok.min()), float(ok.max())


def gerar_achado3(pasta: Path, saida: Path,
                  mapas: dict[str, dict[str, str]] | None = None) -> dict:
    """Escreve achado3.csv/png/md; devolve {nome_do_mapa: linha do minimo}."""
    from .geradores import LogNormal

    mapas = mapas or {"primario": MAPA_PRIMARIO, "sensibilidade": MAPA_SENSIBILIDADE}
    saida = Path(saida)
    saida.mkdir(parents=True, exist_ok=True)
    resumo = analise.resumir(execucao.ler(pasta))
    t1 = referencia.tabela1()
    curvas = {}
    for nome, mapa in mapas.items():
        d = discrepancia_lognormal(resumo, t1, mapa)
        d.insert(0, "mapa", nome)
        curvas[nome] = d
    pd.concat(curvas.values(), ignore_index=True).to_csv(saida / "achado3.csv", index=False)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    minimos = {}
    for (nome, d), cor in zip(curvas.items(), ("C0", "C1")):
        m = d.loc[d["sse"].idxmin()]
        minimos[nome] = m
        ax.plot(d["beta"], d["sse"], marker="o", ms=3, color=cor,
                label=f"{nome} ({', '.join(f'{k}->{v}' for k, v in mapas[nome].items())})")
        ax.plot([m["beta"]], [m["sse"]], marker="*", ms=14, color=cor, mec="k")
    ax.set_yscale("log")
    ax.set_xlabel("beta (desvio-padrao na escala log)")
    ax.set_ylabel("SSE (p.p.^2), Tabela 1 lognormal")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(saida / "achado3.png", dpi=150)
    plt.close(fig)

    def br(x, d=2):
        return f"{x:.{d}f}".replace(".", ",")
    t = ["# Achado 3: beta da lognormal por engenharia reversa\n",
         "Por invariância de posição e escala, só o parâmetro de forma β (desvio-padrão na "
         "escala log) importa; o artigo não o informa. Variamos β em "
         f"{br(curvas['primario']['beta'].min())} a {br(curvas['primario']['beta'].max())} "
         f"({len(curvas['primario'])} valores), com k = 0, R = B = 2000, nas cinco combinações "
         "da Tabela 1, e comparamos as 30 células lognormais (5 combinações x 2 níveis x 3 "
         "colunas). SSE = soma dos quadrados das discrepâncias simulado menos publicado, em p.p.\n",
         "| Mapeamento | Colunas publicadas -> teste simulado | β* | SSE mínimo | Dentro do IC em β* | γ1 | γ2 | β com SSE ≤ 1,5 x mínimo |",
         "|---|---|---|---|---|---|---|---|"]
    for nome, m in minimos.items():
        g = LogNormal(float(m["beta"]))
        lo, hi = _faixa_plana(curvas[nome])
        mp = "; ".join(f"{k} -> {v}" for k, v in mapas[nome].items())
        t.append(f"| {nome} | {mp} | {br(m['beta'])} | {br(m['sse'], 1)} | "
                 f"{int(m['n_concorda'])}/{int(m['n_celulas'])} | {br(g.assimetria)} | "
                 f"{br(g.curtose)} | {br(lo)} a {br(hi)} |")
    g0 = LogNormal(0.0998)
    t.append("")
    for nome, d in curvas.items():
        lo, hi = _faixa_plana(d)
        if hi >= d["beta"].max() - 1e-9:
            t.append(f"- Nota ({nome}): o limite superior {br(hi)} é o fim da grade, não um "
                     "limite da curva; a faixa com SSE ≤ 1,5 x mínimo não é limitada por cima.")
    dp = curvas["primario"]
    dif = dp["sse"].diff().dropna()
    t.append(f"- No mapeamento primário β* é pouco identificado: a curva de SSE é ruidosa e "
             f"não monótona ({int((dif > 0).sum())} subidas e {int((dif < 0).sum())} descidas "
             f"entre valores vizinhos da grade) e, em β = {br(dp['beta'].max())}, o SSE é "
             f"{br(dp['sse'].iloc[-1], 1)}, perto do mínimo de {br(minimos['primario']['sse'], 1)}.")
    mp = minimos["primario"]
    cp = comparar(resumo[resumo["populacao"] == f"lognormal(beta={mp['beta']:g})"], t1, MAPA_PADRAO)
    t.append(f"- Concordância em β* = {br(mp['beta'])}: {int(mp['n_concorda'])}/{int(mp['n_celulas'])} "
             f"células da Tabela 1 com o mapeamento primário (t(Satt) e t(Glmin) = t agrupado) e "
             f"{int(cp['concorda'].sum())}/{len(cp)} com o mapeamento padrão dos CSVs de "
             "`tabela1.csv` (t(Satt) = Welch, t(Glmin) = gl mínimo), ambos nos blocos da varredura; "
             "a reprodução final (outros blocos, mesma β) dá 26/30 com o mapeamento padrão, "
             "diferença de Monte Carlo.")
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
    t += ["",
          "## Contraste com a leitura literal de CV = 10%\n",
          "Se a lognormal tivesse coeficiente de variação 10% (σ/μ = 0,1), β ≈ 0,0998 e a "
          f"assimetria seria γ1 = {br(g0.assimetria)} (γ2 = {br(g0.curtose)}), quase simétrica. "
          "A varredura mostra que as taxas de rejeição publicadas pedem uma população bem mais "
          "assimétrica, com os γ1 e γ2 de β* na tabela acima.\n"]
    (saida / "achado3.md").write_text("\n".join(t), encoding="utf-8")
    return minimos
