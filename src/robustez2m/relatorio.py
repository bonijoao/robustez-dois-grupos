"""Relatório da reprodução: Tabelas 1 e 2, Figuras 1 e 2 (simulado x publicado)."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from . import analise, execucao, referencia  # noqa: E402

MAPA_PADRAO = {"t_satt": "t_satt", "t_glmin": "t_min", "t_boot": "manly"}
ORDEM_DIST = ["normal", "exponencial", "lognormal", "weibull"]
N_REP_ARTIGO = 2000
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
                        limite: float = 10.0) -> list[tuple]:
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
        texto_achado4(res, inc, _sinais_tabela2(resumo, pub)), encoding="utf-8")
    return res


def _sinais_tabela2(resumo: pd.DataFrame, pub: pd.DataFrame) -> dict:
    """Tabela 2, n1 = n2, k = 1, sem lognormal: t(Glmin) - t(Satt) publicado e simulado."""
    p = pub[(pub.n1 == pub.n2) & (pub.k == 1) & (pub.dist != "lognormal")
            & pub.coluna.isin(["t_satt", "t_glmin"])]
    w = p.pivot_table(index=["n1", "n2", "dist", "alfa"], columns="coluna", values="valor")
    s = resumo[(resumo.n1 == resumo.n2) & (resumo.k == 1) & (resumo.dist != "lognormal")]
    s = s.pivot_table(index=["n1", "n2", "dist", "alfa"], columns="teste",
                      values="taxa").add_prefix("sim_")
    w = w.join(s)
    d = w["t_glmin"] - w["t_satt"]
    return {"n": len(w), "menor": int((d < 0).sum()), "igual": int((d == 0).sum()),
            "dif_pub": float(d.mean()),
            "dif_clas": float((w["sim_t_clas"] - w["sim_t_satt"]).mean()),
            "dif_min": float((w["sim_t_min"] - w["sim_t_satt"]).mean()),
            "dif_min_5_5": float((w.loc[5, "sim_t_min"] - w.loc[5, "sim_t_satt"]).mean())}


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


def _melhor(df: pd.DataFrame, coluna: str, sub: str) -> pd.Series:
    d = df[(df.coluna == coluna) & (df.subconjunto == sub)]
    return d.sort_values(["n_concorda", "rmse"], ascending=[False, True]).iloc[0]


def texto_achado4(res: pd.DataFrame, inc: list, sinais: dict) -> str:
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
         "simulada no IC de 99% de Clopper-Pearson do valor publicado (2.000 repetições). "
         "RMSE e viés são de simulado menos publicado, em pontos percentuais.\n",
         "## Todas as células publicadas\n", _md_tabela(comp), "",
         f"## Sem as células incoerentes com a teoria\n\nCélulas descartadas: {celula}. "
         "O valor publicado destoa em mais de 10 p.p. do poder teórico exato do t agrupado "
         "(normal, k > 0), o que indica erro de impressão no artigo; uma única célula assim "
         "domina o RMSE da tabela completa.\n",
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
    t += ["",
          "Com n1 = n2 as estatísticas do t agrupado e do t de Welch coincidem, e os dois "
          "candidatos ficam praticamente empatados; o que separa as hipóteses é o caso n1 ≠ n2, "
          "onde as duas colunas publicadas se aproximam do t agrupado e se afastam do t de "
          "Welch simulado (ver tabela). O candidato de gl mínimo não explica nenhuma das duas "
          "colunas em nenhum subconjunto.",
          "",
          f"Observação da Tabela 2 (n1 = n2, k = 1, {s['n']} células sem lognormal): o artigo traz "
          f"t(Glmin) menor que t(Satt) em {s['menor']} delas (igual em {s['igual']}), com "
          f"diferença média de {s['dif_pub']:+.2f} p.p. No simulado, t agrupado menos Welch "
          f"é {s['dif_clas']:+.2f} p.p. em média e t de gl "
          f"mínimo menos Welch é {s['dif_min']:+.2f} p.p. ({s['dif_min_5_5']:+.2f} p.p. em "
          "(5,5)). Logo o sinal da diferença publicada (Glmin < Satt) contradiz a hipótese de "
          "que t(Glmin) seja o t agrupado, mas a magnitude é bem menor que a do t de gl mínimo; "
          "as taxas publicadas de t(Glmin) e t(Satt) em n1 = n2 estão, quase sempre, "
          "dentro do IC de ambos os candidatos, de modo que a diferença de décimos de ponto "
          "percentual é indistinguível de ruído de Monte Carlo (EP ≈ 0,5 p.p. a 5%) e não "
          "decide a questão.",
          "",
          "Veredito sobre a hipótese da especificação (coluna t(Glmin) = t agrupado): "
          "apoiada só em parte e sem especificidade. Em n1 ≠ n2 o t agrupado é o melhor "
          "candidato para t(Glmin), mas também o é para t(Satt); portanto os dados não "
          "distinguem as duas colunas publicadas entre si (ambas se comportam como o t "
          "agrupado em n1 ≠ n2, e a de Welch simulada fica abaixo do publicado). Em n1 = n2 "
          "nenhum candidato regular se separa dos demais, e o sinal Glmin < Satt da "
          "Tabela 2 vai contra o t agrupado. A hipótese não pode ser tomada como confirmada.\n"]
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
               "beta da lognormal provisorio -->\n\n"
               "Formato da celula: simulado (publicado); * = fora do IC de 99% "
               "(Clopper-Pearson) do valor publicado.\n\n")
        (saida / f"{nome}.md").write_text(cab + tabela_formato_artigo(comp), encoding="utf-8")
    figura1(resumo, saida / "figura1.png")
    figura2(resumo, saida / "figura2.png")
