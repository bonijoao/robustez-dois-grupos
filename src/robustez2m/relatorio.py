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
