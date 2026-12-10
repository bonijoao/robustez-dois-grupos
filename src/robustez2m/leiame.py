"""LEIAME das saídas da grade: conferência no ponto normal e proveniência."""

import itertools
import json
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

from . import testes
from .analise import ic_clopper_pearson

LIMITE_ENUMERACAO = 200_000


def tamanho_exato_wmw(n1: int, n2: int, alfa: float = 0.05,
                      limite: int = LIMITE_ENUMERACAO) -> float | None:
    """Tamanho exato (%) do WMW assintótico, por enumeração das alocações dos postos 0..N-1.

    Sob H0 sem empates todas as C(N, n1) alocações são equiprováveis; o tamanho é a fração
    delas com p <= alfa. Devolve ``None`` se C(N, n1) > ``limite``.
    """
    N = n1 + n2
    if comb(N, n1) > limite:
        return None
    x = np.arange(N, dtype=float)
    cs = [list(c) for c in itertools.combinations(range(N), n1)]
    A = np.array([x[c] for c in cs])
    B = np.array([np.delete(x, c) for c in cs])
    return 100.0 * float(np.mean(testes.p_wmw(A, B) <= alfa))


def tamanho_discreto_perm(n1: int, n2: int, alfa: float = 0.05,
                          limite: int = LIMITE_ENUMERACAO) -> float | None:
    """Maior tamanho (%) atingível pelo teste de permutação exato bilateral da diferença de médias.

    É o maior m / C(N, n1) <= alfa, com m par (a alocação complementar dá o mesmo |diferença|).
    Devolve ``None`` se C(N, n1) > ``limite``.
    """
    c = comb(n1 + n2, n1)
    if c > limite:
        return None
    m = 2 * int(np.floor(alfa * c / 2 + 1e-12))
    return 100.0 * m / c


def _fmt(v: float) -> str:
    return f"{v:.2f}".replace(".", ",")


def linhas_ponto_normal(df: pd.DataFrame, rotulo: str = "") -> list[str]:
    """Linhas da tabela para os testes t_clas, perm e wmw em k = 0, alfa = 5%.

    ``df`` já deve estar restrito à população normal. Referência: 5% (t_clas, perm) ou o
    tamanho exato por enumeração (wmw, quando viável).
    """
    n = df[(df.k == 0) & (df.alfa == 0.05) & df.teste.isin(["t_clas", "perm", "wmw"])]
    n = n.sort_values(["n1", "n2", "teste"])
    out = []
    for _, r in n.iterrows():
        lo, hi = ic_clopper_pearson(int(r.n_rej), int(r.n_rep))
        ex = tamanho_exato_wmw(int(r.n1), int(r.n2)) if r.teste == "wmw" else None
        di = tamanho_discreto_perm(int(r.n1), int(r.n2)) if r.teste == "perm" else None
        if r.teste == "wmw" and ex is None:
            ref, ok = "—", "—"
        else:
            refv = ex if ex is not None else (di if di is not None else 5.0)
            ref = _fmt(refv) + (" (exato)" if ex is not None else " (discreto)" if di is not None else "")
            ok = "sim" if lo * 100 <= refv <= hi * 100 else "não"
        ic = f"{_fmt(100 * lo)} a {_fmt(100 * hi)}"
        out.append(f"| {rotulo}({int(r.n1)}, {int(r.n2)}) | {r.teste} | "
                   f"{_fmt(100 * r.n_rej / r.n_rep)} | {ic} | {ref} | {ok} |")
    return out


_CAB = "| (n₁, n₂) | teste | simulado (%) | IC 99% (%) | referência (%) | dentro |\n|---|---|---|---|---|---|"


def _proveniencia(p: dict) -> str:
    def etapa(nome, e):
        return (f"- {nome}: {e['blocos']} blocos; início {e['inicio']}, fim {e['fim']} "
                f"(duração {e['duracao']}). {e.get('observacao', '')}".rstrip())

    return "\n".join([
        f"- Código: commit `{p['commit_codigo']}` ({p['commit_descricao']}), executado em "
        f"`{p['servidor']}`.",
        f"- Máquina: {p['maquina']}; {p['sistema']}.",
        f"- Execução: {p['processos']} processos de trabalho, prioridade {p['prioridade']}.",
        f"- Software: Python {p['python']}, uv {p['uv']}.",
        etapa("Calibração", p["calibracao"]),
        etapa("Grade", p["grade"]),
        etapa("Validação externa", p["validacao"]),
        f"- Fonte dos tempos: {p['fonte_tempos']}",
    ])


def gerar(pasta: Path) -> str:
    """Monta o texto do LEIAME a partir dos resumos e de ``proveniencia.json`` em ``pasta``."""
    pasta = Path(pasta)
    g = pd.read_parquet(pasta / "resumo_grade.parquet")
    v = pd.read_parquet(pasta / "resumo_validacao.parquet")
    prov = json.loads((pasta / "proveniencia.json").read_text(encoding="utf-8"))
    n_pontos = g[["g1", "g2"]].drop_duplicates().shape[0]
    grade = linhas_ponto_normal(g[(g.g1 == 0) & (g.g2 == 0)])
    val = linhas_ponto_normal(v[v.dist == "normal"])
    pm = g[(g.k == 0) & (g.alfa == 0.05) & (g.teste == "perm") & (g.n1 == 5) & (g.n2 == 5)]
    nota = (f"Nota: o p-valor de Monte Carlo (1+#)/(B+1) fica ligeiramente abaixo desse teto. "
            f"A média da taxa do perm em (5, 5) sobre os {len(pm)} pontos da grade é "
            f"{_fmt(pm.taxa.mean())}%.")
    return f"""# Grade de Fleishman e validação externa: saídas

Gerado por `leiame-grade --saida saidas/grade` (módulo `robustez2m.leiame`). Não editar à mão.

- `resumo_grade.parquet`: {len(g)} linhas, {g.bloco_id.nunique()} blocos, {n_pontos} pontos (γ₁, γ₂), 9 testes, k = 0 a 4, α = 5% e 1%, R = {int(g.n_rep.iloc[0])} por bloco.
- `resumo_validacao.parquet`: {len(v)} linhas, {v.bloco_id.nunique()} blocos, {v.populacao.nunique()} populações.
- Colunas: `bloco_id, populacao, dist, g1, g2, n1, n2, k, alfa, teste, n_rej, n_rep, taxa` (`taxa` em %).
- `regiao_viavel.{{csv,png}}`: região viável do sistema de Fleishman; `calibracao.md`: custo medido antes da execução; `proveniencia.json`: fatos da execução (fonte da seção abaixo).

## Proveniência

{_proveniencia(prov)}

## Conferência no ponto normal (γ₁ = γ₂ = 0, k = 0, α = 5%)

Taxa simulada contra o tamanho de referência, com IC de Clopper–Pearson de 99%. Para o t clássico a referência é o nominal (5%). Para a permutação é o maior tamanho atingível pelo teste exato bilateral (m/C(N, n₁) ≤ 5%, com m par), quando C(N, n₁) ≤ 200 mil (discreto), e o nominal nas demais. O WMW assintótico com correção de continuidade é livre de distribuição e conservador em amostras pequenas; sua referência é o tamanho exato, obtido por enumeração de todas as alocações de postos quando há no máximo {LIMITE_ENUMERACAO // 1000} mil (— nas demais).

### Grade (população de Fleishman com γ₁ = γ₂ = 0)

{_CAB}
""" + "\n".join(grade) + f"""

### Validação externa (população `Normal()`)

{_CAB}
""" + "\n".join(val) + f"""

{nota}

## Como regenerar

No servidor (ver `scripts/servidor/README.md`): `grade --processos 16 --pasta resultados/grade`, `validacao --processos 16 --pasta resultados/validacao` e, para cada pasta, `resumo --pasta <pasta> --saida saidas/grade/resumo_<nome>.parquet`. Depois, com os resumos e `proveniencia.json` em `saidas/grade`: `leiame-grade --saida saidas/grade`.
"""


def escrever(pasta: Path) -> Path:
    pasta = Path(pasta)
    destino = pasta / "LEIAME.md"
    destino.write_text(gerar(pasta), encoding="utf-8")
    return destino
