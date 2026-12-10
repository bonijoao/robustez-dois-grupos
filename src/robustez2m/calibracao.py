"""Calibração de custo: mede blocos reais da grade e extrapola o tempo da grade inteira."""

from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd

from . import cenarios, execucao
from .fleishman import pontos_grade
from .geradores import Fleishman
from .motor import executar_bloco

N_VALIDACAO = 12


def medir(pasta: Path, populacao=Fleishman(1.0, 3.0),
          combinacoes=((5, 5), (5, 60), (60, 60)),
          n_rep: int = 10_000, B: int = 2_000) -> pd.DataFrame:
    """Roda cada bloco (``processos=1``), cronometra e grava o Parquet na ``pasta``.

    Os blocos vêm de ``cenarios.bloco_grade``, então são blocos reais da grade e as
    execuções posteriores os pulam. Se o arquivo já existe e é válido, ele não é
    reescrito, mas o bloco é executado de novo só para cronometrar (a medida precisa
    do tempo); o resultado é determinístico e descartado.
    """
    pasta = Path(pasta)
    pasta.mkdir(parents=True, exist_ok=True)
    sha = execucao._git_sha()
    linhas = []
    for n1, n2 in combinacoes:
        b = cenarios.bloco_grade(populacao, n1, n2, n_rep, B)
        destino = pasta / b.arquivo
        cron: dict[str, float] = {}
        t0 = perf_counter()
        if destino.exists():
            if not execucao._compativel(destino, b):
                raise RuntimeError(f"arquivo existente incompatível com o bloco: {b.arquivo}")
            executar_bloco(b, cronometro=cron)
        else:
            execucao.gravar_bloco(b, pasta, sha, cronometro=cron)
        linhas.append({"n1": n1, "n2": n2, "segundos": perf_counter() - t0,
                       **{t: cron.get(t, 0.0) for t in b.testes}})
        print(f"medido {b.id}: {linhas[-1]['segundos']:.1f} s", flush=True)
    return pd.DataFrame(linhas)


def _ajustar(N, y):
    b, a = np.polyfit(np.asarray(N, float), np.asarray(y, float), 1)
    return a, b


def extrapolar(medidas: pd.DataFrame, n_populacoes: int, processos: int,
               combinacoes=cenarios.COMBINACOES) -> dict:
    """Ajusta segundos = a + b (n1 + n2) e aplica às combinações da grade.

    ``n_populacoes`` é o total de populações (grade mais validação); cada uma roda
    todas as ``combinacoes``. O ajuste de mínimos quadrados usa as medidas; a escala
    por teste usa o mesmo ajuste em cada coluna de teste.
    """
    N = (medidas.n1 + medidas.n2).to_numpy()
    a, b = _ajustar(N, medidas.segundos)
    por_comb = {(n1, n2): a + b * (n1 + n2) for n1, n2 in combinacoes}
    cpu_s = n_populacoes * sum(por_comb.values())
    por_teste = {}
    for t in cenarios.TESTES_TODOS:
        if t in medidas.columns:
            at, bt = _ajustar(N, medidas[t])
            por_teste[t] = n_populacoes * sum(at + bt * (n1 + n2) for n1, n2 in combinacoes) / 3600
    cpu_h = cpu_s / 3600
    return {"a": a, "b": b, "por_combinacao": por_comb, "por_teste": por_teste,
            "n_populacoes": n_populacoes, "processos": processos,
            "cpu_horas": cpu_h, "horas_parede": cpu_h / processos}


def n_populacoes_total() -> int:
    return len(pontos_grade()) + N_VALIDACAO


def relatorio_md(medidas: pd.DataFrame, r: dict, eficiencia: float = 0.7) -> str:
    testes = [t for t in cenarios.TESTES_TODOS if t in medidas.columns]
    L = ["# Calibração de custo da grade", ""]
    L += ["## Blocos medidos (um processo)", "",
          "| n1 | n2 | segundos | " + " | ".join(testes) + " |",
          "|" + "---|" * (3 + len(testes))]
    for _, m in medidas.iterrows():
        L.append(f"| {int(m.n1)} | {int(m.n2)} | {m.segundos:.1f} | "
                 + " | ".join(f"{m[t]:.1f}" for t in testes) + " |")
    tot = {t: medidas[t].sum() for t in testes}
    soma = sum(tot.values()) or 1.0
    L += ["", "## Tempo por teste nos blocos medidos", "",
          "| teste | segundos | parcela | horas de CPU na grade (extrapolado) |", "|---|---|---|---|"]
    for t in sorted(testes, key=lambda t: -tot[t]):
        L.append(f"| {t} | {tot[t]:.1f} | {100 * tot[t] / soma:.1f}% | {r['por_teste'].get(t, float('nan')):.1f} |")
    P = r["processos"]
    L += ["", "## Extrapolação", "",
          f"Ajuste segundos = a + b (n1 + n2): a = {r['a']:.2f}, b = {r['b']:.3f}.",
          f"Populações: {r['n_populacoes']} (grade de Fleishman mais {N_VALIDACAO} da validação), "
          "cada uma nas 6 combinações.", "",
          "| combinação | segundos por bloco |", "|---|---|"]
    for (n1, n2), s in r["por_combinacao"].items():
        L.append(f"| ({n1}, {n2}) | {s:.1f} |")
    L += ["", f"- Horas de CPU: {r['cpu_horas']:.1f}",
          f"- Horas de parede com {P} processos (escala perfeita): {r['horas_parede']:.1f}",
          f"- Horas de parede com {P} processos a {eficiencia:.0%} de eficiência (conservador): "
          f"{r['horas_parede'] / eficiencia:.1f}", "",
          f"A escala perfeita é otimista: {P} processos numa CPU de 24 threads compartilhada "
          "tendem a escalar abaixo do linear.", "",
          "## Ordem de corte se o custo for recusado (spec 6.4)", "",
          "1. B = 999 na grade.",
          "2. Só as combinações (5,5), (5,60) e (60,60).", "",
          "O número de repetições (10.000) nunca entra no corte. Qualquer corte muda os ids dos "
          "blocos, e a calibração deve ser refeita com os novos parâmetros.", ""]
    return "\n".join(L)
