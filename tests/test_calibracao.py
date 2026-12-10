import pandas as pd
import pytest

from robustez2m import calibracao, cenarios, execucao
from robustez2m.geradores import Fleishman


def test_extrapolar_linear():
    medidas = pd.DataFrame({"n1": [5, 5, 60], "n2": [5, 60, 60],
                            "segundos": [10.0, 65.0, 120.0]})
    # a = 0, b = 1 (N = 10, 65, 120): segundos = N
    r = calibracao.extrapolar(medidas, n_populacoes=1, processos=1)
    soma = sum(n1 + n2 for n1, n2 in cenarios.COMBINACOES)
    assert r["cpu_horas"] == pytest.approx(soma / 3600, abs=1e-9)
    assert r["horas_parede"] == pytest.approx(soma / 3600, abs=1e-9)
    assert len(r["por_combinacao"]) == 6
    r2 = calibracao.extrapolar(medidas, n_populacoes=3, processos=4)
    assert r2["cpu_horas"] == pytest.approx(3 * soma / 3600, abs=1e-9)
    assert r2["horas_parede"] == pytest.approx(r2["cpu_horas"] / 4, abs=1e-12)


def test_medir_grava_blocos_validos_e_cronometra(tmp_path):
    comb = ((5, 5), (5, 10))
    df = calibracao.medir(tmp_path, Fleishman(1.0, 3.0), comb, n_rep=20, B=19)
    assert list(df.n1) == [5, 5] and list(df.n2) == [5, 10]
    for t in cenarios.TESTES_TODOS:
        assert (df[t] > 0).all()
    assert (df.segundos > 0).all()
    blocos = [cenarios.bloco_grade(Fleishman(1.0, 3.0), n1, n2, 20, 19) for n1, n2 in comb]
    for b in blocos:
        assert execucao._compativel(tmp_path / b.arquivo, b)
    antes = [(tmp_path / b.arquivo).stat().st_mtime_ns for b in blocos]
    execucao.executar(blocos, tmp_path, processos=1)  # retomada: pula tudo
    assert antes == [(tmp_path / b.arquivo).stat().st_mtime_ns for b in blocos]
    # segunda medição não reescreve o arquivo existente
    df2 = calibracao.medir(tmp_path, Fleishman(1.0, 3.0), comb, n_rep=20, B=19)
    assert antes == [(tmp_path / b.arquivo).stat().st_mtime_ns for b in blocos]
    assert (df2.segundos > 0).all()


def test_relatorio_md_traz_secoes(tmp_path):
    df = calibracao.medir(tmp_path, Fleishman(1.0, 3.0), ((5, 5), (5, 10), (10, 10)), n_rep=20, B=19)
    r = calibracao.extrapolar(df, calibracao.n_populacoes_total(), 16)
    md = calibracao.relatorio_md(df, r)
    assert calibracao.n_populacoes_total() == 439
    for trecho in ("Horas de CPU", "B = 999", "(5,5)", "yuen_boot"):
        assert trecho in md
