import itertools
import json

import numpy as np
import pandas as pd
import pytest

from robustez2m import analise, cli, leiame, testes


def test_tamanho_exato_wmw_5_5_e_8_sobre_252():
    # enumeração independente das 252 alocações de postos 0..9
    x = np.arange(10, dtype=float)
    rej = 0
    total = 0
    for c in itertools.combinations(range(10), 5):
        resto = [i for i in range(10) if i not in c]
        p = testes.p_wmw(x[list(c)][None, :], x[resto][None, :])[0]
        rej += p <= 0.05
        total += 1
    assert total == 252 and rej == 8
    assert leiame.tamanho_exato_wmw(5, 5) == pytest.approx(100 * 8 / 252)
    assert f"{leiame.tamanho_exato_wmw(5, 5):.3f}" == "3.175"


def test_tamanho_exato_wmw_acima_do_limite_devolve_none():
    assert leiame.tamanho_exato_wmw(20, 20) is None


def _resumo(dist, n_rej):
    linhas = []
    for t in ("t_clas", "perm", "wmw"):
        linhas.append((f"{dist}|b", dist, dist, 0.0, 0.0, 5, 5, 0, 0.05, t, n_rej, 10000,
                       n_rej / 100))
    cols = ["bloco_id", "populacao", "dist", "g1", "g2", "n1", "n2", "k", "alfa", "teste",
            "n_rej", "n_rep", "taxa"]
    return pd.DataFrame(linhas, columns=cols)


def test_leiame_gerado_pela_cli(tmp_path):
    _resumo("fleishman", 500).to_parquet(tmp_path / "resumo_grade.parquet")
    _resumo("normal", 500).to_parquet(tmp_path / "resumo_validacao.parquet")
    etapa = {"blocos": 1, "inicio": "a", "fim": "b", "duracao": "c"}
    (tmp_path / "proveniencia.json").write_text(json.dumps({
        "servidor": "srv", "commit_codigo": "abc123", "commit_descricao": "desc",
        "maquina": "maq", "sistema": "sis", "processos": 16, "prioridade": "BelowNormal",
        "python": "3.12", "uv": "0.1", "calibracao": etapa, "grade": etapa, "validacao": etapa,
        "fonte_tempos": "fonte"}), encoding="utf-8")
    cli.main(["leiame-grade", "--saida", str(tmp_path)])
    txt = (tmp_path / "LEIAME.md").read_text(encoding="utf-8")
    assert "abc123" in txt and "Proveniência" in txt and "Validação externa (população" in txt
    assert "3,17 (exato)" in txt  # 3,1746 -> "3,17"
    assert txt.count("| (5, 5) |") == 6 and "4,76 (discreto)" in txt and "Nota:" in txt


def test_resumir_pasta_sem_metadados_nomeia_o_arquivo(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq

    pq.write_table(pa.table({"rep": [0], "k": [0], "t_clas": np.float32([0.5])}),
                   tmp_path / "bloco_x.parquet")  # sem metadados
    with pytest.raises(ValueError, match="bloco_x.parquet"):
        analise.resumir_pasta(tmp_path)


def test_tamanho_discreto_perm_5_5_e_12_sobre_252():
    assert leiame.tamanho_discreto_perm(5, 5) == pytest.approx(100 * 12 / 252)
    assert f"{leiame.tamanho_discreto_perm(5, 5):.2f}" == "4.76"
    assert leiame.tamanho_discreto_perm(20, 20) is None
