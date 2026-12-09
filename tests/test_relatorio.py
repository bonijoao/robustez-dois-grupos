import pandas as pd
import pytest

from robustez2m import relatorio


def test_comparar_marca_concordancia_e_teorico():
    resumo = pd.DataFrame({"dist": ["normal"], "n1": [5], "n2": [5], "k": [4], "alfa": [0.01],
                           "teste": ["t_satt"], "taxa": [72.0]})
    pub = pd.DataFrame({"n1": [5], "n2": [5], "k": [4], "dist": ["normal"], "alfa": [0.01],
                        "coluna": ["t_satt"], "valor": [15.60]})
    c = relatorio.comparar(resumo, pub, {"t_satt": "t_satt"})
    linha = c.iloc[0]
    assert not linha.concorda
    assert abs(linha.teorico - 72.04) < 0.01
    assert abs(linha.discrepancia - 56.40) < 1e-9


def test_comparar_recusa_populacao_ambigua():
    resumo = pd.DataFrame({"dist": ["lognormal"] * 2, "populacao": ["a", "b"], "n1": [5] * 2,
                           "n2": [5] * 2, "k": [0] * 2, "alfa": [0.05] * 2,
                           "teste": ["t_satt"] * 2, "taxa": [5.0, 6.0]})
    pub = pd.DataFrame({"n1": [5], "n2": [5], "k": [0], "dist": ["lognormal"], "alfa": [0.05],
                        "coluna": ["t_satt"], "valor": [5.0]})
    with pytest.raises(ValueError):
        relatorio.comparar(resumo, pub, {"t_satt": "t_satt"})


def test_tabela_formato_artigo_celula_e_asterisco():
    resumo = pd.DataFrame({"dist": ["normal"], "n1": [5], "n2": [5], "k": [4], "alfa": [0.01],
                           "teste": ["t_satt"], "taxa": [72.0]})
    pub = pd.DataFrame({"n1": [5], "n2": [5], "k": [4], "dist": ["normal"], "alfa": [0.01],
                        "coluna": ["t_satt"], "valor": [15.60]})
    c = relatorio.comparar(resumo, pub, {"t_satt": "t_satt"})
    md = relatorio.tabela_formato_artigo(c)
    assert "72.0 (15.6)*" in md


def test_identificar_colunas_acha_candidato_exato():
    linhas, pubs = [], []
    for n1, n2 in [(5, 5), (5, 20)]:
        for alfa, base in [(0.05, 20.0), (0.01, 8.0)]:
            for t, taxa in [("t_clas", base), ("t_satt", base + 3), ("t_min", base - 3)]:
                linhas.append({"dist": "normal", "n1": n1, "n2": n2, "k": 1, "alfa": alfa,
                               "teste": t, "taxa": taxa})
            pubs.append({"n1": n1, "n2": n2, "k": 1, "dist": "normal", "alfa": alfa,
                         "coluna": "t_glmin", "valor": base})
    pubs.append({"n1": 5, "n2": 5, "k": 1, "dist": "lognormal", "alfa": 0.05,
                 "coluna": "t_glmin", "valor": 50.0})
    r = relatorio.identificar_colunas(pd.DataFrame(linhas), pd.DataFrame(pubs),
                                      colunas=("t_glmin",))
    assert len(r) == 3
    g = r[(r.coluna == "t_glmin") & (r.candidato == "t_clas")].iloc[0]
    assert g.n_celulas == 4 and g.n_concorda == 4 and g.rmse == 0 and g.vies == 0
    for c in ("t_satt", "t_min"):
        o = r[r.candidato == c].iloc[0]
        assert o.n_concorda < 4 and abs(o.rmse - 3) < 1e-9
