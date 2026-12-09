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
