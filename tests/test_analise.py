import numpy as np
import pandas as pd
import pytest

from robustez2m import analise as A


def test_reproduz_ics_publicados():
    lo, hi = A.ic_nominal(0.05)
    assert 100 * lo == pytest.approx(3.82, abs=0.01) and 100 * hi == pytest.approx(6.39, abs=0.01)
    lo, hi = A.ic_nominal(0.01)
    assert 100 * lo == pytest.approx(0.52, abs=0.01) and 100 * hi == pytest.approx(1.73, abs=0.01)


def test_bradley():
    assert A.bradley(0.05) == pytest.approx((0.025, 0.075))


def test_poder_teorico():
    assert 100 * A.poder_teorico_t_agrupado(5, 5, 1, 0.05) == pytest.approx(14.33, abs=0.01)
    assert 100 * A.poder_teorico_t_agrupado(5, 5, 4, 0.01) == pytest.approx(72.04, abs=0.01)


def test_resumir():
    df = pd.DataFrame({"bloco_id": "b", "dist": "normal", "n1": 5, "n2": 5, "rep": range(4),
                       "k": 0, "t_clas": [0.001, 0.03, 0.2, 0.9]})
    r = A.resumir(df).set_index(["alfa", "teste"]).taxa
    assert r[(0.05, "t_clas")] == 50.0 and r[(0.01, "t_clas")] == 25.0


def test_resumir_nao_mistura_populacoes_com_mesma_dist():
    """R2: mesma ``dist`` com ``populacao`` distinta nao pode ser agrupada."""
    df = pd.DataFrame({
        "bloco_id": ["a"] * 4 + ["b"] * 4,
        "dist": "weibull", "populacao": ["w1"] * 4 + ["w2"] * 4,
        "n1": 5, "n2": 5, "k": 0, "rep": list(range(4)) * 2,
        "t_clas": np.float32([0.001, 0.001, 0.5, 0.9, 0.5, 0.5, 0.5, 0.9]),
    })
    r = A.resumir(df)
    assert "populacao" in r.columns and len(r) == 4
    s = r.set_index(["populacao", "alfa"]).taxa
    assert s[("w1", 0.05)] == 50.0 and s[("w2", 0.05)] == 0.0


def test_resumir_detecta_colunas_float32_e_ignora_strings():
    """R1: teste = coluna float nao-id; ``populacao`` (string) nao e teste."""
    df = pd.DataFrame({
        "bloco_id": "b", "dist": "normal", "populacao": "p", "n1": 5, "n2": 5,
        "k": 1, "rep": range(4),
        "t_clas": np.float32([0.001, 0.03, 0.2, 0.9]),
        "manly": np.float32([0.5, 0.5, 0.5, 0.5]),
    })
    assert df.k.dtype.kind == "i"
    r = A.resumir(df)
    assert set(r.teste) == {"t_clas", "manly"}
    assert r[(r.teste == "t_clas") & (r.alfa == 0.05)].taxa.iloc[0] == 50.0


def test_resumir_k_float_nao_vira_teste():
    df = pd.DataFrame({"bloco_id": "b", "dist": "normal", "n1": 5, "n2": 5,
                       "rep": range(2), "k": [1.0, 1.0], "t_clas": [0.01, 0.9]})
    assert set(A.resumir(df).teste) == {"t_clas"}


def test_resumir_levanta_com_nan():
    df = pd.DataFrame({"bloco_id": "b", "dist": "normal", "n1": 5, "n2": 5,
                       "rep": range(3), "k": 0, "t_clas": [0.01, np.nan, 0.9]})
    with pytest.raises(ValueError, match="t_clas"):
        A.resumir(df)


def test_clopper_pearson_extremos():
    assert A.ic_clopper_pearson(0, 2000)[0] == 0.0
    assert A.ic_clopper_pearson(2000, 2000)[1] == 1.0


def test_fronteira_float32_conta_como_rejeicao():
    df = pd.DataFrame({"bloco_id": "b", "dist": "normal", "n1": 5, "n2": 5,
                       "rep": range(2), "k": 0, "t_clas": np.float32([0.05, 0.9])})
    r = A.resumir(df).set_index(["alfa", "teste"]).taxa
    assert r[(0.05, "t_clas")] == 50.0


def test_resumir_pasta_igual_a_resumir(tmp_path):
    from robustez2m import execucao
    from robustez2m.cenarios import Bloco
    from robustez2m.geradores import Normal, Weibull
    bl = [Bloco(Normal(), 5, 5, n_rep=40, B=49), Bloco(Weibull(2.0), 5, 20, n_rep=40, B=49)]
    execucao.executar(bl, tmp_path, processos=1)
    novo = A.resumir_pasta(tmp_path)
    assert list(novo.columns) == ["bloco_id", "populacao", "dist", "g1", "g2", "n1", "n2", "k",
                                  "alfa", "teste", "n_rej", "n_rep", "taxa"]
    velho = A.resumir(execucao.ler(tmp_path))
    chaves = ["dist", "populacao", "n1", "n2", "k", "alfa", "teste"]
    m = novo.merge(velho, on=chaves, suffixes=("", "_v"), validate="one_to_one")
    assert len(m) == len(velho) == len(novo)
    assert np.allclose(m.taxa, m.taxa_v, atol=1e-12)
    assert np.allclose(m.n_rej / m.n_rep * 100, m.taxa, atol=1e-12)
    assert novo.n_rej.dtype.kind == "i" and novo.n_rep.dtype.kind == "i"
    assert set(novo[novo.dist == "weibull"].g1.round(3)) == {0.631}
