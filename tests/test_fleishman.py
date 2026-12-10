import numpy as np
import pytest
from scipy import stats

from robustez2m.fleishman import coeficientes, momentos, pontos_grade, regiao_viavel
from robustez2m.geradores import Fleishman


def test_normal_trivial():
    assert coeficientes(0, 0) == pytest.approx((1.0, 0.0, 0.0), abs=1e-12)


def test_valores_tabelados():
    b, c, d = coeficientes(1.75, 3.75)
    assert (b, c, d) == pytest.approx((0.92966052, 0.39949667, -0.03646699), abs=1e-6)


def test_momentos_de_todo_ponto_viavel():
    reg = regiao_viavel()
    viaveis = reg[reg.viavel]
    assert len(viaveis) > 0
    for r in viaveis.itertuples():
        m, v, g1, g2 = momentos(r.b, r.c, r.d)
        assert m == pytest.approx(0.0, abs=1e-8)
        assert v == pytest.approx(1.0, abs=1e-8)
        assert g1 == pytest.approx(r.g1, abs=1e-8)
        assert g2 == pytest.approx(r.g2, abs=1e-8)
    assert pontos_grade() == list(zip(viaveis.g1, viaveis.g2))


def test_amostra_fleishman():
    x = Fleishman(1.0, 3.0).amostrar(np.random.default_rng(3), 1, 400_000).ravel()
    assert x.mean() == pytest.approx(100.0, abs=0.1)
    assert x.std() == pytest.approx(10.0, abs=0.1)
    assert stats.skew(x) == pytest.approx(1.0, abs=0.05)
    assert stats.kurtosis(x) == pytest.approx(3.0, abs=0.3)


def test_ponto_inviavel_levanta():
    with pytest.raises(ValueError):
        Fleishman(3.0, 7.0)


def test_id_reversivel():
    assert Fleishman(0.25, -1.0).id == "fleishman(g1=0.25,g2=-1.0)"
    assert Fleishman(1, 3).id == Fleishman(1.0, 3.0).id == "fleishman(g1=1.0,g2=3.0)"
    p = Fleishman(1.0, 3.0).parametros
    assert set(p) == {"g1", "g2", "b", "c", "d"} and all(type(v) is float for v in p.values())
