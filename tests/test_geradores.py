import numpy as np
import pytest

from robustez2m.geradores import Exponencial, LogNormal, Normal, Weibull


@pytest.mark.parametrize("pop,g1,g2", [
    (Normal(), 0.0, 0.0),
    (Exponencial(), 2.0, 6.0),
    (LogNormal(beta=1.0), 6.184877, 110.936392),
    (Weibull(forma=2.0), 0.631111, 0.245089),
])
def test_momentos_teoricos(pop, g1, g2):
    assert pop.media == 100.0 and pop.desvio == 10.0
    assert pop.assimetria == pytest.approx(g1, abs=1e-5)
    assert pop.curtose == pytest.approx(g2, abs=1e-5)


@pytest.mark.parametrize("pop", [Normal(), Exponencial(), LogNormal(0.5), Weibull(2.0)])
def test_momentos_empiricos(pop):
    x = pop.amostrar(np.random.default_rng(1), 200, 5000)
    assert x.shape == (200, 5000)
    assert x.dtype == np.float64
    assert x.mean() == pytest.approx(100, abs=0.05)
    assert x.std() == pytest.approx(10, rel=0.01)


def test_lognormal_beta_pequeno_quase_normal():
    assert LogNormal(beta=0.0998).assimetria == pytest.approx(0.30, abs=0.01)


def test_mesma_semente_mesma_amostra():
    a = Exponencial().amostrar(np.random.default_rng(7), 3, 4)
    b = Exponencial().amostrar(np.random.default_rng(7), 3, 4)
    assert np.array_equal(a, b)


def test_ids_e_nomes():
    assert Normal().id == "normal" and Normal().nome == "normal"
    assert Exponencial().id == "exponencial"
    assert LogNormal(beta=1.0).id == "lognormal(beta=1)"
    assert LogNormal(beta=1.0).nome == "lognormal"
    assert Weibull().id == "weibull(forma=2)"
    assert Weibull().nome == "weibull"


def test_u_zero_nao_gera_infinito():
    class RngZero:
        def random(self, shape):
            return np.zeros(shape)

    for pop in (Normal(), LogNormal(1.0), Weibull(2.0)):
        assert np.isfinite(pop.amostrar(RngZero(), 2, 3)).all()


def test_tstudent_nao_gera_infinito_em_uniforme_extremo():
    from robustez2m.geradores import TStudent

    class RngExtremo:
        def random(self, shape):
            u = np.zeros(shape)
            u[..., ::2] = np.nextafter(1.0, 0.0)  # maior uniforme possível
            return u  # o resto fica em 0

    x = TStudent(5).amostrar(RngExtremo(), 3, 4)
    assert np.isfinite(x).all()
