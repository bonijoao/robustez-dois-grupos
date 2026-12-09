import numpy as np
import pytest
from scipy import stats

from robustez2m import testes as T

rng = np.random.default_rng(3)
X1, X2 = rng.normal(size=(50, 5)), rng.normal(1, 2, size=(50, 60))


def test_classico_igual_scipy():
    ref = stats.ttest_ind(X1, X2, axis=1, equal_var=True).pvalue
    assert np.allclose(T.p_t_classico(X1, X2), ref)


def test_satterthwaite_igual_scipy():
    ref = stats.ttest_ind(X1, X2, axis=1, equal_var=False).pvalue
    assert np.allclose(T.p_t_satterthwaite(X1, X2), ref)


def test_gl_minimo_valor_fixo():
    x1 = np.array([[1.0, 2, 3, 4, 5]])
    x2 = np.array([[2.0, 4, 6, 8, 10, 12]])
    t = (3 - 7) / np.sqrt(2.5 / 5 + 14 / 6)
    assert T.p_t_gl_minimo(x1, x2)[0] == pytest.approx(2 * stats.t.sf(abs(t), 4))


@pytest.mark.parametrize("nome", ["t_clas", "t_satt", "t_min"])
def test_ingenuo_igual_vetorizado(nome):
    f = T.TESTES_FECHADOS[nome]
    g = getattr(T, f.__name__ + "_ingenuo")
    assert np.allclose(f(X1, X2), g(X1, X2), rtol=1e-12, atol=0)


@pytest.mark.parametrize("nome", ["t_clas", "t_satt"])
def test_p_uniforme_sob_h0_normal(nome):
    r = np.random.default_rng(11)
    p = T.TESTES_FECHADOS[nome](r.normal(size=(20000, 10)), r.normal(size=(20000, 10)))
    assert stats.kstest(p, "uniform").pvalue > 0.001


@pytest.mark.parametrize("nome", ["t_clas", "t_satt", "t_min"])
def test_invariancia_locacao_escala(nome):
    f = T.TESTES_FECHADOS[nome]
    assert np.allclose(f(X1, X2), f(3.7 + 0.01 * X1, 3.7 + 0.01 * X2))
