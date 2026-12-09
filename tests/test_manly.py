import numpy as np
import pytest
from robustez2m import testes as T


def amostras(R=30, n1=5, n2=60, s=5):
    r = np.random.default_rng(s)
    return r.exponential(size=(R, n1)), r.exponential(size=(R, n2))


def test_ingenuo_igual_vetorizado():
    x1, x2 = amostras(R=8)
    a = T.dist_nula_manly(x1, x2, np.random.default_rng(1), 200)
    b = T.dist_nula_manly_ingenuo(x1, x2, np.random.default_rng(1), 200)
    assert np.array_equal(a, b)


def test_nula_invariante_ao_deslocamento():
    x1, x2 = amostras()
    a = T.dist_nula_manly(x1, x2, np.random.default_rng(2), 300)
    b = T.dist_nula_manly(x1, x2 + 17.0, np.random.default_rng(2), 300)
    assert np.allclose(a, b)


def test_converge_para_t_classico_sob_normalidade():
    r = np.random.default_rng(4)
    x1, x2 = r.normal(size=(40, 20)), r.normal(size=(40, 20))
    p_boot = T.p_bootstrap(T.estat_t_agrupado(x1, x2), T.dist_nula_manly(x1, x2, r, 20000))
    assert np.max(np.abs(p_boot - T.p_t_classico(x1, x2))) < 0.03


def test_variancia_nula_nao_gera_nan():
    x1 = np.array([[1., 1, 1, 1, 2]])
    x2 = np.array([[1., 1, 1, 1, 1]])
    t = T.dist_nula_manly(x1, x2, np.random.default_rng(0), 5000)
    assert not np.isnan(t).any()
    p = T.p_bootstrap(T.estat_t_agrupado(x1, x2), t)
    assert 0 < p[0] <= 1


def test_estat_t_variancia_nula_sem_aviso():
    import warnings
    x1 = np.array([[1., 1, 1], [1, 1, 1]])
    x2 = np.array([[1., 1, 1], [2, 2, 2]])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        t = T.estat_t_agrupado(x1, x2)
    assert t[0] == 0.0 and t[1] == -np.inf
