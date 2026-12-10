import tracemalloc

import numpy as np
from robustez2m import testes as T


def amostras(R, n1, n2, s=5):
    r = np.random.default_rng(s)
    return r.exponential(size=(R, n1)), r.exponential(size=(R, n2))


def test_permutacao_vetorizada_igual_ingenua():
    x1, x2 = amostras(30, 5, 60)
    d = [0.0, 3.0, 6.0]
    a = T.p_permutacao(x1, x2, d, np.random.default_rng(7), 199)
    b = T.p_permutacao_ingenuo(x1, x2, d, np.random.default_rng(7), 199)
    assert a.shape == (3, 30)
    assert np.array_equal(a, b)


def test_permutacao_blocos_nao_mudam_resultado():
    x1, x2 = amostras(30, 5, 20)
    a = T.p_permutacao(x1, x2, [0.0, 1.0], np.random.default_rng(3), 99, bloco_reps=7)
    b = T.p_permutacao(x1, x2, [0.0, 1.0], np.random.default_rng(3), 99, bloco_reps=500)
    assert np.array_equal(a, b)


def test_yuen_boot_vetorizada_igual_ingenua():
    x1, x2 = amostras(30, 5, 5)
    a = T.dist_nula_yuen_boot(x1, x2, np.random.default_rng(11), 199)
    b = T.dist_nula_yuen_boot_ingenuo(x1, x2, np.random.default_rng(11), 199)
    assert a.shape == (30, 199)
    assert not np.isnan(a).any()
    np.testing.assert_allclose(a, b, rtol=1e-12)


def test_convergencia_normal():
    r = np.random.default_rng(1)
    x1, x2 = r.normal(size=(200, 10)), r.normal(size=(200, 10))
    pp = T.p_permutacao(x1, x2, [0.0], np.random.default_rng(2), 5000)[0]
    assert np.abs(pp - T.p_t_classico(x1, x2)).mean() < 0.02
    nula = T.dist_nula_yuen_boot(x1, x2, np.random.default_rng(3), 5000)
    py = T.p_bootstrap(T.estat_yuen(x1, x2)[0], nula)
    assert np.abs(py - T.p_yuen(x1, x2)).mean() < 0.03


def test_permutacao_memoria_limitada():
    r = np.random.default_rng(4)
    x1, x2 = r.normal(size=(10_000, 60)), r.normal(size=(10_000, 60))
    tracemalloc.start()
    T.p_permutacao(x1, x2, [0.0], np.random.default_rng(5), 200)
    pico = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    assert pico < 300e6
