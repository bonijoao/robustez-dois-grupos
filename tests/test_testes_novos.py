import warnings

import numpy as np
import pytest
from scipy import stats

from robustez2m import testes as T

FORMAS = [(5, 5), (5, 60), (20, 20)]
R = 200


def _dados(forma, dist):
    rng = np.random.default_rng(1)
    gen = rng.standard_normal if dist == "normal" else rng.standard_exponential
    return gen((R, forma[0])), gen((R, forma[1]))


def _ref_yuen(x1, x2):
    return np.array([stats.ttest_ind(a, b, trim=0.2, equal_var=False).pvalue for a, b in zip(x1, x2)])


def _ref_wmw(x1, x2):
    return np.array(
        [
            stats.mannwhitneyu(a, b, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue
            for a, b in zip(x1, x2)
        ]
    )


def _ref_bm(x1, x2):
    return np.array(
        [stats.brunnermunzel(a, b, alternative="two-sided", distribution="t").pvalue for a, b in zip(x1, x2)]
    )


@pytest.mark.parametrize("dist", ["normal", "exponencial"])
@pytest.mark.parametrize("forma", FORMAS)
def test_contra_scipy(forma, dist):
    x1, x2 = _dados(forma, dist)
    casos = [
        (T.p_yuen, T.p_yuen_ingenuo, _ref_yuen),
        (T.p_wmw, T.p_wmw_ingenuo, _ref_wmw),
        (T.p_brunner_munzel, T.p_brunner_munzel_ingenuo, _ref_bm),
    ]
    for vet, ing, ref in casos:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            esperado = ref(x1, x2)
        ok = np.isfinite(esperado)  # scipy dá NaN na separação; regra própria
        for f in (vet, ing):
            p = f(x1, x2)
            assert np.isfinite(p).all()
            np.testing.assert_allclose(p[ok], esperado[ok], rtol=1e-10)


def test_separacao_completa_nao_da_nan():
    x1 = np.array([[1.0, 2, 3, 4, 5]])
    x2 = x1 + 100
    for f in (
        T.p_yuen, T.p_yuen_ingenuo, T.p_wmw, T.p_wmw_ingenuo,
        T.p_brunner_munzel, T.p_brunner_munzel_ingenuo,
    ):
        p = f(x1, x2)
        assert p.shape == (1,) and np.isfinite(p).all() and (0 <= p).all() and (p <= 1).all()
    assert T.p_brunner_munzel(x1, x2)[0] == 0.0
    assert T.p_brunner_munzel_ingenuo(x1, x2)[0] == 0.0


def test_yuen_variancia_winsorizada_nula():
    iguais = (np.full((2, 5), 3.0), np.full((2, 5), 3.0))
    difer = (np.full((2, 5), 3.0), np.full((2, 5), 4.0))
    for f in (T.p_yuen, T.p_yuen_ingenuo, T.p_wmw, T.p_wmw_ingenuo,
              T.p_brunner_munzel, T.p_brunner_munzel_ingenuo):
        for x1, x2 in (iguais, difer):
            p = f(x1, x2)
            assert np.isfinite(p).all() and (p >= 0).all() and (p <= 1).all()
    assert (T.p_yuen(*iguais) == 1.0).all()
    assert (T.p_yuen(*difer) == 0.0).all()
    assert (T.p_brunner_munzel(*iguais) == 1.0).all()


def test_registro():
    assert {"yuen", "wmw", "bm"} <= set(T.TESTES_FECHADOS)
