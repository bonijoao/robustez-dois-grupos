import numpy as np
import pytest
from scipy.stats import skew

from robustez2m.cenarios import TESTES_TODOS, bloco_grade, grade_fleishman, validacao_externa
from robustez2m.fleishman import pontos_grade
from robustez2m.geradores import Beta, Gama, TStudent

EXTERNAS = [
    TStudent(5), TStudent(10), Gama(2), Gama(4), Gama(9),
    Beta(2, 5), Beta(2, 2), Beta(0.5, 0.5),
]


@pytest.mark.parametrize("pop", EXTERNAS, ids=lambda p: p.id)
def test_momentos_das_externas(pop):
    x = pop.amostrar(np.random.default_rng(123), 1, 400_000).ravel()
    assert abs(x.mean() - 100) < 0.1
    assert abs(x.std(ddof=1) - 10) < 0.1
    if pop.id != "t(gl=5.0)" and pop.curtose <= 6:
        assert abs(skew(x) - pop.assimetria) < 0.05


def test_ids_e_validacao_de_parametros():
    assert Gama(2).id == "gama(forma=2.0)"
    assert Beta(2, 5).id == "beta(a=2.0,b=5.0)"
    assert TStudent(5).id == "t(gl=5.0)"
    with pytest.raises(ValueError):
        TStudent(4)


def test_catalogo_grade():
    blocos = grade_fleishman()
    assert len(blocos) == 6 * len(pontos_grade())
    assert len({b.id for b in blocos}) == len(blocos)
    assert all(b.n_rep == 10000 and b.B == 2000 and b.testes == TESTES_TODOS for b in blocos)


def test_bloco_grade_igual_ao_do_catalogo():
    b = grade_fleishman()[0]
    assert bloco_grade(b.pop, b.n1, b.n2, 10_000, 2_000).id == b.id


def test_catalogo_validacao():
    blocos = validacao_externa()
    assert len(blocos) == 72
    assert len({b.id for b in blocos}) == 72
    assert all(b.testes == TESTES_TODOS and b.n_rep == 10000 for b in blocos)
