import dataclasses

import numpy as np
import pytest
from scipy import stats

from robustez2m import cenarios, motor
from robustez2m.cenarios import TESTES_FASE1, TESTES_TODOS, Bloco
from robustez2m.geradores import Exponencial, Normal
from robustez2m.testes import (
    TESTES_FECHADOS,
    dist_nula_manly,
    dist_nula_yuen_boot,
    estat_t_agrupado,
    estat_yuen,
    p_bootstrap,
    p_permutacao,
)

FECHADOS = ["t_clas", "t_satt", "t_min", "yuen", "wmw", "bm"]


def test_bloco_nove_testes_colunas_e_tipos():
    df = motor.executar_bloco(Bloco(Normal(), 5, 20, 40, 99, testes=TESTES_TODOS))
    assert list(df.columns) == ["rep", "k", *TESTES_TODOS]
    for t in TESTES_TODOS:
        assert df[t].dtype == np.float32
        assert not df[t].isna().any()
        assert df[t].between(0, 1).all()
        if t != "bm":  # bm devolve p = 0 sob separação completa (convenção da Task 2)
            assert (df[t] > 0).all(), t


def test_quatro_colunas_iguais_com_e_sem_novos(monkeypatch):
    b9 = Bloco(Exponencial(), 5, 20, 40, 99, testes=TESTES_TODOS)
    b4 = dataclasses.replace(b9, testes=TESTES_FASE1)
    monkeypatch.setattr(motor, "semente_do_bloco", lambda _id: cenarios.semente_do_bloco(b9.id))
    d9, d4 = motor.executar_bloco(b9), motor.executar_bloco(b4)
    for c in TESTES_FASE1:
        assert np.array_equal(d9[c].to_numpy(), d4[c].to_numpy())


def test_teste_desconhecido_falha_antes_de_amostrar():
    with pytest.raises(NotImplementedError):
        motor.executar_bloco(Bloco(Normal(), 5, 5, 10, 99, testes=("t_clas", "xyz")))


def test_cronometro_acumula_por_teste():
    cron = {}
    motor.executar_bloco(Bloco(Normal(), 5, 5, 20, 99, testes=TESTES_TODOS), cronometro=cron)
    assert set(cron) == set(TESTES_TODOS) and all(v >= 0 for v in cron.values())


def _amostras(seed=3, R=30, n1=8, n2=11):
    rng = np.random.default_rng(seed)
    return rng.exponential(size=(R, n1)), rng.exponential(size=(R, n2))


def _p_todos(x1, x2, desloc=0.0, seed=11, B=199):
    """p dos nove testes chamando as funções diretamente (x2 já inclui o deslocamento)."""
    out = {n: TESTES_FECHADOS[n](x1, x2 + desloc) for n in FECHADOS}
    rng = np.random.default_rng(seed)
    out["manly"] = p_bootstrap(estat_t_agrupado(x1, x2 + desloc), dist_nula_manly(x1, x2, rng, B))
    out["perm"] = p_permutacao(x1, x2, [desloc], np.random.default_rng(seed), B)[0]
    t_nula = dist_nula_yuen_boot(x1, x2, np.random.default_rng(seed), B)
    out["yuen_boot"] = p_bootstrap(estat_yuen(x1, x2 + desloc, 0.2)[0], t_nula)
    return out


def _compara(a, b, rtol):
    for n in TESTES_TODOS:
        if n in FECHADOS:
            np.testing.assert_allclose(a[n], b[n], rtol=rtol, err_msg=n)
        else:
            assert np.array_equal(a[n], b[n]), n


def test_reflexao():
    x1, x2 = _amostras()
    d = 0.7
    _compara(_p_todos(x1, x2, d), _p_todos(-x1, -x2, -d), 1e-12)


def test_invariancia_locacao_escala():
    x1, x2 = _amostras()
    d = 0.7
    _compara(_p_todos(x1, x2, d), _p_todos(3 + 7 * x1, 3 + 7 * x2, 7 * d), 1e-9)


def test_uniformidade_sob_h0():
    b = Bloco(Normal(), 20, 20, 4000, 999, ks=(0,), testes=TESTES_TODOS)
    df = motor.executar_bloco(b)
    for t in ["t_clas", "perm", "yuen", "wmw", "bm"]:
        p = stats.kstest(df[t].to_numpy().astype(float), "uniform").pvalue
        assert p > 0.001, t


def test_perm_e_yuen_boot_rejeitam_sob_deslocamento_k4():
    """Motor com os 9 testes e k > 0: perm e yuen_boot devem ter poder bem acima de alfa."""
    b = Bloco(Normal(), 5, 5, 200, 99, ks=(4,), testes=TESTES_TODOS)
    df = motor.executar_bloco(b)
    for t in ("perm", "yuen_boot"):
        assert (df[t] <= 0.05).mean() > 0.3, t
