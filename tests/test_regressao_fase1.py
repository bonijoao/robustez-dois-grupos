import hashlib

import numpy as np
import pytest

from robustez2m import cenarios
from robustez2m.cenarios import TESTES_FASE1, TESTES_TODOS, Bloco, semente_do_bloco
from robustez2m.geradores import Exponencial, LogNormal, Normal, Weibull
from robustez2m.motor import executar_bloco


def test_id_e_arquivo_da_fase1_inalterados():
    b = Bloco(Exponencial(), 5, 20, n_rep=50, B=99)
    assert b.id == "exponencial|n1=5|n2=20|R=50|B=99|k=0,1,2,3,4"
    assert b.arquivo == "bloco_627787c3390a36c4.parquet"
    assert Bloco(Normal(), 5, 5, 2000, 2000).arquivo == "bloco_37f1420322d96693.parquet"


def test_pvalores_da_fase1_inalterados():
    df = executar_bloco(Bloco(Exponencial(), 5, 20, n_rep=50, B=99))
    assert list(df.columns) == ["rep", "k", "t_clas", "t_satt", "t_min", "manly"]
    h = hashlib.sha256(np.ascontiguousarray(
        df[["t_clas", "t_satt", "t_min", "manly"]].to_numpy()).tobytes()).hexdigest()
    assert h == "a5791a7f38c5b570df547569c51d8fa06c2c3aedd189546b4530ee8d7840be8b"


def test_id_com_nove_testes_difere():
    b = Bloco(Normal(), 5, 5, 10, 10, testes=TESTES_TODOS)
    assert b.id.endswith("|testes=t_clas,t_satt,t_min,manly,perm,yuen,yuen_boot,wmw,bm")


def test_constantes_de_testes():
    assert TESTES_FASE1 == ("t_clas", "t_satt", "t_min", "manly")
    assert TESTES_TODOS[:4] == TESTES_FASE1 and len(TESTES_TODOS) == 9


def test_semente_do_teste_usa_spawn_key_com_indice():
    h = semente_do_bloco("x").spawn_key[0]
    s = cenarios.semente_do_teste("x", 2)
    assert s.spawn_key == (h, 2) and s.entropy == cenarios.SEMENTE_RAIZ


def test_bloco_sem_manly_nao_tem_coluna_e_testes_novos_nao_implementados():
    df = executar_bloco(Bloco(Normal(), 5, 5, 10, 9, testes=("t_clas", "t_min")))
    assert list(df.columns) == ["rep", "k", "t_clas", "t_min"]
    with pytest.raises(NotImplementedError):
        executar_bloco(Bloco(Normal(), 5, 5, 10, 9, testes=("t_clas", "inexistente")))


def test_parametros_das_populacoes():
    assert Normal().parametros == {} and Exponencial().parametros == {}
    assert LogNormal(1.56).parametros == {"beta": 1.56}
    assert Weibull(2.0).parametros == {"forma": 2.0}
    assert all(type(v) is float for v in LogNormal(1).parametros.values())
