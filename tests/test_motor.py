import numpy as np
from robustez2m.cenarios import Bloco, reproducao_artigo
from robustez2m.geradores import Normal, Exponencial
from robustez2m import motor

PEQ = dict(n_rep=50, B=99)

def test_catalogo_reproducao():
    bl = reproducao_artigo(beta_lognormal=1.0)
    assert len(bl) == 24 and len({b.id for b in bl}) == 24

def test_formato_saida():
    df = motor.executar_bloco(Bloco(Exponencial(), 5, 60, **PEQ))
    assert len(df) == 50 * 5
    assert list(df.columns) == ["rep", "k", "t_clas", "t_satt", "t_min", "manly"]
    assert df.t_clas.dtype == np.float32
    assert df[["t_clas", "t_satt", "t_min", "manly"]].stack().between(0, 1).all()

def test_reproducivel_byte_a_byte():
    b = Bloco(Normal(), 5, 5, **PEQ)
    assert motor.executar_bloco(b).equals(motor.executar_bloco(b))

def test_k_maior_rejeita_mais():
    df = motor.executar_bloco(Bloco(Normal(), 20, 20, n_rep=400, B=99))
    taxa = df.groupby("k").t_clas.apply(lambda p: (p <= 0.05).mean())
    assert taxa.is_monotonic_increasing
