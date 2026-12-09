import pandas as pd
from robustez2m.cenarios import Bloco
from robustez2m.geradores import Normal, Weibull
from robustez2m import execucao

BL = [Bloco(Normal(), 5, 5, n_rep=40, B=49), Bloco(Weibull(2.0), 5, 20, n_rep=40, B=49)]

def test_numero_de_processos_nao_altera(tmp_path):
    execucao.executar(BL, tmp_path / "a", processos=1)
    execucao.executar(BL, tmp_path / "b", processos=2)
    for b in BL:
        assert pd.read_parquet(tmp_path / "a" / b.arquivo).equals(pd.read_parquet(tmp_path / "b" / b.arquivo))

def test_retomada_ignora_tmp_e_pula_prontos(tmp_path):
    execucao.executar(BL[:1], tmp_path, processos=1)
    pronto = (tmp_path / BL[0].arquivo).stat().st_mtime_ns
    (tmp_path / (BL[1].arquivo + ".tmp")).write_bytes(b"truncado")
    execucao.executar(BL, tmp_path, processos=1)
    assert (tmp_path / BL[0].arquivo).stat().st_mtime_ns == pronto
    assert len(pd.read_parquet(tmp_path / BL[1].arquivo)) == 40 * 5

def test_achado2_cv_inerte():
    """Os testes são equivariantes a locação/escala: trocar σ=10 por outro σ não muda nada."""
    from robustez2m import motor
    import numpy as np
    b = BL[1]
    df = motor.executar_bloco(b)
    df2 = motor.executar_bloco(b, escala=0.37)
    cols = ["t_clas", "t_satt", "t_min", "manly"]
    assert np.allclose(df[cols], df2[cols], atol=1e-6)

def test_ler_acrescenta_colunas_e_analise_consome(tmp_path):
    from robustez2m import analise
    execucao.executar(BL, tmp_path, processos=1)
    df = execucao.ler(tmp_path)
    for c in ["bloco_id", "dist", "populacao", "n1", "n2"]:
        assert c in df.columns
    assert set(df.dist) == {"normal", "weibull"}
    assert set(df.populacao) == {"normal", "weibull(forma=2)"}
    assert len(analise.resumir(df)) > 0


def test_ler_pasta_vazia_ou_sem_parquets_erra_com_mensagem(tmp_path):
    import pytest
    with pytest.raises(FileNotFoundError, match="nenhum bloco em"):
        execucao.ler(tmp_path)
    (tmp_path / "outro.txt").write_text("x")
    with pytest.raises(FileNotFoundError, match="nenhum bloco em"):
        execucao.ler(tmp_path)
