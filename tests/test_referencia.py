from robustez2m import referencia

def test_tabela1_formato_longo():
    t = referencia.tabela1()
    assert len(t) == 20 * 6
    assert set(t.k) == {0}
    assert t.valor.dtype == float
    assert t.query("n1==5 and n2==5 and dist=='lognormal' and alfa==0.05 and coluna=='t_satt'").valor.item() == 0.85

def test_tabela2_formato_longo():
    t = referencia.tabela2()
    assert len(t) == 24 * 6
    assert set(t.k) == {1, 4}
    assert set(t.coluna) == {"t_satt", "t_glmin", "t_boot"}
    assert t.query("n1==5 and n2==5 and k==4 and dist=='normal' and alfa==0.01 and coluna=='t_satt'").valor.item() == 15.60
