import pandas as pd
import pytest

from robustez2m import relatorio


def test_comparar_marca_concordancia_e_teorico():
    resumo = pd.DataFrame({"dist": ["normal"], "n1": [5], "n2": [5], "k": [4], "alfa": [0.01],
                           "teste": ["t_satt"], "taxa": [72.0]})
    pub = pd.DataFrame({"n1": [5], "n2": [5], "k": [4], "dist": ["normal"], "alfa": [0.01],
                        "coluna": ["t_satt"], "valor": [15.60]})
    c = relatorio.comparar(resumo, pub, {"t_satt": "t_satt"})
    linha = c.iloc[0]
    assert not linha.concorda
    assert abs(linha.teorico - 72.04) < 0.01
    assert abs(linha.discrepancia - 56.40) < 1e-9


def test_comparar_recusa_populacao_ambigua():
    resumo = pd.DataFrame({"dist": ["lognormal"] * 2, "populacao": ["a", "b"], "n1": [5] * 2,
                           "n2": [5] * 2, "k": [0] * 2, "alfa": [0.05] * 2,
                           "teste": ["t_satt"] * 2, "taxa": [5.0, 6.0]})
    pub = pd.DataFrame({"n1": [5], "n2": [5], "k": [0], "dist": ["lognormal"], "alfa": [0.05],
                        "coluna": ["t_satt"], "valor": [5.0]})
    with pytest.raises(ValueError):
        relatorio.comparar(resumo, pub, {"t_satt": "t_satt"})


def test_tabela_formato_artigo_celula_e_asterisco():
    resumo = pd.DataFrame({"dist": ["normal"], "n1": [5], "n2": [5], "k": [4], "alfa": [0.01],
                           "teste": ["t_satt"], "taxa": [72.0]})
    pub = pd.DataFrame({"n1": [5], "n2": [5], "k": [4], "dist": ["normal"], "alfa": [0.01],
                        "coluna": ["t_satt"], "valor": [15.60]})
    c = relatorio.comparar(resumo, pub, {"t_satt": "t_satt"})
    md = relatorio.tabela_formato_artigo(c)
    assert "72.0 (15.6)*" in md


def test_identificar_colunas_acha_candidato_exato():
    linhas, pubs = [], []
    for n1, n2 in [(5, 5), (5, 20)]:
        for alfa, base in [(0.05, 20.0), (0.01, 8.0)]:
            for t, taxa in [("t_clas", base), ("t_satt", base + 3), ("t_min", base - 3)]:
                linhas.append({"dist": "normal", "n1": n1, "n2": n2, "k": 1, "alfa": alfa,
                               "teste": t, "taxa": taxa})
            pubs.append({"n1": n1, "n2": n2, "k": 1, "dist": "normal", "alfa": alfa,
                         "coluna": "t_glmin", "valor": base})
    pubs.append({"n1": 5, "n2": 5, "k": 1, "dist": "lognormal", "alfa": 0.05,
                 "coluna": "t_glmin", "valor": 50.0})
    r = relatorio.identificar_colunas(pd.DataFrame(linhas), pd.DataFrame(pubs),
                                      colunas=("t_glmin",))
    assert len(r) == 3
    g = r[(r.coluna == "t_glmin") & (r.candidato == "t_clas")].iloc[0]
    assert g.n_celulas == 4 and g.n_concorda == 4 and g.rmse == 0 and g.vies == 0
    for c in ("t_satt", "t_min"):
        o = r[r.candidato == c].iloc[0]
        assert o.n_concorda < 4 and abs(o.rmse - 3) < 1e-9


def test_sinais_n1_igual_conta_sinais_e_dominancia():
    ch = dict(n1=5, n2=5, dist="normal", alfa=0.05)
    pub = pd.DataFrame(
        [dict(ch, k=k, coluna=c, valor=v) for k, c, v in
         [(1, "t_satt", 15.0), (1, "t_glmin", 14.0), (4, "t_satt", 90.0), (4, "t_glmin", 89.0),
          (0, "t_satt", 5.0), (0, "t_glmin", 5.0)]]
        + [dict(ch, n1=5, n2=20, k=1, coluna="t_glmin", valor=1.0)])
    resumo = pd.DataFrame(
        [dict(ch, k=k, teste=t, taxa=v) for k in (0, 1, 4) for t, v in
         [("t_clas", 10.0 + k), ("t_satt", 9.0 + k), ("t_min", 5.0 + k)]])
    r = relatorio.sinais_n1_igual(resumo, pub)
    assert (r["n"], r["menor"], r["maior"], r["igual"]) == (3, 2, 0, 1)
    assert (r["sim_ge"], r["n_sim"], r["min_le"]) == (3, 3, 3)
    assert abs(r["p_sinal"] - 0.5) < 1e-9
    assert r["ks"] == [0, 1, 4]


def test_discrepancia_lognormal_zero_na_varredura_identica_a_tabela():
    pub = pd.DataFrame([
        {"n1": 5, "n2": 5, "k": 0, "dist": "lognormal", "alfa": a, "coluna": c, "valor": v}
        for a, base in [(0.05, 8.0), (0.01, 3.0)]
        for c, v in [("t_satt", base), ("t_glmin", base + 1), ("t_boot", base + 2)]
    ])
    mapa = {"t_satt": "t_clas", "t_glmin": "t_clas", "t_boot": "manly"}
    inv = {"t_satt": "t_clas", "t_glmin": "t_clas", "t_boot": "manly"}
    certa = [{"dist": "lognormal", "populacao": "lognormal(beta=0.5)", "n1": 5, "n2": 5, "k": 0,
              "alfa": r.alfa, "teste": inv[r.coluna], "taxa": r.valor}
             for r in pub.itertuples() if r.coluna != "t_glmin"]
    errada = [dict(x, populacao="lognormal(beta=1)", taxa=x["taxa"] + 20) for x in certa]
    pub2 = pub[pub.coluna != "t_glmin"]
    r = relatorio.discrepancia_lognormal(pd.DataFrame(certa + errada), pub2, mapa)
    assert len(r) == 2
    a = r[r.beta == 0.5].iloc[0]
    b = r[r.beta == 1.0].iloc[0]
    assert a.sse == 0 and a.n_concorda == 4
    assert b.sse > 0 and b.n_concorda == 0


def test_mapas_primario_nominal_e_alternativo_agrupado():
    assert relatorio.MAPA_PRIMARIO == {"t_satt": "t_satt", "t_glmin": "t_min", "t_boot": "manly"}
    assert relatorio.MAPA_PADRAO == relatorio.MAPA_PRIMARIO
    assert relatorio.MAPA_ALTERNATIVO == {"t_satt": "t_clas", "t_glmin": "t_clas",
                                          "t_boot": "manly"}


def test_base_concordancia_e_piso_de_ruido():
    assert abs(relatorio.base_concordancia() - 0.931) < 0.002
    comp = pd.DataFrame({"simulado": [5.0, 5.0], "publicado": [5.0, 5.0]})
    # 2 * 0,05 * 0,95 / 2000 * 1e4 por celula
    assert abs(relatorio.piso_ruido(comp) - 2 * 2 * 0.05 * 0.95 / 2000 * 1e4) < 1e-9


def test_cli_exige_beta_lognormal():
    from robustez2m import cli
    with pytest.raises(SystemExit):
        cli.main(["reproducao", "--processos", "1"])
