import numpy as np
import pytest
import pandas as pd
from scipy.stats import norm

from robustez2m.fronteira import (
    TESTES_ROTULOS,
    Ajuste,
    ajustar,
    dividir_pontos,
    prever,
)


def _grade(n1=13, n2=30):
    g1 = np.repeat(np.linspace(0, 2.5, n1), n2)
    g2 = np.tile(np.linspace(-1, 12, n2), n1)
    return pd.DataFrame({"g1": g1, "g2": g2})


def test_rotulos_ordem():
    assert list(TESTES_ROTULOS) == [
        "t_clas", "t_satt", "t_min", "manly", "perm", "yuen", "yuen_boot", "wmw", "bm",
    ]
    assert TESTES_ROTULOS["t_satt"] == "t de Welch–Satterthwaite"


def test_dividir_pontos_deterministico():
    rng = np.random.default_rng(1)
    pts = pd.DataFrame({"g1": rng.normal(size=427), "g2": rng.normal(size=427)})
    r1 = dividir_pontos(pts)
    r2 = dividir_pontos(pts)
    assert r1.sum() == 85
    assert r1.equals(r2)
    emb = pts.sample(frac=1, random_state=3)
    r3 = dividir_pontos(emb)
    assert r3.sum() == 85
    a = set(map(tuple, pts[r1.to_numpy()].round(12).to_numpy()))
    b = set(map(tuple, emb[r3.to_numpy()].round(12).to_numpy()))
    assert a == b


def _dados_probit(seed=5, n_rep=10_000):
    d = _grade()
    p = norm.cdf(-1.645 + 0.25 * d.g1 + 0.03 * d.g2)
    d["n_rep"] = n_rep
    d["n_rej"] = np.random.default_rng(seed).binomial(n_rep, p)
    return d, p


def test_ajuste_recupera_superficie_probit():
    d, p = _dados_probit()
    aj = ajustar(d, "t_clas", 10, 10, 0.05)
    assert isinstance(aj, Ajuste)
    prev = prever(aj, d.g1.to_numpy(), d.g2.to_numpy())
    assert np.max(np.abs(prev - p)) < 0.004


def test_prever_fora_do_intervalo_nao_quebra():
    d, _ = _dados_probit()
    aj = ajustar(d, "t_clas", 10, 10, 0.05)
    prev = prever(aj, np.array([-1.0, 5.0]), np.array([-5.0, 40.0]))
    assert np.all((prev >= 0) & (prev <= 1))


def test_ajuste_separacao_nao_derruba():
    d = _grade()
    d["n_rep"] = 10_000
    d["n_rej"] = 0
    aj = ajustar(d, "t_clas", 10, 10, 0.05)
    assert aj.aviso != "" or not aj.convergiu
    prev = prever(aj, d.g1.to_numpy(), d.g2.to_numpy())
    assert np.all((prev >= 0) & (prev <= 1))


def test_sobredispersao_usa_x2():
    d = _grade()
    rng = np.random.default_rng(7)
    p = norm.cdf(-1.645 + 0.25 * d.g1 + 0.03 * d.g2)
    pe = rng.beta(p * 200, (1 - p) * 200)
    d["n_rep"] = 10_000
    d["n_rej"] = rng.binomial(10_000, pe)
    aj = ajustar(d, "t_clas", 10, 10, 0.05)
    assert aj.pearson_dispersao > 1.5
    assert aj.resultado.scale > 1


# ---- Task 2: malha, classificação, curvas, banda ----
from pathlib import Path  # noqa: E402

from robustez2m.fronteira import (  # noqa: E402
    banda_bootstrap,
    classificar,
    curvas,
    malha_viavel,
    resumo_classes,
)

REGIAO = Path(__file__).resolve().parents[1] / "saidas" / "grade" / "regiao_viavel.csv"


def _borda(regiao, g1):
    v = regiao[regiao["viavel"]].groupby("g1")["g2"].min()
    return np.interp(g1, v.index.to_numpy(), v.to_numpy())


def test_malha_respeita_borda():
    regiao = pd.read_csv(REGIAO)
    m = malha_viavel(regiao)
    assert (m["g2"].to_numpy() >= _borda(regiao, m["g1"].to_numpy()) - 1e-9).all()
    chave = set(zip(m["g1"].round(6), m["g2"].round(6)))
    assert (0.0, -1.2) not in chave
    assert (0.25, -1.0) in chave
    assert m["g1"].min() == 0.0 and m["g1"].max() == 3.0


def test_classificar_bradley():
    r = classificar(np.array([0.02, 0.025, 0.05, 0.075, 0.08]), 0.05)
    assert list(r) == ["conservador", "robusto", "robusto", "robusto", "liberal"]


class _Falso:
    """Ajuste de mentira: usa o gancho prever_fn."""

    resultado = None
    taxa_agregada = 0.05

    def prever_fn(self, g1, g2):
        return norm.cdf(-1.645 + 0.05 * np.asarray(g2))


def test_curva_superior_analitica():
    regiao = pd.read_csv(REGIAO)
    m = malha_viavel(regiao)
    c = curvas(_Falso(), m, 0.05)
    alvo = (norm.ppf(0.075) + 1.645) / 0.05
    linhas = c["superior"]
    assert linhas
    for ln in linhas:
        assert np.abs(ln[:, 1] - alvo).max() < 0.06
    assert c["inferior"] == []  # 0,025 fica abaixo do g2 mínimo da malha
    r = resumo_classes(_Falso(), m, 0.05)
    assert r["borda_robusta"] == "superior"
    assert abs(r["liberal"] + r["robusto"] + r["conservador"] - 1) < 1e-12


def test_banda_bootstrap_reprodutivel():
    rng = np.random.default_rng(5)
    g1 = np.repeat(np.linspace(0, 2.5, 8), 10)
    g2 = np.tile(np.linspace(-1, 10, 10), 8)
    n_rep = np.full(80, 1000)
    p = norm.cdf(-1.6 + 0.1 * g1 + 0.03 * g2)
    dados = pd.DataFrame({"g1": g1, "g2": g2, "n_rep": n_rep, "n_rej": rng.binomial(n_rep, p)})
    aj = ajustar(dados, "t_clas", 10, 10, 0.05)
    malha = pd.DataFrame({"g1": g1, "g2": g2})
    b1 = banda_bootstrap(aj, malha, 0.05, n_boot=50, semente=1)
    b2 = banda_bootstrap(aj, malha, 0.05, n_boot=50, semente=1)
    pd.testing.assert_frame_equal(b1, b2)
    assert b1["p_robusto"].between(0, 1).all()
    assert (b1["taxa_q025"] <= b1["taxa_mediana"]).all()
    assert (b1["taxa_mediana"] <= b1["taxa_q975"]).all()
    deg = Ajuste("x", 10, 10, 0.05, None, np.nan, np.nan, False, "", None, 0.05)
    b3 = banda_bootstrap(deg, malha, 0.05, n_boot=5)
    assert set(b3["p_robusto"]) == {1.0}


# ---------------------------------------------------------------------------
# Tarefa 3: validação fora da amostra
# ---------------------------------------------------------------------------

from robustez2m.fronteira import (  # noqa: E402
    acuracias,
    ajustar_todos,
    dentro_do_dominio,
    sensibilidade_nao_monotonas,
    validar_externas,
    validar_retidos,
)


def _resumo_sintetico(n_rep=10_000, seed=3):
    d, p = _dados_probit(seed=seed, n_rep=n_rep)
    d["n1"], d["n2"], d["alfa"], d["teste"], d["k"] = 10, 10, 0.05, "t_clas", 0
    return d


def test_acerto_tolerante():
    d = _resumo_sintetico()
    aj = ajustar(d[["g1", "g2", "n_rej", "n_rep"]], "t_clas", 10, 10, 0.05)
    aj.prever_fn = lambda g1, g2: np.full(np.shape(g1), 0.05)  # prevê "robusto"
    ret = pd.DataFrame({"g1": [1.0], "g2": [3.0], "n1": 10, "n2": 10, "alfa": 0.05,
                        "teste": "t_clas", "k": 0, "n_rej": 755, "n_rep": 10_000})
    v = validar_retidos([aj], ret, pd.Series([True], index=ret.index))
    assert len(v) == 1
    r = v.iloc[0]
    assert r.taxa_obs == 0.0755 and r.classe_prev == "robusto" and r.classe_obs == "liberal"
    assert not r.acerto_estrito
    assert r.acerto_tolerante


def test_dominio():
    regiao = pd.read_csv(REGIAO)
    assert not dentro_do_dominio(43.0, 3000.0, regiao)  # LogNormal
    assert not dentro_do_dominio(0.0, -1.5, regiao)  # Beta(0,5; 0,5)
    assert dentro_do_dominio(0.0, 6.0, regiao)  # t(5)
    assert dentro_do_dominio(1.414, 3.0, regiao)  # Gama(2)
    assert dentro_do_dominio(3.0, 20.0, regiao)  # canto superior
    v = regiao[regiao.viavel].groupby("g1")["g2"].min()
    g1b = float(v.index[len(v) // 2])
    assert dentro_do_dominio(g1b, float(v.loc[g1b]), regiao)  # exatamente na borda
    assert not dentro_do_dominio(g1b, float(v.loc[g1b]) - 0.01, regiao)


def test_retidos_nunca_no_ajuste():
    d = _resumo_sintetico()
    retido = pd.Series(np.random.default_rng(1).random(len(d)) < 0.2, index=d.index)
    vistos = []

    def espiao(dados, teste, n1, n2, alfa):
        vistos.extend(zip(dados["g1"].round(9), dados["g2"].round(9)))
        return ajustar(dados, teste, n1, n2, alfa)

    ajs = ajustar_todos(d, retido, ajustar_fn=espiao)
    assert len(ajs) == 1
    ret = set(zip(d.loc[retido, "g1"].round(9), d.loc[retido, "g2"].round(9)))
    assert retido.sum() > 0 and len(vistos) == (~retido).sum()
    assert not (ret & set(vistos))


def test_validacao_e_acuracias_sinteticas():
    d = _resumo_sintetico()
    retido = pd.Series(np.random.default_rng(2).random(len(d)) < 0.2, index=d.index)
    ajs = ajustar_todos(d, retido)
    v = validar_retidos(ajs, d, retido)
    assert len(v) == retido.sum()
    assert (v.acerto_tolerante | ~v.acerto_estrito).all()  # estrito implica tolerante
    a = acuracias(v)
    assert set(a.nivel) == {"teste", "combinacao", "alfa", "total"}
    assert a.loc[a.nivel == "total", "n"].iloc[0] == len(v)
    assert a.loc[a.nivel == "total", "acuracia_estrita"].iloc[0] > 0.9


def test_externas_dominio_e_sensibilidade():
    regiao = pd.read_csv(REGIAO)
    d = _resumo_sintetico()
    ajs = ajustar_todos(d, pd.Series(False, index=d.index))
    ext = pd.DataFrame({"populacao": ["t5", "lognormal"], "g1": [0.0, 43.0], "g2": [6.0, 3000.0],
                        "n1": 10, "n2": 10, "alfa": 0.05, "teste": "t_clas", "k": 0,
                        "n_rej": [500, 900], "n_rep": 10_000})
    e = validar_externas(ajs, ext, regiao)
    assert list(e.dominio) == ["dentro", "extrapolacao"]
    assert list(e.populacao) == ["t5", "lognormal"]
    nm = regiao[regiao.viavel & ~regiao.monotona].iloc[0]
    d2 = pd.concat([d, d.iloc[[0]].assign(g1=nm.g1, g2=nm.g2)], ignore_index=True)
    s = sensibilidade_nao_monotonas(d2, regiao, resumo_k0_retidos=d.iloc[:5].assign(g1=9.0), passo_g1=0.1, passo_g2=1.0)
    assert len(s) == 1 and s.n_nao_monotonos.iloc[0] >= 1
    assert s.max_abs_delta_taxa.iloc[0] >= 0


def test_mascara_invalida_levanta():
    d = _resumo_sintetico()
    ruim = pd.Series(False, index=d.index + 1000)
    with pytest.raises(ValueError, match="mascara_retidos"):
        ajustar_todos(d, ruim)
    with pytest.raises(ValueError, match="mascara_retidos"):
        validar_retidos([], d, ruim)
    with pytest.raises(ValueError):
        ajustar_todos(d, pd.Series(0, index=d.index))


def test_sensibilidade_detecta_vazamento():
    regiao = pd.read_csv(REGIAO)
    d = _resumo_sintetico()
    with pytest.raises(ValueError, match="vazamento"):
        sensibilidade_nao_monotonas(d, regiao, resumo_k0_retidos=d.iloc[:3])


# ---------------------------------------------------------------------------
# Regra de decisão, tabelas de leitura e CLI
# ---------------------------------------------------------------------------

from robustez2m.fronteira import Ajuste, regra  # noqa: E402


def _falso(teste, taxa, alfa=0.05):
    a = Ajuste(teste, 10, 10, alfa, None, float("nan"), float("nan"), True, "", None, taxa)
    a.prever_fn = lambda g1, g2: np.full(np.shape(g1), taxa)
    return a


def test_regra_ordena_e_classifica():
    ajustes = [_falso("t_satt", 0.09), _falso("t_clas", 0.05)]
    r = regra(ajustes, 1.0, 3.0, 10, 10, 0.05)
    assert list(r.columns) == ["teste", "rotulo", "taxa_prev", "p_robusto", "classe"]
    assert list(r["teste"]) == ["t_clas", "t_satt"]
    assert r.loc[0, "classe"] == "robusto" and r.loc[1, "classe"] == "liberal"
    assert r.loc[0, "rotulo"] == "t clássico"


def _sinteticos(tmp_path):
    reg = pd.read_csv(Path(__file__).resolve().parents[1] / "saidas/grade/regiao_viavel.csv")
    viav = reg[reg["viavel"]].sort_values(["g1", "g2"]).reset_index(drop=True)
    pts = viav.iloc[:: max(1, len(viav) // 40)].head(40)
    rng = np.random.default_rng(1)
    n_rep = 2000
    linhas = []
    for bid, (g1, g2) in enumerate(zip(pts["g1"], pts["g2"])):
        for teste, viés in (("t_clas", 0.3), ("wmw", 0.0)):
            for alfa in (0.05, 0.01):
                for k in (0, 2):
                    z = norm.ppf(alfa) + (0.0 if k == 0 else 1.5)
                    z = z + viés * 0.1 * g1 + 0.02 * g2 * (teste == "t_clas")
                    p = norm.cdf(z)
                    x = int(rng.binomial(n_rep, p))
                    linhas.append(dict(bloco_id=bid, populacao="", dist="fleishman", g1=g1, g2=g2,
                                       n1=5, n2=5, k=k, alfa=alfa, teste=teste,
                                       n_rej=x, n_rep=n_rep, taxa=100 * x / n_rep))
    grade = pd.DataFrame(linhas)
    val = []
    for pop, (g1, g2) in {"normal": (0.0, 0.0), "exp": (2.0, 6.0)}.items():
        for teste in ("t_clas", "wmw"):
            for alfa in (0.05, 0.01):
                for k in (0, 2):
                    x = int(rng.binomial(n_rep, norm.cdf(norm.ppf(alfa) + (1.5 if k else 0))))
                    val.append(dict(bloco_id=0, populacao=pop, dist=pop, g1=g1, g2=g2, n1=5, n2=5,
                                    k=k, alfa=alfa, teste=teste, n_rej=x, n_rep=n_rep,
                                    taxa=100 * x / n_rep))
    pg, pv = tmp_path / "grade.parquet", tmp_path / "val.parquet"
    grade.to_parquet(pg)
    pd.DataFrame(val).to_parquet(pv)
    return pg, pv


def test_cli_fronteira_sintetico(tmp_path):
    from robustez2m import cli

    pg, pv = _sinteticos(tmp_path)
    reg = Path(__file__).resolve().parents[1] / "saidas/grade/regiao_viavel.csv"
    saida = tmp_path / "fronteira"
    cli.main(["fronteira", "--resumo", str(pg), "--validacao", str(pv), "--regiao", str(reg),
              "--saida", str(saida), "--processos", "1", "--n-boot", "30"])
    aj = pd.read_csv(saida / "ajustes.csv")
    assert len(aj) == 4  # 2 testes x 1 combinação x 2 alfa
    for c in ["teste", "n1", "n2", "alfa", "df", "aic", "dispersao", "convergiu", "aviso",
              "liberal", "robusto", "conservador"]:
        assert c in aj.columns
    for nome in ["validacao_retidos.csv", "validacao_externa.csv", "sensibilidade.csv", "LEIAME.md",
                 "tabela_leitura_5x5_a0.05.md", "tabela_leitura_5x5_a0.01.md",
                 "fig_fronteira_5x5_a0.05.png", "fig_fronteira_5x5_a0.01.png"]:
        assert (saida / nome).exists(), nome
    ve = pd.read_csv(saida / "validacao_externa.csv")
    assert {"populacao", "dominio", "taxa_prev"} <= set(ve.columns)
    assert "—" in (saida / "tabela_leitura_5x5_a0.05.md").read_text(encoding="utf-8")
    assert "Co-Authored" not in (saida / "LEIAME.md").read_text(encoding="utf-8")


def test_aviso_separa_escolhido_de_descartados(monkeypatch):
    import robustez2m.fronteira as fr

    real = fr._tentar

    def com_aviso_em_d6(dados, y, d, scale=None):
        res, ok, av, info = real(dados, y, d, scale)
        return res, ok, (av + ["d=6: aviso simulado"] if d == 6 else av), info

    monkeypatch.setattr(fr, "_tentar", com_aviso_em_d6)
    d, _ = _dados_probit(seed=5, n_rep=2000)
    # força d=6 fora: sem ele ser elegível, o escolhido é outro d
    monkeypatch.setattr(fr, "GRAUS", (3, 4, 6))
    orig = fr._tentar

    def so_d6_ruim(dados, y, dd, scale=None):
        res, ok, av, info = orig(dados, y, dd, scale)
        return res, (ok and dd != 6), av, info

    monkeypatch.setattr(fr, "_tentar", so_d6_ruim)
    aj = fr.ajustar(d[["g1", "g2", "n_rej", "n_rep"]], "t_clas", 10, 10, 0.05)
    assert aj.df != 6 and aj.convergiu
    assert aj.aviso == ""
    assert "d=6" in aj.aviso_descartados


def test_ajustar_paralelo_igual_ao_serial():
    from robustez2m.fronteira import ajustar_paralelo

    partes = []
    for i, teste in enumerate(["t_clas", "wmw", "bm"]):
        d, _ = _dados_probit(seed=10 + i, n_rep=2000)
        if teste == "bm":
            d["n_rej"] = 0  # grupo degenerado
        d["n1"], d["n2"], d["alfa"], d["teste"], d["k"] = 10, 10, 0.05, teste, 0
        partes.append(d)
    resumo = pd.concat(partes, ignore_index=True)
    retido = pd.Series(np.arange(len(resumo)) % 5 == 0, index=resumo.index)
    serial = ajustar_todos(resumo, retido)
    par = ajustar_paralelo(resumo, retido, 2)
    assert [a.teste for a in serial] == [a.teste for a in par]
    g1 = np.linspace(0, 3, 15)
    g2 = np.linspace(0, 10, 15)
    for s, p in zip(serial, par):
        assert s.df == p.df and s.convergiu == p.convergiu
        assert s.aviso == p.aviso
        np.testing.assert_allclose(prever(s, g1, g2), prever(p, g1, g2), rtol=1e-9, atol=1e-12)
    bm = [a for a in par if a.teste == "bm"][0]
    assert bm.resultado is None or not bm.convergiu


def test_cli_regra(tmp_path, capsys):
    from robustez2m import cli

    pg, _ = _sinteticos(tmp_path)
    cli.main(["regra", "--g1", "0.5", "--g2", "1", "--n1", "5", "--n2", "5", "--alfa", "0.05",
              "--resumo", str(pg), "--n-boot", "20"])
    out = capsys.readouterr().out
    for rot in (TESTES_ROTULOS["t_clas"], TESTES_ROTULOS["wmw"]):
        assert rot in out
    assert "robusto" in out or "liberal" in out or "conservador" in out
