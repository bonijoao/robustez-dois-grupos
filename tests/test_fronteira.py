import numpy as np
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
