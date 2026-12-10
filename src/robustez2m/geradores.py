"""Geradores de população padronizados (média 100, desvio 10).

Geração por inversão (teorema da probabilidade integral): ``u ~ U(0,1)``,
``ε = F⁻¹(u)`` na forma padrão e ``x = 100 + 10·(ε − μ_ε)/σ_ε``.
Curtose sempre em excesso (0 na normal).
"""

from dataclasses import dataclass
from math import exp, gamma, sqrt
from typing import Protocol

import numpy as np
from scipy.special import betaincinv, gammaincinv, ndtri, stdtrit

MEDIA = 100.0
DESVIO = 10.0


class Populacao(Protocol):
    id: str
    nome: str
    media: float
    desvio: float
    assimetria: float
    curtose: float

    @property
    def parametros(self) -> dict[str, float]: ...

    def amostrar(self, rng: np.random.Generator, n_rep: int, n: int) -> np.ndarray: ...


def _uniformes(rng, n_rep: int, n: int) -> np.ndarray:
    """Sorteia u em [0, 1) e mapeia u == 0 para o menor positivo (ruling R4)."""
    u = rng.random((n_rep, n))
    return np.where(u == 0.0, np.nextafter(0.0, 1.0), u)


def _padronizar(eps: np.ndarray, mu: float, sigma: float) -> np.ndarray:
    return (MEDIA + DESVIO * (eps - mu) / sigma).astype(np.float64, copy=False)


class _Base:
    media = MEDIA
    desvio = DESVIO

    @property
    def parametros(self) -> dict[str, float]:
        return {}


@dataclass(frozen=True)
class Normal(_Base):
    nome = "normal"
    assimetria = 0.0
    curtose = 0.0

    @property
    def id(self) -> str:
        return "normal"

    def amostrar(self, rng, n_rep, n):
        return _padronizar(ndtri(_uniformes(rng, n_rep, n)), 0.0, 1.0)


@dataclass(frozen=True)
class Exponencial(_Base):
    nome = "exponencial"
    assimetria = 2.0
    curtose = 6.0

    @property
    def id(self) -> str:
        return "exponencial"

    def amostrar(self, rng, n_rep, n):
        eps = -np.log1p(-_uniformes(rng, n_rep, n))
        return _padronizar(eps, 1.0, 1.0)


@dataclass(frozen=True)
class LogNormal(_Base):
    beta: float
    nome = "lognormal"

    @property
    def parametros(self) -> dict[str, float]:
        return {"beta": float(self.beta)}

    @property
    def id(self) -> str:
        return f"lognormal(beta={self.beta:g})"

    @property
    def assimetria(self) -> float:
        w = exp(self.beta**2)
        return (w + 2.0) * sqrt(w - 1.0)

    @property
    def curtose(self) -> float:
        w = exp(self.beta**2)
        return w**4 + 2.0 * w**3 + 3.0 * w**2 - 6.0

    def amostrar(self, rng, n_rep, n):
        w = exp(self.beta**2)
        mu, sigma = sqrt(w), sqrt(w * (w - 1.0))
        eps = np.exp(self.beta * ndtri(_uniformes(rng, n_rep, n)))
        return _padronizar(eps, mu, sigma)


@dataclass(frozen=True)
class Weibull(_Base):
    forma: float = 2.0
    nome = "weibull"

    @property
    def parametros(self) -> dict[str, float]:
        return {"forma": float(self.forma)}

    @property
    def id(self) -> str:
        return f"weibull(forma={self.forma:g})"

    def _g(self, i: int) -> float:
        return gamma(1.0 + i / self.forma)

    @property
    def _mu_sigma(self) -> tuple[float, float]:
        return self._g(1), sqrt(self._g(2) - self._g(1) ** 2)

    @property
    def assimetria(self) -> float:
        g1, g2, g3 = self._g(1), self._g(2), self._g(3)
        _, s = self._mu_sigma
        return (g3 - 3.0 * g1 * g2 + 2.0 * g1**3) / s**3

    @property
    def curtose(self) -> float:
        g1, g2, g3, g4 = (self._g(i) for i in (1, 2, 3, 4))
        _, s = self._mu_sigma
        return (g4 - 4.0 * g1 * g3 + 6.0 * g1**2 * g2 - 3.0 * g1**4) / s**4 - 3.0

    def amostrar(self, rng, n_rep, n):
        eps = (-np.log1p(-_uniformes(rng, n_rep, n))) ** (1.0 / self.forma)
        return _padronizar(eps, *self._mu_sigma)


@dataclass(frozen=True)
class Fleishman(_Base):
    """População pelo método das potências: X = −c + bZ + cZ² + dZ³, padronizada."""

    g1: float
    g2: float
    nome = "fleishman"

    def __post_init__(self):
        from .fleishman import coeficientes

        object.__setattr__(self, "g1", float(self.g1))
        object.__setattr__(self, "g2", float(self.g2))
        s = coeficientes(self.g1, self.g2)
        if s is None:
            raise ValueError(f"ponto (g1={self.g1}, g2={self.g2}) fora da região viável de Fleishman")
        object.__setattr__(self, "_coef", s)

    @property
    def parametros(self) -> dict[str, float]:
        b, c, d = self._coef
        return {"g1": self.g1, "g2": self.g2, "b": b, "c": c, "d": d}

    @property
    def id(self) -> str:
        return f"fleishman(g1={self.g1!r},g2={self.g2!r})"

    @property
    def assimetria(self) -> float:
        return self.g1

    @property
    def curtose(self) -> float:
        return self.g2

    def amostrar(self, rng, n_rep, n):
        b, c, d = self._coef
        z = ndtri(_uniformes(rng, n_rep, n))
        return _padronizar(-c + b * z + c * z**2 + d * z**3, 0.0, 1.0)


@dataclass(frozen=True)
class Gama(_Base):
    forma: float
    nome = "gama"

    def __post_init__(self):
        object.__setattr__(self, "forma", float(self.forma))

    @property
    def parametros(self) -> dict[str, float]:
        return {"forma": self.forma}

    @property
    def id(self) -> str:
        return f"gama(forma={self.forma!r})"

    @property
    def assimetria(self) -> float:
        return 2.0 / sqrt(self.forma)

    @property
    def curtose(self) -> float:
        return 6.0 / self.forma

    def amostrar(self, rng, n_rep, n):
        eps = gammaincinv(self.forma, _uniformes(rng, n_rep, n))
        return _padronizar(eps, self.forma, sqrt(self.forma))


@dataclass(frozen=True)
class Beta(_Base):
    a: float
    b: float
    nome = "beta"

    def __post_init__(self):
        object.__setattr__(self, "a", float(self.a))
        object.__setattr__(self, "b", float(self.b))

    @property
    def parametros(self) -> dict[str, float]:
        return {"a": self.a, "b": self.b}

    @property
    def id(self) -> str:
        return f"beta(a={self.a!r},b={self.b!r})"

    @property
    def _mu_sigma(self) -> tuple[float, float]:
        a, b = self.a, self.b
        return a / (a + b), sqrt(a * b / ((a + b) ** 2 * (a + b + 1.0)))

    @property
    def assimetria(self) -> float:
        a, b = self.a, self.b
        return 2.0 * (b - a) * sqrt(a + b + 1.0) / ((a + b + 2.0) * sqrt(a * b))

    @property
    def curtose(self) -> float:
        a, b = self.a, self.b
        return 6.0 * ((a - b) ** 2 * (a + b + 1.0) - a * b * (a + b + 2.0)) / (
            a * b * (a + b + 2.0) * (a + b + 3.0)
        )

    def amostrar(self, rng, n_rep, n):
        eps = betaincinv(self.a, self.b, _uniformes(rng, n_rep, n))
        return _padronizar(eps, *self._mu_sigma)


@dataclass(frozen=True)
class TStudent(_Base):
    gl: float
    nome = "t"
    assimetria = 0.0

    def __post_init__(self):
        object.__setattr__(self, "gl", float(self.gl))
        if self.gl <= 4.0:
            raise ValueError("t de Student exige gl > 4 (curtose finita)")

    @property
    def parametros(self) -> dict[str, float]:
        return {"gl": self.gl}

    @property
    def id(self) -> str:
        return f"t(gl={self.gl!r})"

    @property
    def curtose(self) -> float:
        return 6.0 / (self.gl - 4.0)

    def amostrar(self, rng, n_rep, n):
        u = np.clip(_uniformes(rng, n_rep, n), 1e-200, 1.0 - 1e-16)  # stdtrit dá ±inf em u ~ 1e-300
        eps = stdtrit(self.gl, u)
        return _padronizar(eps, 0.0, sqrt(self.gl / (self.gl - 2.0)))
