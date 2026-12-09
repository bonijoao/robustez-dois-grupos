# Fase 1 — Reprodução de Silva & Ferreira (2002) — Plano de Implementação

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Pacote `robustez2m` que reproduz as Tabelas 1 e 2 e as Figuras 1 e 2 de Silva & Ferreira (2002), com otimização verificável (versão ingênua = versão vetorizada) e com os Achados 3, 4 e 5 resolvidos empiricamente.

**Architecture:** Um motor que executa um **bloco** = (população, n₁, n₂) e grava a matriz de p-valores por repetição em Parquet. Os geradores ficam atrás do protocolo `Populacao`, os testes recebem arrays e devolvem p-valores, e a análise deriva taxas e ICs do Parquet. Esta fase cobre as etapas 1–5 da Seção 11 da spec, mais o executor mínimo (paralelismo + retomada) que a reprodução exige. Fleishman, os 5 testes restantes, o portão de calibração, a grade e o metamodelo ficam para o plano da Fase 2.

**Tech Stack:** Python ≥ 3.12, `uv`, `numpy`, `scipy`, `pandas`, `pyarrow`, `matplotlib`, `pytest`.

**Spec:** `docs/superpowers/specs/2026-09-29-fronteiras-robustez-dois-grupos-design.md`

## Global Constraints

- Autoria exclusivamente humana: nenhum `Co-Authored-By`, nenhuma menção a IA em commits, `pyproject.toml`, README ou artigo. Autores no `pyproject.toml`: bonijoao, uaipedro.
- Todas as populações padronizadas para μ = 100 e σ = 10; curtose sempre **em excesso** (0 na normal).
- Reprodução: 2.000 repetições Monte Carlo, B = 2.000, α ∈ {5%, 1%}, k ∈ {0, 1, 2, 3, 4}, deslocamento `x₂ + k·√(σ²/n₁ + σ²/n₂)` com σ = 10.
- Combinações amostrais (as 6 da união): (5,5), (5,20), (5,60), (10,10), (20,20), (60,60).
- Todo teste é bilateral e devolve p-valor, nunca decisão.
- Saída: um Parquet por bloco em `resultados/`, p-valores em `float32`; o diretório `resultados/` é gitignored.
- Sementes: `numpy.random.SeedSequence` indexada pelo **identificador do bloco**, nunca pela ordem de execução. Semente raiz fixa: `SEMENTE_RAIZ = 17711776`.
- Julgamento de concordância: IC de 99% para proporções de Clopper–Pearson (o método exato recomendado por Leemis & Trivedi; é o que reproduz [3,82%; 6,39%] e [0,52%; 1,73%] do artigo). Robustez: critério liberal de Bradley, [0,5α; 1,5α].
- Comandos rodam com `uv run`; o lockfile `uv.lock` é commitado.

## Review Focus

1. **Variância nula numa reamostragem do bootstrap de Manly** (com n = 5, reamostrar resíduos pode gerar grupos constantes): a estatística não pode virar `NaN` silenciosamente; espera-se p-valor finito em [0, 1]. Teste na Task 4.
2. **Processo morto no meio da escrita de um bloco**: um Parquet truncado não pode ser tratado como "pronto" na retomada; espera-se escrita em arquivo temporário + `os.replace`. Teste na Task 6.
3. **Número de processos diferente**: 1 processo e 2 processos devem produzir arquivos com p-valores idênticos. Teste na Task 6.
4. **n₁ ≠ n₂ muito desbalanceado** (5, 60): bugs de broadcasting na vetorização; espera-se igualdade com a versão ingênua também nesse caso. Testes nas Tasks 3 e 4 usam (5, 60).
5. **Valores publicados com vírgula decimal**: os CSVs de referência usam ponto; um valor lido como string quebraria a comparação. Teste de tipos na Task 1.

---

## Estrutura de arquivos

```
pyproject.toml, uv.lock, .gitignore
referencias/silva-ferreira-2002-robustez-duas-medias.pdf
referencias/README.md
dados/silva_ferreira_2002_tabela1.csv     valores publicados, Tabela 1 (k=0)
dados/silva_ferreira_2002_tabela2.csv     valores publicados, Tabela 2 (k=1 e k=4)
src/robustez2m/__init__.py                __version__
src/robustez2m/referencia.py              carrega os CSVs publicados
src/robustez2m/geradores.py               protocolo Populacao + 4 distribuições
src/robustez2m/testes.py                  t clássico, Welch–Satterthwaite, gl mínimo, Manly
src/robustez2m/analise.py                 taxas, Clopper–Pearson, Bradley, poder teórico, comparações
src/robustez2m/cenarios.py                Bloco + catálogo reproducao_artigo() + varredura_lognormal()
src/robustez2m/motor.py                   executa um bloco -> DataFrame de p-valores
src/robustez2m/execucao.py                pool de processos, escrita atômica, retomada
src/robustez2m/relatorio.py               Tabelas 1 e 2 no formato do artigo + Figuras 1 e 2
src/robustez2m/cli.py                     reproducao | relatorio-reproducao | achado4 | achado3
tests/test_<modulo>.py                    um arquivo por módulo
saidas/reproducao/                        tabelas e figuras geradas (commitadas)
```

---

### Task 1: Esqueleto do projeto e dados de referência

**Files:**
- Create: `pyproject.toml`, `.gitignore`, `src/robustez2m/__init__.py`, `src/robustez2m/referencia.py`, `referencias/README.md`, `dados/silva_ferreira_2002_tabela1.csv`, `dados/silva_ferreira_2002_tabela2.csv`
- Move: `Comparação da robustez de alternativas do teste de igualdade de duas médias populacionais sob não normalidade por simulação Monte Carlo.pdf` → `referencias/silva-ferreira-2002-robustez-duas-medias.pdf` (pendência antiga: o `mv` falhou em 29/09 porque o PDF estava aberto; fechar o leitor antes)
- Test: `tests/test_referencia.py`

**Interfaces:**
- Produces: `referencia.tabela1() -> pd.DataFrame` e `referencia.tabela2() -> pd.DataFrame`, ambas em formato **longo** com colunas `n1:int, n2:int, k:int, dist:str, alfa:float, coluna:str, valor:float`; `dist ∈ {"normal","exponencial","lognormal","weibull"}`, `coluna ∈ {"t_satt","t_glmin","t_boot"}` (rótulos do artigo), `alfa ∈ {0.05, 0.01}`, `valor` em **porcentagem**.

- [ ] **Step 1: Criar `pyproject.toml`** com nome `robustez2m`, `requires-python = ">=3.12"`, layout `src/`, dependências `numpy`, `scipy`, `pandas`, `pyarrow`, `matplotlib`; grupo dev com `pytest`; autores `bonijoao` e `uaipedro`. `.gitignore` com `resultados/`, `.venv/`, `__pycache__/`. Rodar `uv sync` e confirmar que gera `uv.lock`.

- [ ] **Step 2: Mover o PDF e escrever `referencias/README.md`** com a citação completa, chave bibtex `silva2002robustez` e status "lido".

- [ ] **Step 3: Criar os CSVs** em formato largo, separador vírgula e ponto decimal (o loader converte para longo). Valores transcritos das páginas 1774 e 1776 do artigo.

`dados/silva_ferreira_2002_tabela1.csv` (k = 0):

```
n1,n2,dist,satt5,glmin5,boot5,satt1,glmin1,boot1
5,20,normal,5.25,4.80,5.10,1.20,0.85,1.10
5,20,exponencial,7.70,4.55,5.40,2.90,0.60,1.05
5,20,lognormal,7.00,1.70,3.15,0.90,0.05,0.25
5,20,weibull,5.30,4.95,5.00,1.45,0.70,0.90
5,5,normal,4.90,4.90,5.25,0.90,0.90,0.95
5,5,exponencial,3.70,3.65,5.40,0.65,0.65,0.80
5,5,lognormal,0.85,0.85,2.45,0.05,0.05,0.25
5,5,weibull,4.50,4.45,4.95,1.00,1.00,0.95
10,10,normal,5.40,5.40,5.45,1.20,1.15,1.20
10,10,exponencial,3.60,3.15,4.45,0.75,0.50,0.95
10,10,lognormal,1.60,1.50,3.50,0.10,0.10,0.35
10,10,weibull,4.85,4.80,5.05,0.80,0.80,0.95
20,20,normal,5.40,5.40,5.35,1.20,1.20,1.15
20,20,exponencial,3.95,3.70,4.35,0.65,0.65,0.80
20,20,lognormal,2.10,1.95,3.45,0.15,0.15,0.50
20,20,weibull,4.15,4.10,4.20,0.90,0.90,1.00
60,60,normal,5.45,5.45,5.55,1.10,1.10,1.10
60,60,exponencial,4.20,4.10,4.30,0.75,0.75,0.90
60,60,lognormal,3.05,3.00,3.90,0.20,0.20,0.60
60,60,weibull,5.70,5.70,5.60,1.05,1.00,1.10
```

`dados/silva_ferreira_2002_tabela2.csv`:

```
n1,n2,k,dist,satt5,glmin5,boot5,satt1,glmin1,boot1
5,5,1,normal,14.75,14.60,15.10,4.25,4.25,4.05
5,5,1,exponencial,17.35,17.10,19.95,4.50,4.40,5.30
5,5,1,lognormal,61.50,61.15,66.35,42.80,41.90,49.00
5,5,1,weibull,13.15,13.10,13.80,3.75,3.75,3.70
5,5,4,normal,93.70,93.65,93.60,15.60,15.35,15.05
5,5,4,exponencial,93.15,93.05,93.30,70.70,70.30,69.65
5,5,4,lognormal,94.05,94.00,95.90,87.55,87.25,90.75
5,5,4,weibull,93.10,92.90,93.25,71.45,71.05,70.35
20,20,1,normal,17.30,17.20,17.05,5.40,5.35,5.30
20,20,1,exponencial,16.25,16.00,16.90,5.05,4.65,6.40
20,20,1,lognormal,47.90,47.50,51.65,32.85,32.15,38.20
20,20,1,weibull,17.40,17.30,17.50,5.60,5.45,5.75
20,20,4,normal,97.50,97.45,97.45,88.15,88.15,88.80
20,20,4,exponencial,95.65,95.45,95.95,87.55,87.20,88.15
20,20,4,lognormal,95.40,95.40,96.25,91.60,91.35,93.65
20,20,4,weibull,96.35,96.35,96.40,88.65,88.45,88.70
5,20,1,normal,15.50,14.65,14.65,5.05,4.45,5.10
5,20,1,exponencial,22.40,21.70,22.80,11.25,5.90,10.30
5,20,1,lognormal,64.85,60.55,65.95,51.75,40.50,52.60
5,20,1,weibull,17.75,17.60,17.60,5.30,4.35,5.15
5,20,4,normal,96.45,96.40,96.90,86.15,85.90,86.50
5,20,4,exponencial,88.45,88.40,89.85,82.25,82.00,82.55
5,20,4,lognormal,93.25,92.85,93.95,87.90,85.65,91.25
5,20,4,weibull,94.95,94.80,95.50,85.75,85.65,86.00
```

- [ ] **Step 4: Write the failing test** `tests/test_referencia.py`:

```python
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
```

- [ ] **Step 5: Run** `uv run pytest tests/test_referencia.py -v` — Expected: FAIL (módulo inexistente).

- [ ] **Step 6: Implementar `referencia.py`**: ler o CSV com `importlib.resources`/caminho relativo à raiz, acrescentar `k=0` na Tabela 1, `melt` das seis colunas largas, mapeando `satt5 → (t_satt, 0.05)`, `glmin1 → (t_glmin, 0.01)` etc.

- [ ] **Step 7: Run** o teste — Expected: PASS.

- [ ] **Step 8: Commit**

```bash
git add pyproject.toml uv.lock .gitignore src tests dados referencias
git commit -m "Esqueleto do pacote e tabelas publicadas de Silva e Ferreira (2002)"
```

---

### Task 2: Geradores de população

**Files:**
- Create: `src/robustez2m/geradores.py`
- Test: `tests/test_geradores.py`

**Interfaces:**
- Produces:
  - `class Populacao(Protocol)`: `id: str` (com parâmetros, por exemplo `"lognormal(beta=1)"`); `nome: str` (sem parâmetros, ∈ {`"normal"`, `"exponencial"`, `"lognormal"`, `"weibull"`}, é o que vira a coluna `dist`); `media: float`; `desvio: float`; `assimetria: float`; `curtose: float` (em excesso); `amostrar(rng: np.random.Generator, n_rep: int, n: int) -> np.ndarray` de forma `(n_rep, n)`, `float64`.
  - Classes concretas (dataclasses congeladas): `Normal()`, `Exponencial()`, `LogNormal(beta: float)`, `Weibull(forma: float = 2.0)`. `id` legível e estável, por exemplo `"lognormal(beta=1)"` e `"weibull(forma=2)"`.
  - Todas devolvem `media == 100.0` e `desvio == 10.0`.

Geração por inversão (teorema da probabilidade integral, como no artigo): sortear `u = rng.random((n_rep, n))`, aplicar `F⁻¹(u)` da forma padrão e padronizar `100 + 10·(ε − μ_ε)/σ_ε`. Normal: `scipy.special.ndtri(u)`. Exponencial: `−log(1−u)`. Weibull: `(−log(1−u))^(1/forma)`. Lognormal: `exp(beta·ndtri(u))`; o parâmetro de locação é inerte, então fixe-o em 0.

- [ ] **Step 1: Write the failing tests**

```python
import numpy as np, pytest
from robustez2m.geradores import Normal, Exponencial, LogNormal, Weibull

@pytest.mark.parametrize("pop,g1,g2", [
    (Normal(), 0.0, 0.0),
    (Exponencial(), 2.0, 6.0),
    (LogNormal(beta=1.0), 6.184877, 110.936392),
    (Weibull(forma=2.0), 0.631111, 0.245089),
])
def test_momentos_teoricos(pop, g1, g2):
    assert pop.media == 100.0 and pop.desvio == 10.0
    assert pop.assimetria == pytest.approx(g1, abs=1e-5)
    assert pop.curtose == pytest.approx(g2, abs=1e-5)

@pytest.mark.parametrize("pop", [Normal(), Exponencial(), LogNormal(0.5), Weibull(2.0)])
def test_momentos_empiricos(pop):
    x = pop.amostrar(np.random.default_rng(1), 200, 5000)
    assert x.shape == (200, 5000)
    assert x.mean() == pytest.approx(100, abs=0.05)
    assert x.std() == pytest.approx(10, rel=0.01)

def test_lognormal_beta_pequeno_quase_normal():
    assert LogNormal(beta=0.0998).assimetria == pytest.approx(0.30, abs=0.01)

def test_mesma_semente_mesma_amostra():
    a = Exponencial().amostrar(np.random.default_rng(7), 3, 4)
    b = Exponencial().amostrar(np.random.default_rng(7), 3, 4)
    assert np.array_equal(a, b)
```

- [ ] **Step 2: Run** `uv run pytest tests/test_geradores.py -v` — Expected: FAIL.

- [ ] **Step 3: Implementar `geradores.py`**. Momentos analíticos: lognormal `γ₁ = (e^{β²}+2)√(e^{β²}−1)`, `γ₂ = e^{4β²}+2e^{3β²}+3e^{2β²}−6`; Weibull a partir de `Γ(1+i/forma)`, i = 1..4.

- [ ] **Step 4: Run** — Expected: PASS.

- [ ] **Step 5: Commit** — `git commit -m "Geradores de populacao padronizados (normal, exponencial, lognormal, Weibull)"`

---

### Task 3: Os três testes t (fechados), versões ingênua e vetorizada

**Files:**
- Create: `src/robustez2m/testes.py`
- Test: `tests/test_testes_t.py`

**Interfaces:**
- Produces (todas recebem `x1: (R, n1)`, `x2: (R, n2)` e devolvem `(R,)` de p-valores bilaterais, `float64`):
  - `p_t_classico(x1, x2)` — variância agrupada, ν = n₁+n₂−2
  - `p_t_satterthwaite(x1, x2)` — Welch, ν de Satterthwaite
  - `p_t_gl_minimo(x1, x2)` — estatística de Welch, ν = min(n₁−1, n₂−1)
  - `estat_t_agrupado(x1, x2) -> (R,)` — a estatística do t clássico (reusada pelo Manly)
  - Para cada `p_*` existe a gêmea `p_*_ingenuo` com laço explícito sobre as linhas, usando `math`/escalares; elas existem só para o teste de igualdade do objetivo 2.
  - `TESTES_FECHADOS: dict[str, Callable]` = `{"t_clas": p_t_classico, "t_satt": p_t_satterthwaite, "t_min": p_t_gl_minimo}`

- [ ] **Step 1: Write the failing tests**

```python
import numpy as np, pytest
from scipy import stats
from robustez2m import testes as T

rng = np.random.default_rng(3)
X1, X2 = rng.normal(size=(50, 5)), rng.normal(1, 2, size=(50, 60))

def test_classico_igual_scipy():
    ref = stats.ttest_ind(X1, X2, axis=1, equal_var=True).pvalue
    assert np.allclose(T.p_t_classico(X1, X2), ref)

def test_satterthwaite_igual_scipy():
    ref = stats.ttest_ind(X1, X2, axis=1, equal_var=False).pvalue
    assert np.allclose(T.p_t_satterthwaite(X1, X2), ref)

def test_gl_minimo_valor_fixo():
    x1 = np.array([[1., 2, 3, 4, 5]]); x2 = np.array([[2., 4, 6, 8, 10, 12]])
    t = (3 - 7) / np.sqrt(2.5/5 + 14/6)
    assert T.p_t_gl_minimo(x1, x2)[0] == pytest.approx(2 * stats.t.sf(abs(t), 4))

@pytest.mark.parametrize("nome", ["t_clas", "t_satt", "t_min"])
def test_ingenuo_igual_vetorizado(nome):
    f = T.TESTES_FECHADOS[nome]; g = getattr(T, f.__name__ + "_ingenuo")
    assert np.allclose(f(X1, X2), g(X1, X2), rtol=1e-12, atol=0)

@pytest.mark.parametrize("nome", ["t_clas", "t_satt"])
def test_p_uniforme_sob_h0_normal(nome):
    r = np.random.default_rng(11)
    p = T.TESTES_FECHADOS[nome](r.normal(size=(20000, 10)), r.normal(size=(20000, 10)))
    assert stats.kstest(p, "uniform").pvalue > 0.001

@pytest.mark.parametrize("nome", ["t_clas", "t_satt", "t_min"])
def test_invariancia_locacao_escala(nome):
    f = T.TESTES_FECHADOS[nome]
    assert np.allclose(f(X1, X2), f(3.7 + 0.01 * X1, 3.7 + 0.01 * X2))
```

- [ ] **Step 2: Run** `uv run pytest tests/test_testes_t.py -v` — Expected: FAIL.

- [ ] **Step 3: Implementar** com `np.var(..., ddof=1, axis=1)` e `scipy.stats.t.sf`; p = `2·sf(|t|, ν)`.

- [ ] **Step 4: Run** — Expected: PASS.

- [ ] **Step 5: Commit** — `git commit -m "Testes t classico, Welch-Satterthwaite e gl minimo, ingenuos e vetorizados"`

---

### Task 4: Bootstrap de Manly

**Files:**
- Modify: `src/robustez2m/testes.py`
- Test: `tests/test_manly.py`

**Interfaces:**
- Consumes: `estat_t_agrupado` (Task 3).
- Produces:
  - `dist_nula_manly(x1, x2, rng: np.random.Generator, B: int) -> np.ndarray (R, B)`: para cada linha, junta os resíduos `x1−x̄1` e `x2−x̄2` (tamanho N = n₁+n₂), sorteia `idx = rng.integers(0, N, size=(B, N))`, usa as n₁ primeiras colunas como grupo 1 e as demais como grupo 2 e devolve a estatística t agrupada. **Ordem de consumo do RNG pinada:** um `rng.integers` de forma `(B, N)` por linha, linha a linha, nessa ordem.
  - `dist_nula_manly_ingenuo(...)`: mesma ordem de consumo do RNG, laço também sobre b.
  - `p_bootstrap(t_obs: (R,), t_nula: (R, B)) -> (R,)` = `(1 + #{|t*| ≥ |t_obs|}) / (B + 1)`.
  - Interpretação registrada (o artigo diz "a estatística t do teste convencional"): a estatística é a do t **agrupado**.
  - Variância agrupada nula numa reamostragem: t* = 0 se a diferença de médias é 0 e ±inf caso contrário; nunca `NaN`.

Por que a distribuição nula é calculada uma vez por bloco: somar uma constante ao grupo 2 não altera nenhum resíduo, então a mesma `t_nula` serve para os 5 valores de k (spec 4.2); só `t_obs` muda.

- [ ] **Step 1: Write the failing tests**

```python
import numpy as np, pytest
from robustez2m import testes as T

def amostras(R=30, n1=5, n2=60, s=5):
    r = np.random.default_rng(s); return r.exponential(size=(R, n1)), r.exponential(size=(R, n2))

def test_ingenuo_igual_vetorizado():
    x1, x2 = amostras(R=8)
    a = T.dist_nula_manly(x1, x2, np.random.default_rng(1), 200)
    b = T.dist_nula_manly_ingenuo(x1, x2, np.random.default_rng(1), 200)
    assert np.array_equal(a, b)

def test_nula_invariante_ao_deslocamento():
    x1, x2 = amostras()
    a = T.dist_nula_manly(x1, x2, np.random.default_rng(2), 300)
    b = T.dist_nula_manly(x1, x2 + 17.0, np.random.default_rng(2), 300)
    assert np.allclose(a, b)

def test_converge_para_t_classico_sob_normalidade():
    r = np.random.default_rng(4); x1, x2 = r.normal(size=(40, 20)), r.normal(size=(40, 20))
    p_boot = T.p_bootstrap(T.estat_t_agrupado(x1, x2), T.dist_nula_manly(x1, x2, r, 20000))
    assert np.max(np.abs(p_boot - T.p_t_classico(x1, x2))) < 0.03

def test_variancia_nula_nao_gera_nan():
    x1 = np.array([[1., 1, 1, 1, 2]]); x2 = np.array([[1., 1, 1, 1, 1]])
    t = T.dist_nula_manly(x1, x2, np.random.default_rng(0), 5000)
    assert not np.isnan(t).any()
    p = T.p_bootstrap(T.estat_t_agrupado(x1, x2), t)
    assert 0 < p[0] <= 1
```

- [ ] **Step 2: Run** `uv run pytest tests/test_manly.py -v` — Expected: FAIL.

- [ ] **Step 3: Implementar** `dist_nula_manly` com laço só sobre as linhas e vetorização sobre B (memória O(B·N) por linha); `estat_t_agrupado` com `np.errstate` e a regra de variância nula acima.

- [ ] **Step 4: Run** — Expected: PASS.

- [ ] **Step 5: Commit** — `git commit -m "Bootstrap de Manly com distribuicao nula reaproveitada entre os k"`

---

### Task 5: Análise — taxas, Clopper–Pearson, Bradley e poder teórico

**Files:**
- Create: `src/robustez2m/analise.py`
- Test: `tests/test_analise.py`

**Interfaces:**
- Produces:
  - `ic_clopper_pearson(x: int, n: int, conf: float = 0.99) -> tuple[float, float]` (proporções em [0, 1])
  - `ic_nominal(alfa: float, n_rep: int = 2000, conf: float = 0.99) -> tuple[float, float]` = Clopper–Pearson centrado no valor nominal (x = alfa·n_rep)
  - `bradley(alfa: float) -> tuple[float, float]` = (0,5α; 1,5α)
  - `poder_teorico_t_agrupado(n1: int, n2: int, k: float, alfa: float) -> float` via t não central (`scipy.stats.nct`, ν = n₁+n₂−2, não centralidade k)
  - `resumir(df: pd.DataFrame, alfas=(0.05, 0.01)) -> pd.DataFrame`: recebe o DataFrame de p-valores de um ou mais blocos (colunas `bloco_id, dist, n1, n2, rep, k` + uma coluna por teste) e devolve formato longo `dist, n1, n2, k, alfa, teste, taxa` com a taxa em **porcentagem**.

- [ ] **Step 1: Write the failing tests**

```python
import pytest, numpy as np, pandas as pd
from robustez2m import analise as A

def test_reproduz_ics_publicados():
    lo, hi = A.ic_nominal(0.05)
    assert 100 * lo == pytest.approx(3.82, abs=0.01) and 100 * hi == pytest.approx(6.39, abs=0.01)
    lo, hi = A.ic_nominal(0.01)
    assert 100 * lo == pytest.approx(0.52, abs=0.01) and 100 * hi == pytest.approx(1.73, abs=0.01)

def test_bradley():
    assert A.bradley(0.05) == pytest.approx((0.025, 0.075))

def test_poder_teorico():
    assert 100 * A.poder_teorico_t_agrupado(5, 5, 1, 0.05) == pytest.approx(14.33, abs=0.01)
    assert 100 * A.poder_teorico_t_agrupado(5, 5, 4, 0.01) == pytest.approx(72.04, abs=0.01)

def test_resumir():
    df = pd.DataFrame({"bloco_id": "b", "dist": "normal", "n1": 5, "n2": 5, "rep": range(4),
                       "k": 0, "t_clas": [0.001, 0.03, 0.2, 0.9]})
    r = A.resumir(df).set_index(["alfa", "teste"]).taxa
    assert r[(0.05, "t_clas")] == 50.0 and r[(0.01, "t_clas")] == 25.0
```

- [ ] **Step 2: Run** `uv run pytest tests/test_analise.py -v` — Expected: FAIL.
- [ ] **Step 3: Implementar** (Clopper–Pearson via `scipy.stats.beta.ppf`; rejeição = `p <= alfa`).
- [ ] **Step 4: Run** — Expected: PASS.
- [ ] **Step 5: Commit** — `git commit -m "Analise: taxas, IC de Clopper-Pearson, Bradley e poder teorico"`

---

### Task 6: Motor, cenários e executor com retomada

**Files:**
- Create: `src/robustez2m/cenarios.py`, `src/robustez2m/motor.py`, `src/robustez2m/execucao.py`, `src/robustez2m/cli.py`
- Test: `tests/test_motor.py`, `tests/test_execucao.py`

**Interfaces:**
- Consumes: geradores (Task 2), `TESTES_FECHADOS`, `dist_nula_manly`, `p_bootstrap`, `estat_t_agrupado` (Tasks 3–4).
- Produces:
  - `@dataclass(frozen=True) class Bloco: pop: Populacao; n1: int; n2: int; n_rep: int; B: int; ks: tuple[int, ...] = (0, 1, 2, 3, 4)`, com a propriedade `id: str` = `f"{pop.id}|n1={n1}|n2={n2}|R={n_rep}|B={B}|k={','.join(map(str, ks))}"` e `arquivo: str` = `f"bloco_{sha256(id)[:16]}.parquet"`.
  - `semente_do_bloco(bloco_id: str) -> np.random.SeedSequence` = `SeedSequence(SEMENTE_RAIZ, spawn_key=(int(sha256(bloco_id)[:16], 16),))`.
  - `cenarios.COMBINACOES = [(5,5), (5,20), (5,60), (10,10), (20,20), (60,60)]`
  - `cenarios.reproducao_artigo(beta_lognormal: float, n_rep=2000, B=2000) -> list[Bloco]` (24 blocos)
  - `cenarios.varredura_lognormal(betas, combinacoes, n_rep=2000, B=2000) -> list[Bloco]` com `ks=(0,)`
  - `motor.executar_bloco(bloco: Bloco) -> pd.DataFrame` com colunas `rep:int32, k:int8, t_clas, t_satt, t_min, manly` (p-valores `float32`). Ordem do RNG: `x1 = pop.amostrar(rng, R, n1)`, `x2 = pop.amostrar(rng, R, n2)`, `t_nula = dist_nula_manly(x1, x2, rng, B)`; para cada k, `x2k = x2 + k·√(σ²/n1 + σ²/n2)` com σ = `pop.desvio`.
  - `execucao.executar(blocos: list[Bloco], pasta: Path, processos: int) -> None`: pula blocos cujo arquivo já existe; escreve em `arquivo + ".tmp"` e faz `os.replace`; metadados no schema do Parquet (`bloco_id`, `populacao`, os 4 momentos, `n1`, `n2`, `n_rep`, `B`, `semente`, `versao`, `git_sha`); usa `multiprocessing.Pool(processos)`.
  - `execucao.ler(pasta: Path) -> pd.DataFrame`: concatena todos os blocos e acrescenta as colunas `bloco_id, dist (= pop.nome), populacao (= pop.id), n1, n2` (a partir dos metadados; grave `nome` também nos metadados), no formato que `analise.resumir` consome.
  - CLI: `uv run python -m robustez2m.cli reproducao --processos N --beta-lognormal 1.0 --pasta resultados/reproducao`.

- [ ] **Step 1: Write the failing tests** (`tests/test_motor.py`)

```python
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
```

e `tests/test_execucao.py`:

```python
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
    df2 = motor.executar_bloco(b, escala=0.37)   # reescala x1 e x2 por 0.37 antes dos testes
    cols = ["t_clas", "t_satt", "t_min", "manly"]
    assert np.allclose(df[cols], df2[cols], atol=1e-6)
```

(`executar_bloco` ganha o parâmetro opcional `escala: float = 1.0`, que só existe para o teste do Achado 2.)

- [ ] **Step 2: Run** `uv run pytest tests/test_motor.py tests/test_execucao.py -v` — Expected: FAIL.
- [ ] **Step 3: Implementar** `cenarios.py`, `motor.py`, `execucao.py` e o subcomando `reproducao` do `cli.py` (argparse). `git_sha` via `git rev-parse HEAD`; `"desconhecido"` se falhar.
- [ ] **Step 4: Run** — Expected: PASS.
- [ ] **Step 5: Rodar a reprodução real com β provisório = 1,0**: `uv run python -m robustez2m.cli reproducao --processos 6 --beta-lognormal 1.0 --pasta resultados/reproducao`. Expected: 24 arquivos `bloco_*.parquet` em `resultados/reproducao`. Anotar o tempo total no commit.
- [ ] **Step 6: Commit** — `git commit -m "Motor por bloco, catalogo da reproducao e executor com retomada"`

---

### Task 7: Relatório da reprodução (Tabelas 1 e 2, Figuras 1 e 2) e Achado 5

**Files:**
- Create: `src/robustez2m/relatorio.py`
- Modify: `src/robustez2m/cli.py` (subcomando `relatorio-reproducao`)
- Test: `tests/test_relatorio.py`
- Output (commitado): `saidas/reproducao/tabela1.csv`, `tabela2.csv`, `tabela1.md`, `tabela2.md`, `figura1.png`, `figura2.png`

**Interfaces:**
- Consumes: `execucao.ler`, `analise.resumir`, `analise.ic_clopper_pearson`, `analise.poder_teorico_t_agrupado`, `referencia.tabela1/2`.
- Produces:
  - `comparar(resumo: pd.DataFrame, publicado: pd.DataFrame, mapa: dict[str, str]) -> pd.DataFrame`. `mapa` liga a coluna do artigo ao nosso teste; o padrão é `{"t_satt": "t_satt", "t_glmin": "t_min", "t_boot": "manly"}`, e a Task 8 pode trocá-lo. Saída: uma linha por célula publicada com `publicado`, `simulado`, `discrepancia = simulado − publicado` (pontos percentuais), `ic99_lo`, `ic99_hi` (Clopper–Pearson do valor **publicado** com n = 2000) e `concorda = ic99_lo ≤ simulado ≤ ic99_hi`.
  - Para as linhas `dist == "normal"` e `k > 0`, a coluna adicional `teorico` = `100·poder_teorico_t_agrupado`.
  - `tabela_formato_artigo(comp) -> str`: markdown com o layout das Tabelas 1 e 2 (blocos por n₁, n₂; linhas = distribuições; colunas = 3 testes × 2 α), cada célula no formato `simulado (publicado)`.
  - Figura 1: n₁ = 5, n₂ = 60, α = 5%, três painéis (Satterthwaite, gl mínimo, bootstrap), taxa × k com uma curva por distribuição. Figura 2: mesmas condições, dois painéis (normal, lognormal), uma curva por teste.

- [ ] **Step 1: Write the failing test**

```python
import pandas as pd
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
```

- [ ] **Step 2: Run** `uv run pytest tests/test_relatorio.py -v` — Expected: FAIL.
- [ ] **Step 3: Implementar** `relatorio.py` e o subcomando `relatorio-reproducao --pasta resultados/reproducao --saida saidas/reproducao`.
- [ ] **Step 4: Run** — Expected: PASS.
- [ ] **Step 5: Gerar as saídas reais** e conferir à mão:
  - (a) Normal, k = 0: todas as células simuladas dentro de [3,82; 6,39] (5%) e [0,52; 1,73] (1%).
  - (b) **Achado 5**: a linha normal, (5,5), k = 4, α = 1% publica 15,60 / 15,35 / 15,05 contra um poder teórico de 72,04%. Esperado: simulado ≈ 72, `concorda = False`, e as outras 17 células normais da Tabela 2 concordando com `teorico` (±2 p.p.). Registrar no `saidas/reproducao/LEIAME.md` como erro tipográfico provável do artigo.
- [ ] **Step 6: Commit** — `git add src tests saidas/reproducao && git commit -m "Relatorio da reproducao: Tabelas 1 e 2, Figuras 1 e 2 e achado 5"`

---

### Task 8: Achado 4 — a quem pertencem as colunas t(Satt) e t(Glmin)

Contexto que o executor precisa: a spec supõe que a coluna t(Glmin) é o t agrupado. A Tabela 2 enfraquece essa hipótese: com n₁ = n₂ e k = 1, o artigo traz t(Glmin) **menor** que t(Satt) (14,60 contra 14,75 em (5,5)), mas o t agrupado rejeita sempre **mais ou igual** ao de Welch quando n₁ = n₂, porque as estatísticas são idênticas e ν_agrupado ≥ ν_Satt. Nenhuma hipótese é assumida: as três candidatas são confrontadas com as duas colunas.

**Files:**
- Modify: `src/robustez2m/relatorio.py`, `src/robustez2m/cli.py` (subcomando `achado4`)
- Test: `tests/test_relatorio.py`
- Output: `saidas/reproducao/achado4.csv`, `saidas/reproducao/achado4.md`

**Interfaces:**
- Consumes: `comparar` (Task 7).
- Produces: `identificar_colunas(resumo, publicado, colunas=("t_satt", "t_glmin"), candidatos=("t_clas", "t_satt", "t_min"), excluir_dist=("lognormal",)) -> pd.DataFrame` com uma linha por (coluna publicada, candidato): `n_celulas`, `n_concorda`, `rmse` (p.p.) e `vies` médio (p.p.). As linhas de lognormal ficam de fora porque o β ainda é desconhecido (Task 9).

- [ ] **Step 1: Write the failing test** — resumo sintético em que o candidato `t_clas` coincide com a coluna publicada `t_glmin` e os outros erram por 3 p.p.; espera-se `n_concorda` máximo e `rmse == 0` exatamente para o par (`t_glmin`, `t_clas`).
- [ ] **Step 2: Run** — Expected: FAIL.
- [ ] **Step 3: Implementar** `identificar_colunas` e o subcomando `achado4`.
- [ ] **Step 4: Run** — Expected: PASS.
- [ ] **Step 5: Gerar `achado4.md`** com a tabela 2 × 3 e um parágrafo de conclusão: qual candidato explica cada coluna, com quantas células dentro do IC de 99%. Se nenhuma candidata explicar a coluna t(Glmin) (n_concorda baixo para as três), escrever isso; também é resultado.
- [ ] **Step 6: Commit** — `git commit -m "Achado 4: identificacao empirica das colunas t(Satt) e t(Glmin)"`

---

### Task 9: Achado 3 — engenharia reversa do β da lognormal

**Files:**
- Modify: `src/robustez2m/relatorio.py`, `src/robustez2m/cli.py` (subcomando `achado3`)
- Test: `tests/test_relatorio.py`
- Output: `saidas/reproducao/achado3.csv`, `achado3.png`, `achado3.md`; depois, a reprodução final refeita com o β estimado.

**Interfaces:**
- Consumes: `cenarios.varredura_lognormal`, `execucao.executar`/`ler`, `analise.resumir`, `comparar` com o `mapa` decidido na Task 8.
- Produces: `discrepancia_lognormal(resumo_varredura, tabela1, mapa) -> pd.DataFrame` com uma linha por β: `sse` (soma dos quadrados das discrepâncias em p.p. sobre as 5 combinações × 2 α × 3 colunas da Tabela 1, só lognormal) e `n_concorda` (de 30).

- [ ] **Step 1: Write the failing test** — duas "varreduras" sintéticas (β = 0,5 e β = 1,0), uma idêntica à tabela publicada; espera-se `sse == 0` e `n_concorda == 30` só nela.
- [ ] **Step 2: Run** — Expected: FAIL.
- [ ] **Step 3: Implementar** `discrepancia_lognormal` e o subcomando `achado3 --betas 0.1:1.5:0.05 --processos N` (29 valores de β × 5 combinações da Tabela 1, `ks=(0,)`, pasta `resultados/varredura_lognormal`).
- [ ] **Step 4: Run** — Expected: PASS.
- [ ] **Step 5: Rodar a varredura real**; gerar `achado3.png` (sse × β, com o mínimo marcado) e `achado3.md` com o β* estimado, o `n_concorda` em β* e a leitura da curva. Se a curva for plana perto do mínimo, reportar a faixa (risco listado na Seção 10 da spec). Registrar também γ₁ e γ₂ em β*.
- [ ] **Step 6: Refazer a reprodução final com β\***: `reproducao --beta-lognormal <β*> --pasta resultados/reproducao_final` + `relatorio-reproducao` para `saidas/reproducao/`. Expected: as linhas de lognormal da Tabela 1 passam a concordar na maioria das 30 células.
- [ ] **Step 7: Commit** — `git commit -m "Achado 3: beta da lognormal estimado por varredura e reproducao final"`

---

## Fora deste plano (Fase 2)

Os testes de permutação, Yuen, bootstrap-t de Yuen, Wilcoxon–Mann–Whitney e Brunner–Munzel; o teste de invariância de reflexão; `fleishman.py` e o mapa da região viável; o portão de calibração; a grade no servidor; `fronteira.py`; e `artigo/artigo.qmd`. Também a criação do repositório remoto `bonijoao/robustez-dois-grupos`, que é uma ação externa e depende de confirmação.

---

## Adendo (2026-12-09): ajuste conjunto do β

A spec (§7.4) manda minimizar a discrepância "contra as tabelas publicadas". A Tarefa 9 usou só a Tabela 1 (k = 0), onde a curva de SSE é plana (1,30 a 1,90). A revisão final mostrou que a Tabela 2 em k = 1 é muito mais sensível a β: com o mapeamento nominal, a discrepância média é cerca de 0 p.p. em β = 1,55 e de +5 a +8 p.p. em β = 1,65. A Tarefa 10 refaz o ajuste com as duas tabelas.

### Task 10: β por ajuste conjunto das Tabelas 1 e 2

**Files:**
- Modify: `src/robustez2m/relatorio.py`, `src/robustez2m/cli.py`
- Test: `tests/test_relatorio.py`
- Regenerate: `saidas/reproducao/*`

**Interfaces:**
- Consumes: `cenarios.varredura_lognormal(betas, combinacoes, n_rep, B)` (aceitar um novo parâmetro `ks`, default `(0,)`, para não mudar os ids dos blocos k = 0 já rodados), `relatorio.comparar`, `relatorio.MAPA_PRIMARIO` (nominal), `referencia.tabela1()`, `referencia.tabela2()`.
- Produces: `relatorio.discrepancia_lognormal_conjunta(resumo_t1: DataFrame, resumo_t2: DataFrame, mapa) -> DataFrame` com uma linha por β e as colunas `beta, sse_t1, n_t1, sse_t2, n_t2, sse, n_concorda, n_celulas`, onde `sse = sse_t1 + sse_t2` e `n_celulas = 66`.

- [ ] **Step 1: Teste.** `test_discrepancia_conjunta_soma_t1_t2`: com dois β sintéticos, onde um bate exatamente com as Tabelas 1 e 2 e o outro está deslocado em +10 p.p. só na Tabela 2, o β exato tem `sse == 0` e `n_celulas == 66`, e o deslocado tem `sse_t1 == 0` e `sse_t2 > 0`.
- [ ] **Step 2: Rodar o teste e ver falhar.**
- [ ] **Step 3: Implementar** `discrepancia_lognormal_conjunta`, chamando `discrepancia_lognormal`/`comparar` por tabela, sem duplicar a lógica do IC. Acrescentar `ks` a `varredura_lognormal` (default `(0,)`).
- [ ] **Step 4: Varredura k > 0.**
  - Primeiro, os blocos k ∈ {1, 4} sobre as combinações da Tabela 2 ((5,5), (5,20), (20,20)), com β de 0,10 a 2,00 em passo 0,05, R = B = 2000 e `--processos 2`, na pasta `resultados/varredura_lognormal_k`.
  - Depois, refinar com passo 0,01 em β* ± 0,05, nas duas varreduras: k = 0 sobre as 5 combinações da Tabela 1 em `resultados/varredura_lognormal`, e k ∈ {1, 4} em `resultados/varredura_lognormal_k`.
- [ ] **Step 5: Relatório.** `achado3.md`/`.csv`/`.png` passam a mostrar três curvas de SSE × β: só Tabela 1, só Tabela 2 e conjunta. Cada curva traz o piso de ruído (E[SSE] sob taxas iguais, 30, 36 e 66 células), o β* conjunto, a faixa em que SSE ≤ min + 2·dp do SSE de ruído (computado) e γ1/γ2 em β*.
- [ ] **Step 6: Reprodução final** com β* conjunto arredondado a 2 casas (`resultados/reproducao_final_conjunto`). Depois, `relatorio-reproducao` e `achado4` nessa pasta. LEIAME e README com o novo β e a sequência de comandos atualizada; todo número no texto vem de cálculo.
- [ ] **Step 7: Suíte completa e commit.**
