# Fase 3 — Metamodelo, fronteiras de robustez, validação e artigo — Plano de Implementação

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Transformar os resumos da grade de Fleishman em fronteiras de robustez por teste × (n₁, n₂) × α, validar a regra de decisão fora da amostra e redigir o artigo em Quarto.

**Architecture:** `fronteira.py` consome só os Parquet agregados de `saidas/grade/`, nunca o motor (spec §3.2). Para cada combinação teste × (n₁, n₂) × α ajusta-se, em k = 0, um GLM binomial probit sobre splines em produto tensorial de (γ₁, γ₂). Sobre uma malha densa da região viável o modelo classifica cada ponto como liberal, robusto ou conservador. A incerteza vem de bootstrap paramétrico dos coeficientes. A validação usa 20% dos pontos da grade retidos e as 12 distribuições externas. O artigo lê números e tabelas gerados por código; nenhum número é digitado à mão.

**Tech Stack:** Python ≥ 3.12, `uv`, `statsmodels` + `patsy` (nova dependência), `numpy`, `pandas`, `matplotlib`, `contourpy`; Quarto 1.6 com MiKTeX (`xelatex`) para o PDF.

**Spec:** `docs/superpowers/specs/2026-09-29-fronteiras-robustez-dois-grupos-design.md`, Seções 6.5, 6.6, 7, 9, 10 e etapas 9–10 da Seção 11. Pré-requisito: fase 2 concluída, com `saidas/grade/{resumo_grade,resumo_validacao}.parquet` e `regiao_viavel.csv`.

## Global Constraints

- Autoria exclusivamente humana: nenhum `Co-Authored-By` e nenhuma menção a IA em commits, código, saídas ou no artigo.
- A fronteira é de **erro tipo I**: usa só k = 0. α ∈ {5%, 1%}. A faixa de Bradley é [0,5α; 1,5α], ou seja, [2,5%; 7,5%] e [0,5%; 1,5%].
- O metamodelo é `statsmodels` GLM binomial com ligação probit e resposta (n_rej, n_rep − n_rej). O preditor é `te(cr(g1, df=d), cr(g2, df=d))`, com d escolhido por AIC em {3, 4, 5, 6} para cada ajuste.
- São 108 ajustes: 9 testes × 6 combinações × 2 α.
- 20% dos 427 pontos da grade ficam retidos, sorteados uma vez com `numpy.random.default_rng(2002)`. São os mesmos pontos para todos os ajustes e **nunca** entram em ajuste nenhum, nem no modelo final.
- Os 29 pontos não monótonos entram no ajuste. Uma análise de sensibilidade sem eles é reportada (Task 3).
- Os rótulos dos testes no artigo, na ordem da spec, são: t clássico, t de Welch–Satterthwaite, t com gl mínimo, bootstrap de Manly, permutação, Yuen, bootstrap-t de Yuen, Wilcoxon–Mann–Whitney e Brunner–Munzel.
- Todo número citado no artigo sai de `artigo/_variables.yml` ou de tabelas `.md` geradas por código.
- A correção da spec sobre a reflexão (plano da fase 2, "Desvios") entra no artigo: a invariância é exata para o erro tipo I; com k > 0, a população refletida equivale a deslocamento negativo.

## Review Focus

1. **Separação perfeita no GLM.** Em várias células a taxa é 0 ou próxima de 100% (testes muito conservadores com n = 5, ou liberais com caudas pesadas). O probit pode divergir ou dar erros-padrão enormes. Espera-se um ajuste que conclui com aviso registrado na tabela de ajustes, sem derrubar o lote. Teste na Task 1.
2. **Malha fora da região viável.** Uma predição em (γ₁, γ₂) inviável é extrapolação e não pode aparecer como fronteira. Espera-se a malha mascarada pela borda inferior viável interpolada. Teste na Task 2.
3. **Classe observada ruidosa perto da borda.** Na validação, um ponto retido com taxa observada a 0,1 p.p. da borda pode ser contado como erro do modelo. Espera-se a acurácia estrita e também a "acurácia com tolerância de Monte Carlo": um erro só conta se o IC de 99% observado estiver inteiro do outro lado. Teste na Task 3.
4. **Distribuições externas fora do domínio.** LogNormal(1,56) tem γ₁ ≈ 43; Beta(0,5; 0,5) tem γ₂ = −1,5, abaixo da borda viável. Espera-se que sejam rotuladas como extrapolação e que não entrem na acurácia dentro do domínio. Teste na Task 3.
5. **Sobredispersão.** Os pontos da grade têm 10.000 repetições cada; se o modelo de splines for rígido demais, os resíduos de Pearson inflam e a banda bootstrap fica estreita demais. Espera-se que o ajuste reporte χ²/gl de Pearson e, quando passar de 1,5, use `scale="X2"` nos erros-padrão. Teste na Task 1.

---

## Estrutura de arquivos

```
src/robustez2m/fronteira.py      divisão treino/retido, ajuste, malha, classificação, curvas, banda, validação, regra
src/robustez2m/cli.py            + fronteira | artigo-dados
tests/test_fronteira.py
saidas/fronteira/                ajustes.csv, validacao_retidos.csv, validacao_externa.csv, sensibilidade.csv,
                                 tabela_leitura_<n1>x<n2>_a<alfa>.md, fig_fronteira_<n1>x<n2>_a<alfa>.png, LEIAME.md
artigo/artigo.qmd                o artigo (português)
artigo/_quarto.yml               formato pdf, xelatex, bibliografia
artigo/_variables.yml            números gerados (não editar à mão)
artigo/tabelas/*.md              tabelas geradas
artigo/referencias.bib
```

---

### Task 1: Divisão dos pontos e ajuste do metamodelo

**Files:**
- Modify: `pyproject.toml` (adiciona `statsmodels`), `uv.lock`
- Create: `src/robustez2m/fronteira.py`
- Test: `tests/test_fronteira.py`

**Interfaces:**
- Produces:
  - `TESTES_ROTULOS: dict[str, str]`, com os rótulos em português na ordem da spec.
  - `dividir_pontos(pontos: pd.DataFrame, frac: float = 0.2, semente: int = 2002) -> pd.Series[bool]`. `pontos` tem as colunas `g1, g2`; o retorno é a coluna `retido`. O sorteio é determinístico e sem reposição, de `round(frac·len)` pontos, sobre os pontos ordenados por (g1, g2).
  - `@dataclass Ajuste`, com os campos `teste, n1, n2, alfa, df, aic, pearson_dispersao, convergiu: bool, aviso: str, resultado` (o `GLMResults` do statsmodels).
  - `ajustar(dados: pd.DataFrame, teste: str, n1: int, n2: int, alfa: float) -> Ajuste`.
    - `dados` vem de `resumo_grade` filtrado para k = 0 e para os pontos de treino. As colunas são `g1, g2, n_rej, n_rep`.
    - Ajusta d ∈ {3, 4, 5, 6} e fica com o menor AIC entre os que convergiram.
    - Se a dispersão de Pearson passar de 1,5, refaz com `scale="X2"`.
    - Captura avisos de convergência e separação em `aviso`, sem levantar.
  - `prever(ajuste: Ajuste, g1: ndarray, g2: ndarray) -> ndarray`, devolvendo a taxa prevista em fração.

- [ ] **Step 1: Testes.**
  - `test_dividir_pontos_deterministico`: com 427 pontos sintéticos, dá 85 retidos, o mesmo resultado em duas chamadas, e a mesma contagem independentemente da ordem de entrada das linhas.
  - `test_ajuste_recupera_superficie_probit`:
    - a superfície verdadeira é `p = Φ(−1.645 + 0.25·g1 + 0.03·g2)`;
    - n_rep = 10.000 e n_rej ~ Binomial, com `default_rng(5)`, sobre os pontos de uma grade 13 × 30;
    - `prever` erra menos de 0,004 em valor absoluto em todos os pontos.
  - `test_ajuste_separacao_nao_derruba`: com n_rej = 0 em todos os pontos, o ajuste devolve um `Ajuste` sem levantar exceção; `aviso` fica não vazio ou `convergiu` é False, e `prever` dá valores em [0, 1].
  - `test_sobredispersao_usa_x2`: com contagens geradas com variância extra (beta-binomial), `pearson_dispersao` passa de 1,5 e `resultado.scale` é maior que 1.
- [ ] **Step 2: Rodar** e ver falhar.
- [ ] **Step 3: Implementar.** Fórmula patsy `te(cr(g1, df=d), cr(g2, df=d))` com intercepto. `sm.GLM(..., family=Binomial(link=Probit()))` sobre `np.column_stack([n_rej, n_rep − n_rej])`.
- [ ] **Step 4: Rodar a suíte completa.**
- [ ] **Step 5: Commit** "Metamodelo probit com splines em produto tensorial e divisão de pontos retidos".

### Task 2: Malha viável, classificação, curvas de nível e banda bootstrap

**Files:**
- Modify: `src/robustez2m/fronteira.py`
- Test: `tests/test_fronteira.py`

**Interfaces:**
- Consumes: `Ajuste` e `prever` (Task 1); `saidas/grade/regiao_viavel.csv`, com as colunas `g1, g2, viavel, monotona, b, c, d`.
- Produces:
  - `malha_viavel(regiao: pd.DataFrame, passo_g1=0.01, passo_g2=0.05, g2_max=20.0) -> pd.DataFrame`, com as colunas `g1, g2`.
    - g1 vai de 0 a 3.
    - A borda inferior em cada g1 é a interpolação linear, entre as colunas da grade, do menor g2 viável. Os pontos abaixo dela saem da malha.
  - `classificar(taxa: ndarray, alfa: float) -> ndarray[str]`, devolvendo `"liberal"` se `taxa > 1.5·alfa`, `"conservador"` se `taxa < 0.5·alfa` e `"robusto"` nos demais casos.
  - `banda_bootstrap(ajuste, malha, alfa, n_boot: int = 500, semente: int = 2002) -> pd.DataFrame`.
    - Sorteia os coeficientes de N(β̂, Cov(β̂)), com a covariância já escalada.
    - Devolve a malha com as colunas `p_robusto`, `taxa_mediana`, `taxa_q025` e `taxa_q975`.
  - `curvas(ajuste, malha, alfa) -> dict[str, list[ndarray]]`, com as chaves `"inferior"` (nível 0,5α) e `"superior"` (nível 1,5α). Cada valor é uma lista de polilinhas `(m, 2)` extraídas com `contourpy` sobre a malha regular mascarada.
  - `resumo_classes(ajuste, malha, alfa) -> dict`, com as frações da área viável em cada classe e a borda que limita a região robusta (`"inferior"`, `"superior"`, `"ambas"` ou `"nenhuma"`).

- [ ] **Step 1: Testes.**
  - `test_malha_respeita_borda`: nenhum ponto da malha fica abaixo da borda interpolada. Com o `regiao_viavel.csv` real, o ponto (0, −1,2) fica fora e (0,25, −1,0) fica dentro.
  - `test_classificar_bradley`:
    - com α = 0,05, as taxas [0,02; 0,025; 0,05; 0,075; 0,08] dão `[conservador, robusto, robusto, robusto, liberal]`;
    - as bordas fechadas contam como robusto.
  - `test_curva_superior_analitica`:
    - com um `Ajuste` falso cuja previsão é `Φ(−1.645 + 0.05·g2)`, a curva de nível 0,075 é a reta g2 = (Φ⁻¹(0,075) + 1,645)/0,05;
    - as polilinhas extraídas ficam a menos de 0,06 dessa reta.
  - `test_banda_bootstrap_reprodutivel`: a mesma semente dá a mesma banda; `p_robusto` fica em [0, 1].
- [ ] **Step 2: Rodar, ver falhar, implementar, ver passar, suíte completa.**
- [ ] **Step 3: Commit** "Malha viável, classificação de Bradley, curvas de nível e banda bootstrap".

### Task 3: Validação fora da amostra e sensibilidade

**Files:**
- Modify: `src/robustez2m/fronteira.py`
- Test: `tests/test_fronteira.py`

**Interfaces:**
- Produces:
  - `validar_retidos(ajustes: list[Ajuste], resumo_k0: pd.DataFrame, retido: pd.Series) -> pd.DataFrame`. Uma linha por (teste, n1, n2, alfa, ponto retido), com as colunas:
    - `taxa_obs`, `ic99_lo`, `ic99_hi` (Clopper–Pearson, de `analise.ic_clopper_pearson`), `taxa_prev`;
    - `classe_obs`, `classe_prev`, `acerto_estrito`;
    - `acerto_tolerante`: só é False quando o IC observado inteiro cai numa classe diferente da prevista.
  - `dentro_do_dominio(g1, g2, regiao) -> bool`: 0 ≤ g1 ≤ 3, g2 ≤ 20 e g2 maior ou igual à borda inferior interpolada.
  - `validar_externas(ajustes, resumo_validacao_k0, regiao) -> pd.DataFrame`, com as mesmas colunas de `validar_retidos` mais `populacao` e `dominio ∈ {"dentro", "extrapolacao"}`. A previsão usa só (g1, g2) da população.
  - `sensibilidade_nao_monotonas(resumo_k0_treino, regiao) -> pd.DataFrame`. Para cada (teste, n1, n2, alfa), reajusta sem os pontos não monótonos e reporta a maior |Δ taxa prevista| na malha e a variação da acurácia nos retidos.
  - `acuracias(df) -> pd.DataFrame`: acurácia estrita e tolerante por teste, por combinação, por α e no total.

- [ ] **Step 1: Testes.**
  - `test_acerto_tolerante`: com α = 0,05 e n_rep = 10.000, um ponto com taxa_obs = 0,0755 (IC cruza 0,075) e classe prevista "robusto" tem `acerto_estrito` False e `acerto_tolerante` True.
  - `test_dominio`: na região real, LogNormal (γ₁ = 43) e Beta(0,5; 0,5) (0; −1,5) ficam em "extrapolacao"; t(5) (0; 6) e Gama(2) (1,414; 3) ficam "dentro".
  - `test_retidos_nunca_no_ajuste`: ajusta com uma função instrumentada que registra os (g1, g2) recebidos; a interseção com os retidos é vazia.
- [ ] **Step 2: Rodar, ver falhar, implementar, ver passar, suíte completa.**
- [ ] **Step 3: Commit** "Validação fora da amostra em dois níveis e sensibilidade aos pontos não monótonos".

### Task 4: Execução sobre a grade real: tabelas, figuras e regra de decisão

**Files:**
- Modify: `src/robustez2m/fronteira.py`, `src/robustez2m/cli.py`
- Test: `tests/test_fronteira.py`
- Generate: `saidas/fronteira/*`

**Interfaces:**
- Produces:
  - `regra(ajustes, g1, g2, n1, n2, alfa) -> pd.DataFrame`, com uma linha por teste e as colunas `teste, rotulo, taxa_prev, p_robusto, classe`, ordenada por |taxa_prev − α|.
  - `tabela_leitura(ajustes, resumo, n1, n2, alfa) -> str` (markdown):
    - linhas γ₁ ∈ {0; 0,5; 1; 1,5; 2; 2,5; 3}, colunas γ₂ ∈ {0; 2; 5; 10; 20} e "—" quando o ponto é inviável;
    - cada célula lista os rótulos curtos dos testes robustos;
    - abaixo, uma segunda tabela com o poder observado em k = 2, no ponto simulado mais próximo, dos testes robustos.
  - CLI `fronteira --resumo saidas/grade/resumo_grade.parquet --validacao saidas/grade/resumo_validacao.parquet --regiao saidas/grade/regiao_viavel.csv --saida saidas/fronteira --processos 2`. Os 108 ajustes podem rodar em paralelo por processos. O comando grava:
    - `ajustes.csv`: teste, n1, n2, alfa, df, aic, dispersão, convergiu, aviso e as frações de classe;
    - `validacao_retidos.csv`, `validacao_externa.csv` e `sensibilidade.csv`;
    - as 12 tabelas de leitura;
    - 12 figuras `fig_fronteira_<n1>x<n2>_a<alfa>.png`:
      - 3 × 3 painéis, um por teste;
      - cores para as classes, as curvas 0,5α e 1,5α, e a banda como contorno de `p_robusto` em 0,025 e 0,975;
      - os pontos das distribuições externas dentro do domínio, marcados com acerto ou erro;
      - Agg, 150 dpi, rótulos em português.
    - `LEIAME.md`, gerado por código: o que é cada arquivo, as acurácias principais e como regenerar.

- [ ] **Step 1: Teste** `test_regra_ordena_e_classifica`: com dois `Ajuste` falsos de taxas constantes 0,05 e 0,09, em α = 0,05 a regra devolve primeiro o de 0,05, classificado como "robusto", e o outro como "liberal".
- [ ] **Step 2: Rodar, ver falhar, implementar, ver passar, suíte completa.**
- [ ] **Step 3: Rodar sobre os dados reais** (no máximo 2 processos localmente). Conferir:
  - (a) os 108 ajustes existem; anotar no relatório quantos têm aviso;
  - (b) no ponto normal (0, 0), com α = 5%, o t clássico sai "robusto" em todas as combinações;
  - (c) as acurácias tolerantes nos retidos e nas externas dentro do domínio.
  - Ler 2 figuras para conferir a legibilidade.
- [ ] **Step 4: Commit** "Fronteiras de robustez, validação e tabelas de leitura sobre a grade completa".

### Task 5: O artigo

**Files:**
- Create: `artigo/_quarto.yml`, `artigo/artigo.qmd`, `artigo/referencias.bib`
- Modify: `src/robustez2m/cli.py` (comando `artigo-dados`)
- Generate: `artigo/_variables.yml`, `artigo/tabelas/*.md`, `artigo/artigo.pdf`

**Interfaces:**
- CLI `artigo-dados --saida artigo`. Lê `saidas/reproducao/*`, `saidas/grade/*` e `saidas/fronteira/*` e grava:
  - `_variables.yml`, com chaves planas em snake_case e valores já formatados com vírgula decimal. Exemplos: `beta_lognormal: "1,56"`, `n_pontos_viaveis: "427"`, `acuracia_retidos_tolerante: "…"`. Inclui todos os números usados no texto.
  - Tabelas em markdown:
    - Tabela 1 da reprodução, resumida;
    - achado 5;
    - acurácia por teste;
    - erros da validação externa, um por linha;
    - tabela de leitura de (5,5) e (60,60) a 5%.

O texto usa `{{< var chave >}}` e `{{< include tabelas/x.md >}}`, e as figuras entram por caminho relativo a `../saidas/...` (copiadas para `artigo/figuras/` pelo `artigo-dados`).

- [ ] **Step 1: Teste** `test_variables_sem_buracos`: depois de rodar `artigo-dados` sobre os dados reais, todo `{{< var x >}}` em `artigo.qmd` tem chave em `_variables.yml`, e todo `include` aponta para um arquivo existente. O teste lê os arquivos; não renderiza.
- [ ] **Step 2: Escrever o artigo**, em português e na voz dos autores, com as seções:
  1. Introdução.
  2. O experimento de Silva & Ferreira (2002) e a reprodução: protocolo e os achados 1 a 5, cada um com os números da fase 1.
  3. Por que a forma basta: a invariância (achado 2) como ponte para a grade; a correção sobre a reflexão.
  4. Métodos: os 9 testes, o sistema de Fleishman e a região viável (figura), a grade (repetições, B, sementes, blocos), o metamodelo e a validação.
  5. Resultados: as fronteiras por teste, qual borda é cruzada, a tabela de leitura e a validação fora da amostra (cada erro externo discutido).
  6. Discussão e limitações: pontos não monótonos, extrapolações, o achado 4 em aberto e os não-objetivos da spec §9 como trabalhos futuros.
  7. Conclusão.
  8. Disponibilidade: repositório público e comandos para regenerar.

  Regras do texto:
  - Autores: "João Paulo Bonifácio" e o segundo autor pelo usuário GitHub `uaipedro`, até os autores informarem o nome; registrar isso como pendência no relatório.
  - Nenhum número digitado à mão.
  - Referências em `referencias.bib`, só obras canônicas com metadados conferidos: Silva & Ferreira (2002); Fleishman (1978); Bradley (1978); Welch (1947); Satterthwaite (1946); Yuen (1974); Mann & Whitney (1947); Brunner & Munzel (2000); Manly (2007, livro); Clopper & Pearson (1934); Leemis & Trivedi (1996); Headrick (2010, livro).
  - Não inventar DOI nem páginas: campo incerto fica de fora e é listado no relatório.
- [ ] **Step 3: Renderizar** com `quarto render artigo/artigo.qmd --to pdf` (engine xelatex, MiKTeX já instalado). O PDF deve compilar sem erros e sem `?` de referência quebrada. Ler as primeiras páginas do PDF para conferir.
- [ ] **Step 4: Commit** "Artigo: rascunho completo gerado a partir das saídas", incluindo o PDF.
