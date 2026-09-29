# Fronteiras de robustez do teste de igualdade de duas médias sob não normalidade

**Data:** 2026-09-29
**Autores:** bonijoao, uaipedro
**Status:** design aprovado; plano de implementação pendente

---

## 1. Contexto e objetivos

Trabalho final da disciplina de Estatística Computacional (UFLA), com ambição de
publicação. O artigo de referência é:

> Silva, A. R.; Ferreira, D. F. (2002). Comparação da robustez de alternativas do
> teste de igualdade de duas médias populacionais sob não normalidade por simulação
> Monte Carlo. *Acta Scientiarum*, Maringá, v. 24, n. 6, p. 1771-1776.

Três objetivos, na ordem em que serão entregues:

1. **Reprodução fiel** do experimento Monte Carlo de Silva & Ferreira (2002),
   reportando as Tabelas 1 e 2 e as Figuras 1 e 2 no formato original, acrescidas
   de colunas de discrepância contra os valores publicados.
2. **Otimização verificável** das implementações: versão ingênua com laço e versão
   vetorizada convivendo no pacote, com teste automatizado exigindo igualdade
   numérica entre as duas. A otimização passa a ser demonstrada, não declarada.
3. **Contribuição original — fronteiras de robustez.** Substituir as quatro
   distribuições nomeadas do artigo por uma grade contínua no plano
   (assimetria, curtose) via sistema de potência de Fleishman; localizar, para cada
   teste e cada tamanho amostral, a curva onde a taxa de erro tipo I cruza o limite
   de robustez de Bradley; entregar um metamodelo e uma regra de decisão validada
   fora da amostra.

**Sucesso do objetivo 1:** toda taxa reproduzida cai dentro do intervalo de
confiança de 99% de Leemis & Trivedi centrado no valor publicado, ou a divergência
é explicada por uma das ambiguidades documentadas na Seção 7.

**Sucesso do objetivo 3:** um pesquisador estima a assimetria e a curtose amostrais
dos próprios dados, entra com (n₁, n₂, α) e lê do metamodelo qual dos nove testes
controla o erro tipo I na sua situação — com acurácia medida em distribuições
*fora* da família de Fleishman.

---

## 2. Decisões travadas

| Dimensão | Decisão |
|---|---|
| Rol de testes | Núcleo de 9 (Seção 5) |
| Busca da fronteira | Varredura em grade + metamodelo probit/GLM binomial |
| Repositório | `bonijoao/robustez-dois-grupos`, público, `uaipedro` como colaborador com escrita |
| Autoria | Exclusivamente humana em todo artefato — commits, `pyproject.toml`, README, artigo |
| Artigo | Redigido em português, em Quarto; veículo decidido depois |
| Linguagem | Python, `numpy`/`scipy`/`statsmodels` sem cerimônia |
| Esquema de saída | Matriz de p-valores por repetição, Parquet por bloco |
| Execução | Servidor Linux remoto sem fila de jobs: `multiprocessing` + checkpoint + `tmux`/`nohup` |

---

## 3. Arquitetura

Um único motor de simulação. A reprodução do artigo e a grade de Fleishman não são
dois programas: são **dois catálogos de cenários** alimentando o mesmo executor,
com os geradores de população atrás de um protocolo comum.

```
src/robustez2m/
  fleishman.py   resolve (b,c,d) para (gama1, gama2) alvo; mapeia a regiao viavel
  geradores.py   protocolo Populacao + normal/exponencial/lognormal/weibull/fleishman
  testes.py      os 9 testes, vetorizados sobre repeticoes -> p-valor
  cenarios.py    catalogos: reproducao_artigo() e grade_fleishman()
  motor.py       executa um BLOCO -> matriz de p-valores
  execucao.py    paralelismo por processos, checkpoint, retomada
  analise.py     taxas, IC de Leemis-Trivedi, criterio de Bradley
  fronteira.py   metamodelo, curva de nivel, validacao fora da amostra
  cli.py         pontos de entrada: reproducao, grade, analise
```

### 3.1 O protocolo `Populacao`

Todo gerador expõe:

- `amostrar(rng, n_rep, n) -> ndarray (n_rep, n)`
- os quatro momentos teóricos: `media`, `desvio`, `assimetria`, `curtose`
  (curtose sempre **em excesso**, isto é, 0 para a normal)

Todos os geradores são padronizados para μ=100 e σ=10 — o "CV=10%" do artigo. Isso
coloca as quatro distribuições nomeadas e a família de Fleishman no **mesmo plano
de comparação**, que é o que permite afirmar no artigo onde exatamente cada
distribuição do artigo original cai na paisagem de robustez.

### 3.2 Padrão de projeto por módulo

Cada módulo tem uma responsabilidade e um contrato estreito: `geradores` não sabe
o que é um teste; `testes` recebe arrays e devolve p-valores, sem saber de onde
vieram; `motor` não sabe o que é paralelismo; `execucao` não sabe estatística.
`fronteira` consome apenas o Parquet agregado por `analise`, nunca o motor.

---

## 4. A unidade de trabalho, as sementes e o que vai para o disco

### 4.1 O bloco

A unidade paralelizável **não é o cenário, é o bloco** = (população, n₁, n₂). Cada
bloco gera as amostras uma única vez e delas extrai tudo:

- **Os 9 testes veem as mesmas amostras** → a comparação entre testes é pareada e o
  ruído Monte Carlo cancela. É isso que dá poder para localizar a fronteira.
- **Os 5 valores de k saem das mesmas amostras**, porque o deslocamento é aditivo
  (x₂ + k·erro-padrão) → curvas de poder pareadas e 5× menos geração.
- **Qualquer α sai depois**, na análise.

### 4.2 Reaproveitamento nos testes de reamostragem

Dois dos três testes de reamostragem têm distribuição nula **invariante ao
deslocamento de locação**, e isso precisa estar explícito porque corta o custo da
grade quase pela metade:

- **Bootstrap de Manly** reamostra os resíduos agrupados. Somar uma constante ao
  grupo 2 não altera resíduo nenhum → a distribuição nula é idêntica para os 5
  valores de k. Calcula-se uma vez, reusa-se cinco.
- **Bootstrap-t de Yuen** reamostra dentro dos grupos centrados → mesma propriedade.
- **Permutação** embaralha rótulos dos dados deslocados → a distribuição nula
  **muda** com k. Aqui não há reaproveitamento; é o teste mais caro da grade.

### 4.3 Sementes

Cada bloco recebe sua semente por `numpy.random.SeedSequence.spawn`, indexada pelo
**identificador do bloco**, nunca pela ordem de execução. Consequências:

- o resultado não depende de quantos processos o servidor usa;
- um bloco reexecutado isoladamente reproduz byte a byte;
- a retomada após queda não corrompe nada.

### 4.4 Esquema de saída

Um Parquet por bloco em `resultados/`, contendo a matriz de p-valores em `float32`:

```
bloco_<hash>.parquet
  rep | k | t_clas | t_satt | t_min | manly | perm | yuen | yuen_boot | wmw | bm
  ----+---+--------+--------+-------+-------+------+------+-----------+-----+----
    0 | 0 | 0.0431 | 0.0448 | 0.061 | 0.052 | 0.047| 0.055|   0.051   |0.049|0.050
```

mais um cabeçalho de metadados: identificador do bloco, parâmetros da população,
os quatro momentos teóricos, n₁, n₂, número de repetições, B, semente, versão do
pacote e SHA do commit.

As tabelas-resumo são **derivação barata** disso. Três ganhos que justificam a
escolha: qualquer α sai sem re-rodar (5%, 1%, ou a curva de α inteira); as
comparações entre testes ficam pareadas; e um erro de análise custa minutos, não
semanas de CPU. Custo em disco: da ordem de 1-3 GB, irrelevante.

O executor **pula blocos cujo Parquet já existe**. É isso que dá retomada num
servidor sem fila: se o `nohup` morreu, roda de novo e continua de onde parou.

---

## 5. Os nove testes

| # | Teste | Estatística / graus de liberdade | Implementação |
|---|---|---|---|
| 1 | t clássico | variância agrupada, ν=n₁+n₂−2 | fechada |
| 2 | t Welch–Satterthwaite | variâncias separadas, ν de Satterthwaite | fechada |
| 3 | t com gl mínimo | variâncias separadas, ν=min(n₁−1, n₂−1) | fechada |
| 4 | Bootstrap de Manly | resíduos agrupados, B=2000 | reamostragem |
| 5 | Permutação | rótulos permutados, B=2000 | reamostragem |
| 6 | Yuen | médias aparadas 20%, variância winsorizada | fechada |
| 7 | Bootstrap-t de Yuen | percentil-t sobre a estatística de Yuen | reamostragem |
| 8 | Wilcoxon–Mann–Whitney | postos, aproximação normal com correção de empates | fechada |
| 9 | Brunner–Munzel | Behrens–Fisher não-paramétrico | fechada |

Todos bilaterais. Todos devolvem p-valor, nunca decisão — a decisão é da análise.

### 5.1 Por que WMW e Brunner–Munzel entram, e por que isso é legítimo

Eles não testam H₀: μ₁=μ₂; testam igualdade distribucional e P(X<Y)=½. No nosso
desenho isso não é um defeito, e é de propósito: **sob H₀ as duas populações são
idênticas**, e a alternativa é **deslocamento puro de locação**. Nessa família os
três nulos coincidem e as alternativas são as mesmas, então a comparação é
legítima. Essa restrição é uma decisão de desenho declarada no artigo, não um
acidente — e o artigo discutirá explicitamente que fora dessa família a comparação
deixaria de valer.

### 5.2 Validação de cada teste (pytest, antes de qualquer otimização)

- **Referência externa em dados fixos:** `scipy` para os testes 1, 2, 6, 8, 9.
- **Uniformidade do p-valor sob H₀ normal** por Kolmogorov–Smirnov, para os testes
  de nível exato ou assintoticamente exato.
- **Invariância a locação e escala** para os nove.
- **Convergência dos testes de reamostragem** ao p-valor analítico sob normalidade
  quando B cresce.
- **Igualdade numérica entre a versão ingênua com laço e a versão vetorizada** —
  o teste que sustenta o objetivo 2.
- **Invariância de reflexão:** trocar o sinal da assimetria da população não altera
  a taxa de rejeição bilateral. É o teste que autoriza cortar a grade em γ₁ ≥ 0
  (Seção 6.2).

---

## 6. Fleishman, a grade e a fronteira

### 6.1 O sistema de potência

X = a + bZ + cZ² + dZ³, com Z ∼ N(0,1) e a = −c. Para cada par alvo (γ₁, γ₂)
resolve-se (b, c, d) por Newton–Raphson sobre o sistema de momentos, sob variância
unitária, e depois reescala-se para μ=100, σ=10.

A região viável é **mapeada numericamente** pela convergência do solver, tendo
γ₂ ≥ γ₁² − 2 como limite teórico externo. Fleishman não cobre a região inteira
acima desse limite; a fronteira de viabilidade do solver é um resultado do próprio
trabalho e entra como figura.

### 6.2 A grade

- γ₁ de 0 a 3, passo 0,25 → 13 valores.
- γ₂ do limite inferior viável até 20, passo 0,5, truncado ao que o solver aceita.
- Apenas γ₁ ≥ 0. Para testes bilaterais com populações idênticas sob H₀ e
  alternativa de deslocamento de locação, inverter o sinal da assimetria é uma
  reflexão e não altera nem o erro tipo I nem o poder. Isso corta a grade pela
  metade e vira o teste numérico de verificação da Seção 5.2.
- Combinações amostrais: as mesmas 6 da reprodução (Seção 7.1).

Ordem de grandeza: ≈450 populações × 6 combinações ≈ 2.700 blocos.

### 6.3 Repetições e B

| | repetições Monte Carlo | B |
|---|---|---|
| Reprodução | 2.000 (fidelidade ao artigo) | 2.000 |
| Grade | 10.000 | 2.000 |

10.000 na grade porque estimar uma **curva de nível** exige mais precisão que
estimar um ponto: o erro-padrão da taxa perto de 5% cai de 0,49 para 0,22 ponto
percentual, e é esse ruído que se propaga para a posição da fronteira.

### 6.4 Orçamento computacional e o portão de calibração

Antes de lançar a grade completa, mede-se o custo real de três blocos
representativos — (5,5), (5,60) e (60,60) — e extrapola-se. O número é reportado e
aprovado antes da execução longa. Se o orçamento estourar, a ordem de corte já
está decidida: primeiro reduzir B na grade de 2.000 para 999; depois reduzir as
combinações amostrais da grade de 6 para 3, mantendo (5,5), (5,60) e (60,60);
**nunca** reduzir as 10.000 repetições, que são o que sustenta a fronteira.

### 6.5 O metamodelo e a fronteira

Para cada teste × (n₁,n₂) × α: GLM binomial (ligação probit) com base de splines em
produto tensorial sobre (γ₁, γ₂), via `statsmodels` — sem dependência frágil a mais.
O número de rejeições em 10.000 repetições é a resposta binomial.

A **fronteira de robustez** é a curva de nível onde a taxa ajustada cruza o limite
liberal de Bradley, α_efetivo ∈ [0,5α; 1,5α]. Com α=5% isso dá [2,5%; 7,5%]; com
α=1%, [0,5%; 1,5%]. Banda de confiança da curva por bootstrap paramétrico dos
coeficientes do GLM.

Registra-se, para cada teste, **qual das duas bordas** é cruzada: os testes t
tendem a ser liberais com assimetria e conservadores com caudas pesadas, e uma
fronteira de liberalidade não significa a mesma coisa que uma de conservadorismo
para quem vai usar o teste.

### 6.6 Validação fora da amostra, em dois níveis

1. **Pontos da grade retidos** — 20% sorteados, nunca usados no ajuste.
2. **Distribuições fora da família de Fleishman**, que é o que de fato convence:
   as 4 do artigo, mais t de Student com 5 graus de liberdade, gama e beta. O
   metamodelo prevê robusto/não-robusto a partir **só** de (γ₁, γ₂); a simulação
   direta diz se acertou. Reporta-se acurácia, e cada erro é discutido
   individualmente — um erro sistemático numa família revelaria que (γ₁, γ₂) não
   basta, o que é uma conclusão publicável por si.

O produto final é essa regra de decisão, com a tabela de leitura por (n₁, n₂, α).

---

## 7. A reprodução fiel, e os quatro achados

### 7.1 Protocolo

Idêntico ao artigo: μ=100, 2.000 repetições, B=2.000, α ∈ {5%, 1%}, k ∈ {0,1,2,3,4}
erros-padrão (com o erro-padrão do contraste, √(σ²/n₁ + σ²/n₂), como no artigo),
4 distribuições, e as **6** combinações amostrais da união:

(5,5), (5,20), (5,60), (10,10), (20,20), (60,60)

Saída no formato exato das Tabelas 1 e 2 e das Figuras 1 e 2 (que usam n₁=5, n₂=60),
com uma coluna adicional de discrepância contra os valores publicados. O
julgamento de concordância usa o intervalo de confiança de 99% de
Leemis & Trivedi (1996) para proporções, que o artigo reporta como
[3,82%; 6,39%] para 5% e [0,52%; 1,73%] para 1% — reproduzir esses dois intervalos
é, ele próprio, um teste do módulo `analise`.

### 7.2 Achado 1 — as combinações amostrais não fecham

O texto do artigo afirma "foram simuladas 6 combinações de tamanhos amostrais ...
totalizando 24 situações", mas a lista que o antecede traz **cinco**: (5,5), (5,20),
(5,60), (20,20), (60,60). A Tabela 1 publicada traz também cinco, porém um conjunto
**diferente**: (5,20), (5,5), (10,10), (20,20), (60,60) — entra (10,10), sai (5,60).
A união dos dois conjuntos tem exatamente seis elementos, o que sugere que o
experimento rodou seis e que a tabela perdeu uma linha na diagramação. Rodamos as
seis e reportamos a discrepância.

### 7.3 Achado 2 — o CV=10% é inerte

Este é o achado central, e é mais forte do que "o CV só fixa escala".

**Os nove testes são equivariantes a locação e escala, e k está definido em
unidades de erro-padrão. Logo a taxa de erro tipo I e o poder não dependem de
escala alguma: dependem apenas da forma (γ₁, γ₂) e de (n₁, n₂, k, α).**

O CV=10% do artigo não altera um único resultado publicado. Isso é verificável
numericamente e vira um teste do pacote. Três consequências:

1. **É a ponte lógica entre o objetivo 1 e o objetivo 3.** Trocar "distribuições
   nomeadas com CV" por "uma grade em (γ₁, γ₂)" deixa de ser escolha estética e
   passa a ser *a* parametrização correta do problema. As distribuições nomeadas
   são amostras arbitrárias do espaço que de fato governa o fenômeno.
2. A exponencial com α=1/10, que o artigo usa, tem assimetria 2 e curtose em excesso
   6 — **fixas**, independentes do CV. O CV nunca controlou o grau de não
   normalidade, em nenhuma das distribuições.
3. A Weibull com β=2 aparentemente nunca foi reescalada para CV=10% (σ_ε ≈ 0,46
   contra μ=100). Pela invariância isso não invalida resultado nenhum — mais uma
   confirmação do ponto 1.

### 7.4 Achado 3 — a lognormal é subdeterminada, e colapsa para um parâmetro

O artigo diz ter fixado os dois parâmetros da lognormal "de acordo com o CV": uma
equação, duas incógnitas. Pela invariância do Achado 2, a ambiguidade colapsa para
**um único parâmetro desconhecido**, a forma β (o desvio-padrão na escala log).

A pista é forte. Com o β que o CV=10% literalmente exigiria (β ≈ 0,0998, assimetria
≈ 0,30), a lognormal é quase normal e daria erro tipo I próximo de 5%. O artigo
publicou **0,85%** em (5,5) e **1,70%** na coluna t(Glmin) em (5,20) — taxas que
pedem β da ordem de 1, isto é, assimetria ≈ 6,2 e curtose em excesso ≈ 111.
Praticamente o extremo oposto do plano.

**Procedimento:** varredura em β, minimizando a discrepância contra as tabelas
publicadas simultaneamente nas 5 combinações × 2 α × 3 testes. O β estimado, e a
qualidade do ajuste, entram no artigo.

### 7.5 Achado 4 — a coluna t(Glmin) não se comporta como gl mínimo

Com n₁=n₂=5, ν=min(n₁−1, n₂−1) = 4 dá t crítico 2,776 contra ν≈8 de Satterthwaite
(2,306); a taxa de erro tipo I deveria **cair** para perto de 2,5%. A Tabela 1
publicada traz **4,90% contra 4,90%**, e o mesmo empate exato se repete em (10,10),
(20,20) e (60,60) — e some em (5,20), onde as colunas divergem (5,25% contra 4,80%).

Esse padrão é a assinatura do **t clássico agrupado**: para n₁=n₂ e variâncias
amostrais parecidas, o ν de Satterthwaite tende a n₁+n₂−2 e a estatística de Welch
é algebricamente idêntica à agrupada, de modo que as duas colunas coincidem; para
n₁≠n₂ elas se separam. Há ainda evidência textual: ao descrever os testes, o artigo
escreve "as aproximações de Satterthwaite (1946) **ou t de Student 'clássico'**",
conflacionando os dois.

**Hipótese:** a coluna rotulada t(Glmin) é o t agrupado, não o de gl mínimo.
Implementando os dois e confrontando com as tabelas publicadas, isso se resolve
empiricamente. É por isso que incluir o t clássico no rol de nove era necessário.

---

## 8. Infraestrutura, colaboração e execução

### 8.1 Repositório

`bonijoao/robustez-dois-grupos`, público desde o início (facilita citar o
repositório no artigo como material de reprodutibilidade), `uaipedro` como
colaborador com permissão de escrita. Fluxo por branch + pull request. Autoria
exclusivamente humana em todos os artefatos.

```
docs/superpowers/specs/   esta spec e as seguintes
referencias/              PDFs + README.md (chave bibtex, citacao, DOI, status)
src/robustez2m/           o pacote
tests/                    pytest
scripts/servidor/         README de operacao: rsync, tmux, nohup, retomada
resultados/               gitignored; parquet por bloco, sincronizado do servidor
artigo/artigo.qmd         portugues, Quarto -> PDF
```

### 8.2 Ambiente

`uv` com lockfile — um binário só, instala rápido no servidor e trava as versões,
que é requisito de reprodutibilidade para um artigo de simulação.

### 8.3 Execução remota

O executor é agnóstico ao servidor:

```
python -m robustez2m.cli reproducao --processos N
python -m robustez2m.cli grade --processos N
```

Paralelismo por processos, checkpoint por bloco, retomada por simples reexecução.
Nenhuma fila de jobs: `tmux` + `nohup`, `rsync` para levar código e trazer
`resultados/`. O `scripts/servidor/README.md` documenta a operação passo a passo,
porque quem vai operar é humano e possivelmente não é quem escreveu.

---

## 9. Não-objetivos

Deliberados. Cada um dobraria o desenho, e cada um vai para a seção de trabalhos
futuros do artigo:

- **Heterocedasticidade.** É justamente o objeto do artigo-irmão de Silva & Ferreira
  (2002) em *Ciência e Agrotecnologia*; misturar os dois desenhos confunde as duas
  contribuições.
- **Distribuições diferentes entre os dois grupos.** Quebraria a coincidência dos
  nulos que legitima incluir WMW e Brunner–Munzel (Seção 5.1).
- **Testes unilaterais.** Quebrariam a simetria de reflexão que corta a grade.
- **Mais de dois grupos.**

---

## 10. Riscos conhecidos

| Risco | Mitigação |
|---|---|
| A lognormal do artigo (γ₁≈6,2, γ₂≈111) fica muito fora da grade (γ₁≤3, γ₂≤20) | Reportar como achado — o artigo usou um caso extremíssimo. Na validação fora da amostra ela entra como ponto de extrapolação, rotulado como tal, e não conta na acurácia dentro do domínio. |
| A engenharia reversa do β da lognormal pode não convergir para um valor único | Reportar a curva de discrepância em função de β em vez de um ponto. A forma da curva já responde se o artigo usou β grande ou pequeno, que é o que importa. |
| O teste de permutação domina o custo da grade (não reaproveita entre os k) | Medido no portão de calibração da Seção 6.4; se necessário, B menor só para ele, documentado. |
| A região viável de Fleishman pode ser mais estreita que a grade proposta | O mapeamento numérico da viabilidade vem **antes** da simulação; a grade é definida sobre o que o solver aceita, e o que ficou de fora é figura no artigo. |
| O metamodelo pode não caber em (γ₁, γ₂) — momentos de ordem 5+ importando | É um resultado, não uma falha: a validação fora da amostra detecta, e a conclusão "dois momentos não bastam" é publicável. |

---

## 11. Sequência de implementação

Ordem de dependência, para o plano detalhado:

1. `geradores.py` + as 4 distribuições do artigo + testes de momentos
2. `testes.py`, um teste por vez, ingênuo e vetorizado, com validação contra `scipy`
3. `analise.py` — taxas, Leemis–Trivedi, Bradley; reproduzir os ICs publicados
4. `motor.py` + `cenarios.reproducao_artigo()` → **Tabelas 1 e 2 reproduzidas**
5. Engenharia reversa da lognormal e resolução dos Achados 4 e 3
6. `fleishman.py` + mapa da região viável → **figura de abertura do artigo**
7. `execucao.py` — paralelismo, checkpoint, retomada; portão de calibração
8. Grade completa no servidor
9. `fronteira.py` — metamodelo, curvas de nível, validação fora da amostra
10. `artigo/artigo.qmd`
