# Achado 3: beta da lognormal por engenharia reversa

Por invariância de posição e escala, só o parâmetro de forma β (desvio-padrão na escala log) importa; o artigo não o informa. Variamos β em 0,10 a 2,00 (39 valores), com k = 0, R = B = 2000, nas cinco combinações da Tabela 1, e comparamos as 30 células lognormais (5 combinações x 2 níveis x 3 colunas). SSE = soma dos quadrados das discrepâncias simulado menos publicado, em p.p.^2. A estimativa de β depende do mapeamento colunas publicadas -> testes simulados; o primário é o nominal (o mesmo usado nas comparações de `tabela1.csv`), e o alternativo é a hipótese de t(Satt) e t(Glmin) = t agrupado.

| Mapeamento | Colunas publicadas -> teste simulado | β* | SSE mínimo | Piso de ruído E[SSE] | Dentro do IC em β* | γ1 | γ2 | β com SSE ≤ 1,5 x mínimo |
|---|---|---|---|---|---|---|---|---|
| primario | t_satt -> t_satt; t_glmin -> t_min; t_boot -> manly | 1,65 | 7,6 | 4,5 | 24/30 | 64,93 | 61375,14 | 1,30 a 1,90 |
| alternativo | t_satt -> t_clas; t_glmin -> t_clas; t_boot -> manly | 1,55 | 30,2 | 4,8 | 23/30 | 41,37 | 17972,56 | 1,25 a 2,00 |

O piso de ruído é o valor esperado do SSE se as taxas verdadeiras do artigo e da simulação fossem idênticas: soma, nas células, das variâncias binomiais do simulado e do publicado (2.000 repetições cada), com a taxa de cada célula estimada pela média entre simulado e publicado em β*. Um SSE mínimo próximo do piso significa que o mapeamento reproduz as células até o ruído de Monte Carlo. SSE mínimo: primario 7,6 contra piso 4,5; alternativo 30,2 contra piso 4,8.

Linha de base: o critério confronta o valor simulado apenas com o IC de 99% do valor publicado. Mesmo com taxas verdadeiras idênticas, a diferença entre duas estimativas independentes tem desvio √2 vezes o de uma, e só cerca de 93,1% das células cairia dentro do IC (|Z| < 2,576/√2), ou seja, cerca de 27,9 de 30 células. Uma concordância de 93% é, portanto, o esperado de uma reprodução exata, não 100%. As contagens `Dentro do IC` acima devem ser lidas contra essa fração.

- A curva de SSE do mapeamento primario não é monótona: 17 subidas e 21 descidas entre valores vizinhos da grade; em β = 2,00, o SSE é 14,1, contra o mínimo de 7,6.
- Em β = 1,65 (β* do mapeamento primario), o mapeamento alternativo dá SSE 32,4 e 22/30 células dentro do IC, contra 7,6 e 24/30 do primario.
- **primario**: β* = 1,65, SSE = 7,6; 10 dos 39 valores da grade ficam com SSE ≤ 1,5 x mínimo, na faixa [1,30; 1,90]. Em β = 0,10 o SSE é 81,1 (7/30 dentro do IC).
- **alternativo**: β* = 1,55, SSE = 30,2; 16 dos 39 valores da grade ficam com SSE ≤ 1,5 x mínimo, na faixa [1,25; 2,00] (limite superior = fim da grade). Em β = 0,10 o SSE é 134,0 (2/30 dentro do IC).

## Contraste com a leitura literal de CV = 10%

Se a lognormal tivesse coeficiente de variação 10% (σ/μ = 0,1), β ≈ 0,0998 e a assimetria seria γ1 = 0,30 (γ2 = 0,16), quase simétrica. A varredura mostra que as taxas de rejeição publicadas pedem uma população bem mais assimétrica, com os γ1 e γ2 de β* na tabela acima.
