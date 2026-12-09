# Achado 3: beta da lognormal por engenharia reversa (Tabelas 1 e 2)

Por invariância de posição e escala, só o parâmetro de forma β (desvio-padrão na escala log) importa; o artigo não o informa. Variamos β com R = B = 2000 e comparamos as células lognormais publicadas: a Tabela 1 (k = 0; 5 combinações x 2 níveis x 3 colunas = 30 células) e a Tabela 2 (k = 1 e 4; 3 combinações x 2 níveis x 2 k x 3 colunas = 36 células). SSE = soma dos quadrados das discrepâncias simulado menos publicado, em p.p.^2, por tabela e somado (66 células). O poder em k = 1 é muito mais sensível a β do que a taxa de erro tipo I (k = 0), por isso a Tabela 2 entra no ajuste. A grade é de 0,10 a 2,00 (55 valores), refinada com passo 0,01 em torno do mínimo. O mapeamento primário é o nominal; o alternativo é a hipótese de t(Satt) e t(Glmin) = t agrupado.

O piso de ruído é o E[SSE] se as taxas verdadeiras do artigo e da simulação fossem idênticas: soma, nas células, das variâncias binomiais do simulado e do publicado (2.000 repetições cada), com a taxa de cada célula estimada pela média entre ambos em β*. O desvio-padrão desse SSE de ruído (dp) soma, célula a célula, a variância de d^2 com d ~ N(0, v), isto é, 2 v^2, em que v é a variância binomial da diferença. A faixa plana é o conjunto de β da grade com SSE ≤ mínimo + 2 dp.

| Mapeamento | Curva | Células | β* | SSE mínimo | Piso E[SSE] | dp | Faixa SSE ≤ mín + 2 dp | Dentro do IC em β* | γ1 em β* | γ2 em β* |
|---|---|---|---|---|---|---|---|---|---|---|
| primario | Tabela 1 (k = 0) | 30 | 1,56 | 5,6 | 4,5 | 1,7 | 1,30 a 1,69 (14 valores) | 26/30 | 43,21 | 20235,54 |
| primario | Tabela 2 (k = 1 e 4) | 36 | 1,56 | 529,2 | 55,9 | 15,1 | 1,54 a 1,60 (4 valores) | 23/36 | 43,21 | 20235,54 |
| primario | conjunta (Tabelas 1 e 2) | 66 | 1,56 | 534,7 | 60,4 | 15,2 | 1,54 a 1,60 (3 valores) | 49/66 | 43,21 | 20235,54 |
| alternativo | Tabela 1 (k = 0) | 30 | 1,57 | 23,3 | 4,7 | 1,6 | 1,56 a 1,68 (3 valores) | 21/30 | 45,15 | 22804,96 |
| alternativo | Tabela 2 (k = 1 e 4) | 36 | 1,54 | 732,8 | 54,7 | 15,0 | 1,54 a 1,54 (1 valor) | 17/36 | 39,63 | 15977,74 |
| alternativo | conjunta (Tabelas 1 e 2) | 66 | 1,54 | 770,2 | 59,8 | 15,1 | 1,54 a 1,54 (1 valor) | 34/66 | 39,63 | 15977,74 |

- **primario**: β*(Tabela 1) = 1,56 e β*(Tabela 2) = 1,56 (diferença +0,00); as faixas planas se sobrepõem (1,30 a 1,69 contra 1,54 a 1,60). O β* conjunto é 1,56, com faixa 1,54 a 1,60; nele a Tabela 1 tem SSE 5,6 (26/30 dentro do IC) e a Tabela 2 529,2 (23/36).
- **alternativo**: β*(Tabela 1) = 1,57 e β*(Tabela 2) = 1,54 (diferença +0,03); as faixas planas não se sobrepõem (1,56 a 1,68 contra 1,54 a 1,54). O β* conjunto é 1,54, com faixa 1,54 a 1,54; nele a Tabela 1 tem SSE 37,3 (17/30 dentro do IC) e a Tabela 2 732,8 (17/36).

Ajuste do modelo. No β* conjunto o SSE (534,7) é 8,9 vezes o piso de ruído (60,4), ou 31,3 dp acima dele. Na Tabela 2 sozinha, 9,5 vezes (31,4 dp acima); na Tabela 1, 1,2 vezes. Logo a família lognormal(β) não reproduz a Tabela 2 no nível do ruído de Monte Carlo, e a faixa SSE ≤ mínimo + 2 dp mede só o ruído: ela é condicional ao modelo e subestima a incerteza sobre β, não é um intervalo de confiança.

O mínimo conjunto vem quase todo da Tabela 2: 529,2 dos 534,7 (99%). Por isso β*(Tabela 1) = β*(Tabela 2) pouco significa: a curva da Tabela 1 é plana (faixa 1,30 a 1,69) e qualquer β nessa faixa lhe serve, de modo que a Tabela 2 escolhe sozinha.

Sensibilidade do poder em k = 1 e 4 a β: em β = 1,51, Tabela 1 12,4 e Tabela 2 777,7; em β = 1,61, Tabela 1 6,6 e Tabela 2 655,3. A razão SSE da Tabela 2 sobre a da Tabela 1 nesses pontos é 62 e 100.

Os β*, as faixas e as contagens acima (26/30 na Tabela 1 e 23/36 na Tabela 2 em β = 1,56) vêm dos blocos da varredura. A reprodução final usa blocos novos, com outra realização de Monte Carlo (a semente depende do identificador do bloco); suas contagens de concordância para o mesmo β, em `LEIAME.md`, podem diferir das da varredura por ruído de simulação.

- Em β = 1,65 (o valor estimado só pela Tabela 1, mapeamento primário): Tabela 1 SSE 7,6 (24/30), Tabela 2 SSE 993,5 (19/36).

## Contraste com a leitura literal de CV = 10%

Se a lognormal tivesse coeficiente de variação 10% (σ/μ = 0,1), β ≈ 0,0998 e a assimetria seria γ1 = 0,30 (γ2 = 0,16), quase simétrica. As taxas de rejeição publicadas pedem uma população bem mais assimétrica, com os γ1 e γ2 de β* na tabela acima.
