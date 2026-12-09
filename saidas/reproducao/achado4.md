# Achado 4: a quem pertencem as colunas t(Satt) e t(Glmin)

Cada coluna publicada (Tabelas 1 e 2 reunidas) é confrontada com os três testes simulados. A lognormal fica fora desta identificação porque o β dela é ajustado sob um mapeamento de colunas (Achado 3); incluí-la tornaria a identificação circular. "Dentro do IC" = taxa simulada no IC de 99% de Clopper-Pearson do valor publicado (2.000 repetições). RMSE e viés são de simulado menos publicado, em pontos percentuais (nas tabelas, números com ponto decimal).

Linha de base: o critério confronta o valor simulado apenas com o IC de 99% do valor publicado. Mesmo com taxas verdadeiras idênticas, a diferença entre duas estimativas independentes tem desvio √2 vezes o de uma, e só cerca de 93,1% das células cairia dentro do IC (|Z| < 2,576/√2). Uma concordância de 93% é, portanto, o esperado de uma reprodução exata, não 100%. Ao ler as contagens x/N abaixo, compare-as com essa fração, não com N.

## Todas as células publicadas

| Subconjunto | Coluna publicada | Candidato | Células | Dentro do IC | RMSE (p.p.) | Viés (p.p.) |
|---|---|---|---|---|---|---|
| todas | t(Satt) | t agrupado (t_clas) | 66 | 55 | 7.24 | +0.97 |
| todas | t(Satt) | Welch/Satterthwaite (t_satt) | 66 | 50 | 7.98 | -0.51 |
| todas | t(Satt) | t com gl mínimo (t_min) | 66 | 22 | 10.72 | -4.63 |
| todas | t(Glmin) | t agrupado (t_clas) | 66 | 55 | 7.21 | +1.30 |
| todas | t(Glmin) | Welch/Satterthwaite (t_satt) | 66 | 48 | 8.07 | -0.18 |
| todas | t(Glmin) | t com gl mínimo (t_min) | 66 | 23 | 10.57 | -4.30 |
| n1=n2 | t(Satt) | t agrupado (t_clas) | 48 | 44 | 8.26 | +1.43 |
| n1=n2 | t(Satt) | Welch/Satterthwaite (t_satt) | 48 | 42 | 7.60 | +0.64 |
| n1=n2 | t(Satt) | t com gl mínimo (t_min) | 48 | 22 | 6.89 | -2.30 |
| n1=n2 | t(Glmin) | t agrupado (t_clas) | 48 | 43 | 8.31 | +1.54 |
| n1=n2 | t(Glmin) | Welch/Satterthwaite (t_satt) | 48 | 43 | 7.62 | +0.75 |
| n1=n2 | t(Glmin) | t com gl mínimo (t_min) | 48 | 23 | 6.83 | -2.19 |
| n1≠n2 | t(Satt) | t agrupado (t_clas) | 18 | 11 | 3.18 | -0.26 |
| n1≠n2 | t(Satt) | Welch/Satterthwaite (t_satt) | 18 | 8 | 8.93 | -3.59 |
| n1≠n2 | t(Satt) | t com gl mínimo (t_min) | 18 | 0 | 17.17 | -10.87 |
| n1≠n2 | t(Glmin) | t agrupado (t_clas) | 18 | 12 | 2.55 | +0.67 |
| n1≠n2 | t(Glmin) | Welch/Satterthwaite (t_satt) | 18 | 5 | 9.14 | -2.66 |
| n1≠n2 | t(Glmin) | t com gl mínimo (t_min) | 18 | 0 | 16.89 | -9.94 |

## Sem as células incoerentes com a teoria

Células descartadas: (n1=5, n2=5, k=4, normal, 1%). O valor publicado destoa em mais de 10 p.p. do poder teórico exato do t agrupado (normal, k > 0), o que sugere erro de impressão no artigo. Nestes dados o RMSE do melhor candidato cai de 7,21 para 1,63 p.p. ao descartá-las.

| Subconjunto | Coluna publicada | Candidato | Células | Dentro do IC | RMSE (p.p.) | Viés (p.p.) |
|---|---|---|---|---|---|---|
| todas | t(Satt) | t agrupado (t_clas) | 65 | 55 | 1.88 | +0.11 |
| todas | t(Satt) | Welch/Satterthwaite (t_satt) | 65 | 50 | 4.81 | -1.32 |
| todas | t(Satt) | t com gl mínimo (t_min) | 65 | 22 | 10.39 | -5.07 |
| todas | t(Glmin) | t agrupado (t_clas) | 65 | 55 | 1.63 | +0.45 |
| todas | t(Glmin) | Welch/Satterthwaite (t_satt) | 65 | 48 | 4.91 | -0.99 |
| todas | t(Glmin) | t com gl mínimo (t_min) | 65 | 23 | 10.22 | -4.74 |
| n1=n2 | t(Satt) | t agrupado (t_clas) | 47 | 44 | 1.01 | +0.26 |
| n1=n2 | t(Satt) | Welch/Satterthwaite (t_satt) | 47 | 42 | 1.24 | -0.45 |
| n1=n2 | t(Satt) | t com gl mínimo (t_min) | 47 | 22 | 6.03 | -2.85 |
| n1=n2 | t(Glmin) | t agrupado (t_clas) | 47 | 43 | 1.09 | +0.36 |
| n1=n2 | t(Glmin) | Welch/Satterthwaite (t_satt) | 47 | 43 | 1.18 | -0.35 |
| n1=n2 | t(Glmin) | t com gl mínimo (t_min) | 47 | 23 | 5.93 | -2.75 |
| n1≠n2 | t(Satt) | t agrupado (t_clas) | 18 | 11 | 3.18 | -0.26 |
| n1≠n2 | t(Satt) | Welch/Satterthwaite (t_satt) | 18 | 8 | 8.93 | -3.59 |
| n1≠n2 | t(Satt) | t com gl mínimo (t_min) | 18 | 0 | 17.17 | -10.87 |
| n1≠n2 | t(Glmin) | t agrupado (t_clas) | 18 | 12 | 2.55 | +0.67 |
| n1≠n2 | t(Glmin) | Welch/Satterthwaite (t_satt) | 18 | 5 | 9.14 | -2.66 |
| n1≠n2 | t(Glmin) | t com gl mínimo (t_min) | 18 | 0 | 16.89 | -9.94 |

## Conclusão

- **t(Satt)**: no conjunto todo, o melhor candidato é `t_clas` (55/65 dentro do IC, RMSE 1,88 p.p. sem a célula incoerente). Com n1 = n2: t agrupado 44/47 (RMSE 1,01 p.p.), Welch 42/47 (RMSE 1,24 p.p.), gl mínimo 22/47 (RMSE 6,03 p.p.). Com n1 ≠ n2: t agrupado 11/18 (RMSE 3,18 p.p.), Welch 8/18 (RMSE 8,93 p.p.), gl mínimo 0/18 (RMSE 17,17 p.p.).
- **t(Glmin)**: no conjunto todo, o melhor candidato é `t_clas` (55/65 dentro do IC, RMSE 1,63 p.p. sem a célula incoerente). Com n1 = n2: t agrupado 43/47 (RMSE 1,09 p.p.), Welch 43/47 (RMSE 1,18 p.p.), gl mínimo 23/47 (RMSE 5,93 p.p.). Com n1 ≠ n2: t agrupado 12/18 (RMSE 2,55 p.p.), Welch 5/18 (RMSE 9,14 p.p.), gl mínimo 0/18 (RMSE 16,89 p.p.).

Com n1 = n2 as estatísticas do t agrupado e do t de Welch coincidem; nestes dados os dois candidatos ficam com 43/47 e 43/47 células dentro do IC para t(Glmin), de modo que a separação vem do caso n1 ≠ n2. No t de gl mínimo, 0/18 e 0/18 células n1 ≠ n2 dentro do IC (t(Satt) e t(Glmin)).

### Sinal t(Glmin) - t(Satt) com n1 = n2

Fato determinístico: com n1 = n2 as estatísticas do t agrupado e de Welch são idênticas e ν_agrupado ≥ ν_Satt; nas mesmas amostras, o t agrupado rejeita ao menos tanto quanto Welch. A simulação confirma: t agrupado ≥ Welch em 48 de 48 células com n1 = n2 (média +0,79 p.p.); o t de gl mínimo ≤ Welch em 48 de 48 (média -2,94 p.p.).

No artigo (n1 = n2, k ∈ {0, 1, 4}, sem lognormal, 48 células), t(Glmin) < t(Satt) em 30, t(Glmin) > t(Satt) em 0 e iguais em 18; diferença média -0,11 p.p.; teste do sinal bilateral (binomial, p = 0,5 para cada sinal, empates descartados): p = 1,9e-09.

Se o artigo calculou as duas colunas nas mesmas amostras, esse padrão de sinais é incompatível com o par (t(Satt) = Welch, t(Glmin) = t agrupado). Ele combina melhor com uma coluna de teste que rejeita no máximo tanto quanto Welch com n1 = n2, como o t de gl mínimo; porém esse candidato falha nos níveis (23/65 células dentro do IC para t(Glmin)). Nestes dados, nenhum pareamento de candidatos explica ao mesmo tempo os níveis e o padrão de sinais: fica como ponto em aberto do Achado 4.

### Evidência da lognormal (fora da identificação)

As 10 células lognormais por coluna da Tabela 1 (β = 1,56), excluídas acima, dão t(Satt): t agrupado 8/10 (SSE 3,8), Welch 10/10 (SSE 1,3), gl mínimo 6/10 (SSE 34,8); t(Glmin): t agrupado 6/10 (SSE 28,0), Welch 7/10 (SSE 23,3), gl mínimo 7/10 (SSE 0,8). Somando as duas colunas, o pareamento nominal (t(Satt) = Welch, t(Glmin) = gl mínimo) soma 17/20 células e SSE 2,1; o pareamento agrupado (ambas = t agrupado) soma 14/20 e SSE 31,8. A lognormal favorece o pareamento nominal (menor SSE). Ressalva: o β foi ajustado sob o mapeamento nominal, o que o favorece de partida; a comparação é feita em blocos de Monte Carlo diferentes dos da varredura.

Veredito sobre a hipótese da especificação (coluna t(Glmin) = t agrupado): apoiada só em parte e sem especificidade. Em n1 ≠ n2 o t agrupado é o melhor candidato para t(Glmin), mas também para t(Satt); os níveis não distinguem as duas colunas publicadas entre si. O padrão de sinais com n1 = n2 vai contra o t agrupado em t(Glmin) quando t(Satt) é Welch. A hipótese não pode ser tomada como confirmada.
