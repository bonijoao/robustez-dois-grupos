# Achado 4: a quem pertencem as colunas t(Satt) e t(Glmin)

Cada coluna publicada (Tabelas 1 e 2 reunidas, sem lognormal, pois o beta ainda é desconhecido) é confrontada com os três testes simulados. "Dentro do IC" = taxa simulada no IC de 99% de Clopper-Pearson do valor publicado (2.000 repetições). RMSE e viés são de simulado menos publicado, em pontos percentuais.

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

Células descartadas: (n1=5, n2=5, k=4, normal, 1%). O valor publicado destoa em mais de 10 p.p. do poder teórico exato do t agrupado (normal, k > 0), o que indica erro de impressão no artigo; uma única célula assim domina o RMSE da tabela completa.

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

- **t(Satt)**: no conjunto todo, o melhor candidato é `t_clas` (55/65 dentro do IC, RMSE 1.88 p.p. sem a célula incoerente). Com n1 = n2: t agrupado 44/47 (RMSE 1.01 p.p.), Welch 42/47 (RMSE 1.24 p.p.), gl mínimo 22/47 (RMSE 6.03 p.p.). Com n1 ≠ n2: t agrupado 11/18 (RMSE 3.18 p.p.), Welch 8/18 (RMSE 8.93 p.p.), gl mínimo 0/18 (RMSE 17.17 p.p.).
- **t(Glmin)**: no conjunto todo, o melhor candidato é `t_clas` (55/65 dentro do IC, RMSE 1.63 p.p. sem a célula incoerente). Com n1 = n2: t agrupado 43/47 (RMSE 1.09 p.p.), Welch 43/47 (RMSE 1.18 p.p.), gl mínimo 23/47 (RMSE 5.93 p.p.). Com n1 ≠ n2: t agrupado 12/18 (RMSE 2.55 p.p.), Welch 5/18 (RMSE 9.14 p.p.), gl mínimo 0/18 (RMSE 16.89 p.p.).

Com n1 = n2 as estatísticas do t agrupado e do t de Welch coincidem, e os dois candidatos ficam praticamente empatados; o que separa as hipóteses é o caso n1 ≠ n2, onde as duas colunas publicadas se aproximam do t agrupado e se afastam do t de Welch simulado (ver tabela). O candidato de gl mínimo não explica nenhuma das duas colunas em nenhum subconjunto.

Observação da Tabela 2 (n1 = n2, k = 1, 12 células sem lognormal): o artigo traz t(Glmin) menor que t(Satt) em 10 delas (igual em 2), com diferença média de -0.13 p.p. No simulado, t agrupado menos Welch é +0.85 p.p. em média e t de gl mínimo menos Welch é -2.37 p.p. (-3.52 p.p. em (5,5)). Logo o sinal da diferença publicada (Glmin < Satt) contradiz a hipótese de que t(Glmin) seja o t agrupado, mas a magnitude é bem menor que a do t de gl mínimo; as taxas publicadas de t(Glmin) e t(Satt) em n1 = n2 estão, quase sempre, dentro do IC de ambos os candidatos, de modo que a diferença de décimos de ponto percentual é indistinguível de ruído de Monte Carlo (EP ≈ 0,5 p.p. a 5%) e não decide a questão.

Veredito sobre a hipótese da especificação (coluna t(Glmin) = t agrupado): apoiada só em parte e sem especificidade. Em n1 ≠ n2 o t agrupado é o melhor candidato para t(Glmin), mas também o é para t(Satt); portanto os dados não distinguem as duas colunas publicadas entre si (ambas se comportam como o t agrupado em n1 ≠ n2, e a de Welch simulada fica abaixo do publicado). Em n1 = n2 nenhum candidato regular se separa dos demais, e o sinal Glmin < Satt da Tabela 2 vai contra o t agrupado. A hipótese não pode ser tomada como confirmada.
