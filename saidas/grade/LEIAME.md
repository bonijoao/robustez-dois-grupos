# Grade de Fleishman e validação externa: saídas

Gerado por script ao fim da execução no servidor. Não editar à mão.

- `resumo_grade.parquet`: 230580 linhas, 2562 blocos, 427 pontos (γ₁, γ₂), 9 testes, k = 0 a 4, α = 5% e 1%, R = 10000 por bloco.
- `resumo_validacao.parquet`: 6480 linhas, 72 blocos, 12 populações.
- Colunas: `bloco_id, populacao, dist, g1, g2, n1, n2, k, alfa, teste, n_rej, n_rep, taxa` (`taxa` em %).
- `regiao_viavel.{csv,png}`: região viável do sistema de Fleishman; `calibracao.md`: custo medido antes da execução.

## Conferência no ponto normal (γ₁ = γ₂ = 0, k = 0, α = 5%)

Taxa simulada contra o tamanho de referência, com IC de Clopper–Pearson de 99%. Para o t clássico e a permutação a referência é o nominal (5%). O WMW assintótico com correção de continuidade é livre de distribuição e conservador em amostras pequenas; sua referência é o tamanho exato, obtido por enumeração de todas as alocações de postos quando há no máximo 200 mil (— nas demais).

| (n₁, n₂) | teste | simulado (%) | IC 99% (%) | referência (%) | dentro |
|---|---|---|---|---|---|
| (5, 5) | perm | 4,79 | 4,26 a 5,37 | 5,00 | sim |
| (5, 5) | t_clas | 5,15 | 4,60 a 5,75 | 5,00 | sim |
| (5, 5) | wmw | 3,37 | 2,92 a 3,86 | 3,17 (exato) | sim |
| (5, 20) | perm | 4,95 | 4,41 a 5,54 | 5,00 | sim |
| (5, 20) | t_clas | 4,89 | 4,35 a 5,47 | 5,00 | sim |
| (5, 20) | wmw | 4,16 | 3,66 a 4,70 | 4,23 (exato) | sim |
| (5, 60) | perm | 5,11 | 4,56 a 5,70 | 5,00 | sim |
| (5, 60) | t_clas | 5,06 | 4,51 a 5,65 | 5,00 | sim |
| (5, 60) | wmw | 4,60 | 4,08 a 5,17 | — | — |
| (10, 10) | perm | 5,11 | 4,56 a 5,70 | 5,00 | sim |
| (10, 10) | t_clas | 5,17 | 4,62 a 5,77 | 5,00 | sim |
| (10, 10) | wmw | 4,45 | 3,94 a 5,01 | 4,33 (exato) | sim |
| (20, 20) | perm | 5,07 | 4,52 a 5,66 | 5,00 | sim |
| (20, 20) | t_clas | 5,13 | 4,58 a 5,72 | 5,00 | sim |
| (20, 20) | wmw | 5,07 | 4,52 a 5,66 | — | — |
| (60, 60) | perm | 4,73 | 4,20 a 5,30 | 5,00 | sim |
| (60, 60) | t_clas | 4,76 | 4,23 a 5,34 | 5,00 | sim |
| (60, 60) | wmw | 4,65 | 4,12 a 5,22 | — | — |

## Como regenerar

No servidor (ver `scripts/servidor/README.md`): `grade --processos 16 --pasta resultados/grade`, `validacao --processos 16 --pasta resultados/validacao` e, para cada pasta, `resumo --pasta <pasta> --saida saidas/grade/resumo_<nome>.parquet`.
