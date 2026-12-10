# Grade de Fleishman e validação externa: saídas

Gerado por `leiame-grade --saida saidas/grade` (módulo `robustez2m.leiame`). Não editar à mão.

- `resumo_grade.parquet`: 230580 linhas, 2562 blocos, 427 pontos (γ₁, γ₂), 9 testes, k = 0 a 4, α = 5% e 1%, R = 10000 por bloco.
- `resumo_validacao.parquet`: 6480 linhas, 72 blocos, 12 populações.
- Colunas: `bloco_id, populacao, dist, g1, g2, n1, n2, k, alfa, teste, n_rej, n_rep, taxa` (`taxa` em %).
- `regiao_viavel.{csv,png}`: região viável do sistema de Fleishman; `calibracao.md`: custo medido antes da execução; `proveniencia.json`: fatos da execução (fonte da seção abaixo).

## Proveniência

- Código: commit `42700c107aa034cf6837d616d9cd330812e94b28` (Calibração de custo da grade, CLI calibrar e scripts de operação no servidor), executado em `pc-novo-lad`.
- Máquina: AMD Ryzen 9 9900X (12 núcleos, 24 threads), 64 GB de RAM; Windows 11 Pro.
- Execução: 16 processos de trabalho, prioridade BelowNormal.
- Software: Python 3.12.10, uv 0.13.13.
- Calibração: 3 blocos; início 2026-12-09 23:24:47, fim 2026-12-09 23:26 (último registro do log) (duração cerca de 1 min 40 s em um processo). Calculados antes pela execução de calibração; a grade os reaproveitou.
- Grade: 2562 blocos; início 2026-12-09 23:27:37, fim 2026-12-10 01:11:42 (duração 1 h 44 min). Total de 2562 blocos na pasta, dos quais 3 vieram da calibração.
- Validação externa: 72 blocos; início 2026-12-10 01:12:22, fim 2026-12-10 01:15:58 (duração 3 min 36 s).
- Fonte dos tempos: início = hora do arquivo `logs/<etapa>.log.pid` (gravado ao lançar); fim = última modificação do Parquet mais recente de `resultados/<etapa>`; horário de Brasília (UTC-3).

## Conferência no ponto normal (γ₁ = γ₂ = 0, k = 0, α = 5%)

Taxa simulada contra o tamanho de referência, com IC de Clopper–Pearson de 99%. Para o t clássico a referência é o nominal (5%). Para a permutação é o maior tamanho atingível pelo teste exato bilateral (m/C(N, n₁) ≤ 5%, com m par), quando C(N, n₁) ≤ 200 mil (discreto), e o nominal nas demais. O WMW assintótico com correção de continuidade é livre de distribuição e conservador em amostras pequenas; sua referência é o tamanho exato, obtido por enumeração de todas as alocações de postos quando há no máximo 200 mil (— nas demais).

### Grade (população de Fleishman com γ₁ = γ₂ = 0)

| (n₁, n₂) | teste | simulado (%) | IC 99% (%) | referência (%) | dentro |
|---|---|---|---|---|---|
| (5, 5) | perm | 4,79 | 4,26 a 5,37 | 4,76 (discreto) | sim |
| (5, 5) | t_clas | 5,15 | 4,60 a 5,75 | 5,00 | sim |
| (5, 5) | wmw | 3,37 | 2,92 a 3,86 | 3,17 (exato) | sim |
| (5, 20) | perm | 4,95 | 4,41 a 5,54 | 5,00 (discreto) | sim |
| (5, 20) | t_clas | 4,89 | 4,35 a 5,47 | 5,00 | sim |
| (5, 20) | wmw | 4,16 | 3,66 a 4,70 | 4,23 (exato) | sim |
| (5, 60) | perm | 5,11 | 4,56 a 5,70 | 5,00 | sim |
| (5, 60) | t_clas | 5,06 | 4,51 a 5,65 | 5,00 | sim |
| (5, 60) | wmw | 4,60 | 4,08 a 5,17 | — | — |
| (10, 10) | perm | 5,11 | 4,56 a 5,70 | 5,00 (discreto) | sim |
| (10, 10) | t_clas | 5,17 | 4,62 a 5,77 | 5,00 | sim |
| (10, 10) | wmw | 4,45 | 3,94 a 5,01 | 4,33 (exato) | sim |
| (20, 20) | perm | 5,07 | 4,52 a 5,66 | 5,00 | sim |
| (20, 20) | t_clas | 5,13 | 4,58 a 5,72 | 5,00 | sim |
| (20, 20) | wmw | 5,07 | 4,52 a 5,66 | — | — |
| (60, 60) | perm | 4,73 | 4,20 a 5,30 | 5,00 | sim |
| (60, 60) | t_clas | 4,76 | 4,23 a 5,34 | 5,00 | sim |
| (60, 60) | wmw | 4,65 | 4,12 a 5,22 | — | — |

### Validação externa (população `Normal()`)

| (n₁, n₂) | teste | simulado (%) | IC 99% (%) | referência (%) | dentro |
|---|---|---|---|---|---|
| (5, 5) | perm | 4,10 | 3,61 a 4,64 | 4,76 (discreto) | não |
| (5, 5) | t_clas | 4,57 | 4,05 a 5,13 | 5,00 | sim |
| (5, 5) | wmw | 2,91 | 2,49 a 3,37 | 3,17 (exato) | sim |
| (5, 20) | perm | 5,05 | 4,50 a 5,64 | 5,00 (discreto) | sim |
| (5, 20) | t_clas | 5,15 | 4,60 a 5,75 | 5,00 | sim |
| (5, 20) | wmw | 4,25 | 3,75 a 4,80 | 4,23 (exato) | sim |
| (5, 60) | perm | 4,74 | 4,21 a 5,31 | 5,00 | sim |
| (5, 60) | t_clas | 4,66 | 4,13 a 5,23 | 5,00 | sim |
| (5, 60) | wmw | 4,26 | 3,76 a 4,81 | — | — |
| (10, 10) | perm | 4,98 | 4,44 a 5,57 | 5,00 (discreto) | sim |
| (10, 10) | t_clas | 4,96 | 4,42 a 5,55 | 5,00 | sim |
| (10, 10) | wmw | 4,09 | 3,60 a 4,63 | 4,33 (exato) | sim |
| (20, 20) | perm | 5,06 | 4,51 a 5,65 | 5,00 | sim |
| (20, 20) | t_clas | 5,06 | 4,51 a 5,65 | 5,00 | sim |
| (20, 20) | wmw | 5,02 | 4,47 a 5,61 | — | — |
| (60, 60) | perm | 4,95 | 4,41 a 5,54 | 5,00 | sim |
| (60, 60) | t_clas | 4,94 | 4,40 a 5,53 | 5,00 | sim |
| (60, 60) | wmw | 4,96 | 4,42 a 5,55 | — | — |

Nota: o p-valor de Monte Carlo (1+#)/(B+1) fica ligeiramente abaixo desse teto. A média da taxa do perm em (5, 5) sobre os 427 pontos da grade é 4,60%.

## Como regenerar

No servidor (ver `scripts/servidor/README.md`): `grade --processos 16 --pasta resultados/grade`, `validacao --processos 16 --pasta resultados/validacao` e, para cada pasta, `resumo --pasta <pasta> --saida saidas/grade/resumo_<nome>.parquet`. Depois, com os resumos e `proveniencia.json` em `saidas/grade`: `leiame-grade --saida saidas/grade`.
