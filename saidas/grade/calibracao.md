# Calibração de custo da grade

## Blocos medidos (um processo)

| n1 | n2 | segundos | t_clas | t_satt | t_min | manly | perm | yuen | yuen_boot | wmw | bm |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 5 | 10.2 | 0.0 | 0.0 | 0.0 | 2.0 | 3.8 | 0.0 | 4.2 | 0.1 | 0.1 |
| 5 | 60 | 31.1 | 0.0 | 0.0 | 0.0 | 5.3 | 13.1 | 0.0 | 11.9 | 0.4 | 0.3 |
| 60 | 60 | 56.7 | 0.0 | 0.0 | 0.0 | 13.5 | 25.2 | 0.0 | 16.5 | 0.7 | 0.5 |

## Tempo por teste nos blocos medidos

| teste | segundos | parcela | horas de CPU na grade (extrapolado) |
|---|---|---|---|
| perm | 42.1 | 43.1% | 7.7 |
| yuen_boot | 32.6 | 33.4% | 6.4 |
| manly | 20.8 | 21.3% | 3.7 |
| wmw | 1.2 | 1.2% | 0.2 |
| bm | 0.8 | 0.9% | 0.1 |
| yuen | 0.1 | 0.1% | 0.0 |
| t_clas | 0.1 | 0.1% | 0.0 |
| t_satt | 0.0 | 0.0% | 0.0 |
| t_min | 0.0 | 0.0% | 0.0 |

## Extrapolação

Ajuste segundos = a + b (n1 + n2): a = 5.17, b = 0.423.
Populações: 439 (grade de Fleishman mais 12 da validação), cada uma nas 6 combinações.

| combinação | segundos por bloco |
|---|---|
| (5, 5) | 9.4 |
| (5, 20) | 15.7 |
| (5, 60) | 32.6 |
| (10, 10) | 13.6 |
| (20, 20) | 22.1 |
| (60, 60) | 55.9 |

- Horas de CPU: 18.2
- Horas de parede com 16 processos (escala perfeita): 1.1
- Horas de parede com 16 processos a 70% de eficiência (conservador): 1.6

A escala perfeita é otimista: 16 processos numa CPU de 24 threads compartilhada tendem a escalar abaixo do linear.

## Ordem de corte se o custo for recusado (spec 6.4)

1. B = 999 na grade.
2. Só as combinações (5,5), (5,60) e (60,60).

O número de repetições (10.000) nunca entra no corte. Qualquer corte muda os ids dos blocos, e a calibração deve ser refeita com os novos parâmetros.
