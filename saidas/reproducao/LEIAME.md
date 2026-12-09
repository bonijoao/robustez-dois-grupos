# Reprodução de Silva e Ferreira (2002): saídas

Arquivos:

- `tabela1.csv`, `tabela2.csv`: uma linha por célula publicada, com `publicado`,
  `simulado`, `discrepancia` (simulado menos publicado, em pontos percentuais),
  `ic99_lo`/`ic99_hi` (Clopper-Pearson de 99% do valor publicado, n = 2000),
  `concorda` e, para a normal com k > 0, `teorico` (poder do t agrupado, em %).
- `tabela1.md`, `tabela2.md`: o mesmo no layout do artigo; célula "simulado (publicado)",
  com `*` quando a simulação cai fora do IC de 99% do valor publicado.
- `figura1.png`: n1 = 5, n2 = 60, 5%; um painel por teste, uma curva por distribuição.
- `figura2.png`: mesmas condições; painéis normal e lognormal, uma curva por teste.
  O par (5, 60) não consta nas tabelas publicadas (só nas figuras do artigo), então
  as figuras mostram apenas os resultados simulados.
- `achado3.*`: varredura do β da lognormal. `achado4.*`: a quem pertencem as colunas
  t(Satt) e t(Glmin).

Mapeamento de colunas das tabelas: t(Satt) = Welch/Satterthwaite, t(Glmin) = t com gl mínimo, t(Boot) = Manly (o mapeamento nominal; `achado4.md` examina se ele se sustenta).

## Julgamento de concordância

Linha de base: o critério confronta o valor simulado apenas com o IC de 99% do valor publicado. Mesmo com taxas verdadeiras idênticas, a diferença entre duas estimativas independentes tem desvio √2 vezes o de uma, e só cerca de 93,1% das células cairia dentro do IC (|Z| < 2,576/√2), ou seja, cerca de 245,9 de 264 células. Uma concordância de 93% é, portanto, o esperado de uma reprodução exata, não 100%.

## β da lognormal (Achado 3)

O artigo não informa o β (desvio-padrão na escala log). Ele foi estimado por varredura (`achado3.md`, `achado3.csv`, `achado3.png`) minimizando o SSE contra as 30 células lognormais da Tabela 1: β* = 1,65 (SSE 7,6) no mapeamento primário (nominal) e β* = 1,55 (SSE 30,2) no alternativo (t(Satt) e t(Glmin) = t agrupado). A estimativa e a comparação com as tabelas usam o mesmo mapeamento. O piso de ruído de Monte Carlo e a faixa plana da curva estão em `achado3.md`.

A reprodução usa β = 1,65 (identificador `lognormal(beta=1.65)`; γ1 = 64,93, γ2 = 61375,14).

## Como regenerar

Na raiz do repositório, nesta ordem (a varredura do β precede a reprodução final, que usa o β encontrado):

    uv sync
    uv run python -m robustez2m.cli achado3 --pasta resultados/varredura_lognormal --saida saidas/reproducao --processos 2
    uv run python -m robustez2m.cli reproducao --beta-lognormal 1.65 --pasta resultados/reproducao_final_b165 --processos 2
    uv run python -m robustez2m.cli relatorio-reproducao --pasta resultados/reproducao_final_b165 --saida saidas/reproducao
    uv run python -m robustez2m.cli achado4 --pasta resultados/reproducao_final_b165 --saida saidas/reproducao

R = B = 2000 em todos os passos; `--processos` limita o paralelismo.

## Fluxo de números aleatórios

Cada bloco tem uma semente derivada do seu identificador (não da ordem de execução) e consome o gerador nesta ordem: x1, x2 e, por fim, a distribuição nula do t(Boot) (Manly). Qualquer teste novo com reamostragem deve usar fluxos filhos próprios (`SeedSequence.spawn`), para não deslocar esse consumo e mudar os resultados já publicados aqui.

## Concordância geral (células dentro do IC de 99% do publicado)

| Distribuição | Tabela 1 | Tabela 2 |
|---|---|---|
| normal | 23/30 | 22/36 |
| exponencial | 22/30 | 16/36 |
| lognormal (β = 1,65) | 22/30 | 12/36 |
| weibull | 24/30 | 22/36 |

Normal, k = 0: 23 das 30 células simuladas ficam dentro do IC de 99% do valor publicado (coluna `concorda`). As 7 de fora: t(Glmin), 6: (5,20) a 5% (2,65 contra 4,80), (5,5) a 5% (2,50 contra 4,90), (10,10) a 5% (3,45 contra 5,40), (20,20) a 5% (3,50 contra 5,40), (5,20) a 1% (0,05 contra 0,85), (20,20) a 1% (0,40 contra 1,20); t(Boot), 1: (20,20) a 5% (4,05 contra 5,35). Contra os IC nominais fixos [3,83; 6,39] (5%) e [0,52; 1,73] (1%), são 7 fora: t(Glmin) em (5,20) a 5% (2,65), t(Glmin) em (5,5) a 5% (2,50), t(Glmin) em (10,10) a 5% (3,45), t(Glmin) em (20,20) a 5% (3,50), t(Glmin) em (5,20) a 1% (0,05), t(Glmin) em (5,5) a 1% (0,50), t(Glmin) em (20,20) a 1% (0,40).

Lognormal, Tabela 1: 22 de 30 dentro do IC (t(Satt) 7/10, t(Glmin) 9/10, t(Boot) 6/10). Fora: t(Satt), 3: (10,10) a 5% (0,95 contra 1,60), (5,20) a 1% (2,05 contra 0,90), (10,10) a 1% (0,00 contra 0,10); t(Glmin), 1: (10,10) a 1% (0,00 contra 0,10); t(Boot), 4: (5,20) a 5% (4,95 contra 3,15), (10,10) a 5% (2,15 contra 3,50), (5,20) a 1% (1,00 contra 0,25), (10,10) a 1% (0,10 contra 0,35).

Lognormal, Tabela 2: 12 de 36. Fora: t(Satt), 9: (5,5) a 5% com k = 1 (67,95 contra 61,50), (20,20) a 5% com k = 1 (59,05 contra 47,90), (5,20) a 5% com k = 1 (70,65 contra 64,85), (5,5) a 1% com k = 1 (50,50 contra 42,80), (5,5) a 1% com k = 4 (89,70 contra 87,55), (20,20) a 1% com k = 1 (42,75 contra 32,85), (20,20) a 1% com k = 4 (93,15 contra 91,60), (5,20) a 1% com k = 1 (58,80 contra 51,75), (5,20) a 1% com k = 4 (90,40 contra 87,90); t(Glmin), 7: (5,5) a 5% com k = 1 (64,90 contra 61,15), (20,20) a 5% com k = 1 (58,00 contra 47,50), (5,20) a 5% com k = 1 (64,30 contra 60,55), (20,20) a 1% com k = 1 (40,55 contra 32,15), (20,20) a 1% com k = 4 (93,00 contra 91,35), (5,20) a 1% com k = 1 (43,60 contra 40,50), (5,20) a 1% com k = 4 (87,75 contra 85,65); t(Boot), 8: (5,5) a 5% com k = 1 (74,75 contra 66,35), (20,20) a 5% com k = 1 (63,20 contra 51,65), (5,20) a 5% com k = 4 (95,85 contra 93,95), (5,5) a 1% com k = 1 (61,75 contra 49,00), (5,5) a 1% com k = 4 (94,15 contra 90,75), (20,20) a 1% com k = 1 (51,20 contra 38,20), (20,20) a 1% com k = 4 (95,20 contra 93,65), (5,20) a 1% com k = 1 (45,95 contra 52,60).


## Achado 5: Tabela 2, normal, (5,5), k = 4, α = 1%

O artigo publica 15,60 / 15,35 / 15,05 (Satt / Glmin / Boot). A simulação dá 67,55 / 39,50 / 70,25, e o poder teórico do t agrupado (t não central, gl = 8, ncp = 4) é 72,04%. A 5%, para o mesmo cenário, o artigo publica 93,70 / 93,65 / 93,60. Os valores publicados a 1% estão muito abaixo do teórico e das demais células; trata-se, provavelmente, de erro tipográfico do artigo. Valores simulados dentro do IC do publicado: 0 de 3.

Das 36 células normais da Tabela 2, 24 ficam a menos de 2 p.p. do poder teórico. As 12 que ficam fora (simulado contra teórico):

- t(Satt), 3 células: (5,20) k = 4 a 5% (89,70 contra 96,91); (5,5) k = 4 a 1% (67,55 contra 72,04); (5,20) k = 4 a 1% (63,80 contra 87,09).
- t(Glmin), 9 células: (5,5) k = 1 a 5% (8,70 contra 14,33); (5,5) k = 4 a 5% (84,50 contra 93,67); (5,20) k = 1 a 5% (9,15 contra 16,01); (5,20) k = 4 a 5% (84,95 contra 96,91); (5,5) k = 1 a 1% (0,80 contra 3,93); (5,5) k = 4 a 1% (39,50 contra 72,04); (20,20) k = 4 a 1% (86,50 contra 89,39); (5,20) k = 1 a 1% (1,05 contra 5,01); (5,20) k = 4 a 1% (39,65 contra 87,09).
- t(Boot): nenhuma.

## Mapeamento das colunas t(Satt) e t(Glmin)

Se a coluna "Glmin" do artigo corresponde mesmo ao teste de gl mínimo é a questão tratada em `achado4.md`, que confronta cada coluna publicada com os três testes simulados e mostra por que o pareamento fica em aberto.
