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

## β da lognormal (Achado 3)

O artigo não informa o β (desvio-padrão na escala log). Ele foi estimado por varredura
(`achado3.md`, `achado3.csv`, `achado3.png`): β* = 1,55 no mapeamento primário
(t(Satt) e t(Glmin) = t agrupado, t(Boot) = Manly) e β* = 1,65 no de sensibilidade
(Welch, gl mínimo, Manly). A curva é muito plana (SSE dentro de 1,5 x o mínimo para β de
1,25 a 2,00 no primário; 2,00 é o fim da grade, então a faixa não é limitada por cima), então
β* é pouco identificado; a curva de SSE do mapeamento primário é ruidosa e não monótona (`achado3.md`). A reprodução final usa
β = 1,55 (identificador `lognormal(beta=1.55)`; γ1 = 41,37, γ2 = 17972,56).

## Como regenerar

    uv run python -m robustez2m.cli relatorio-reproducao --pasta resultados/reproducao_final --saida saidas/reproducao

(os resultados em `resultados/reproducao_final` vêm de `reproducao --beta-lognormal 1.55`; R = B = 2000.)

## Concordância geral (células dentro do IC de 99% do publicado)

| Distribuição | Tabela 1 | Tabela 2 |
|---|---|---|
| normal | 23/30 | 22/36 |
| exponencial | 22/30 | 16/36 |
| lognormal (β = 1,55) | 26/30 | 28/36 |
| weibull | 24/30 | 22/36 |

Normal, k = 0: 23 das 30 células simuladas ficam dentro do IC de 99% do valor
publicado (coluna `concorda`). As 7 de fora ficam todas abaixo do limite inferior:
6 do t(Glmin), em (5,20), (5,5), (10,10) e (20,20) a 5% e em (5,20) e (20,20) a 1%,
e 1 do t(Boot), em (20,20) a 5% (4,05 contra limite inferior de 4,14).
Contra os IC nominais fixos [3,82; 6,39] (5%) e [0,52; 1,73] (1%), também são 7 fora,
mas todas do t(Glmin) (as 6 acima mais (5,5) a 1%, com 0,50), e o t(Boot) em (20,20)
fica dentro (4,05).

Lognormal, Tabela 1: 26 de 30 dentro do IC com o mapeamento padrão dos CSVs (t(Satt) = Welch,
t(Glmin) = gl mínimo, t(Boot) = Manly); no mapeamento primário da varredura (`achado3.md`), em β = 1,55,
são 23 de 30 (outros blocos de Monte Carlo, outro mapeamento) (t(Satt) 10/10, t(Glmin) 9/10, t(Boot) 7/10 pelo
mapeamento padrão dos CSVs). As 4 de fora: t(Boot) em (5,20) a 5% (5,90 contra 3,15), (10,10)
a 5% (2,50 contra 3,50) e (5,20) a 1% (1,35 contra 0,25), e t(Glmin) em (5,20) a 1% (0,00 contra 0,05).
Tabela 2: 28 de 36; as 8 de fora (k = 1 salvo indicação): t(Satt) (20,20) 5%; t(Boot) (20,20) 5%,
(5,20) 5%, (5,5) 1%, (5,20) 1% e (5,5) 1% com k = 4; t(Glmin) (5,5) 1% e (5,20) 1%.

## Achado 5: Tabela 2, normal, (5,5), k = 4, α = 1%

O artigo publica 15,60 / 15,35 / 15,05 (Satt / Glmin / Boot). A simulação dá
67,55 / 39,50 / 70,25, e o poder teórico do t agrupado (t não central, gl = 8,
ncp = 4) é 72,04%. Os três valores publicados estão muito abaixo de qualquer um
deles e são incompatíveis com os 93,6% publicados para o mesmo cenário a 5% e com
a tendência das demais células; trata-se, provavelmente, de erro tipográfico do
artigo. Nenhum dos três valores simulados concorda com o publicado.

Das 36 células normais da Tabela 2 (3 combinações x k em {1, 4} x 3 testes x 2 níveis),
24 ficam a menos de 2 p.p. do poder teórico. As 12 que ficam fora (diferença simulado
menos teórico) são:

- t(Satt), 3 células: (5,20) k = 4 a 5% (89,70 contra 96,91); (5,5) k = 4 a 1%, o Achado 5
  (67,55 contra 72,04); (5,20) k = 4 a 1% (63,80 contra 87,09).
- t(Glmin), 9 células: (5,5) k = 1 a 5% (8,70 contra 14,33); (5,5) k = 4 a 5% (84,50 contra 93,67);
  (5,20) k = 1 a 5% (9,15 contra 16,01); (5,20) k = 4 a 5% (84,95 contra 96,91);
  (5,5) k = 1 a 1% (0,80 contra 3,93); (5,5) k = 4 a 1% (39,50 contra 72,04);
  (5,20) k = 1 a 1% (1,05 contra 5,01); (5,20) k = 4 a 1% (39,65 contra 87,09);
  e (20,20) k = 4 a 1% (86,50 contra 89,39, a única com n1 = 20).
- t(Boot): nenhuma (inclusive no Achado 5, 70,25 contra 72,04).

Os valores publicados de Glmin nessas células estão próximos do poder teórico do t
agrupado (p. ex., 93,65 em (5,5), k = 4, 5%) e não do que o nosso teste de gl mínimo
produz (84,50); isso indica que a coluna "Glmin" do artigo pode não corresponder a esse
teste, ponto a investigar à parte (Tarefa 8, mapeamento de colunas).
