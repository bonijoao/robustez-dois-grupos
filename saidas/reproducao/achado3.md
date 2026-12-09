# Achado 3: beta da lognormal por engenharia reversa

Por invariância de posição e escala, só o parâmetro de forma β (desvio-padrão na escala log) importa; o artigo não o informa. Variamos β em 0,10 a 2,00 (39 valores), com k = 0, R = B = 2000, nas cinco combinações da Tabela 1, e comparamos as 30 células lognormais (5 combinações x 2 níveis x 3 colunas). SSE = soma dos quadrados das discrepâncias simulado menos publicado, em p.p.

| Mapeamento | Colunas publicadas -> teste simulado | β* | SSE mínimo | Dentro do IC em β* | γ1 | γ2 | β com SSE ≤ 1,5 x mínimo |
|---|---|---|---|---|---|---|---|
| primario | t_satt -> t_clas; t_glmin -> t_clas; t_boot -> manly | 1,55 | 30,2 | 23/30 | 41,37 | 17972,56 | 1,25 a 2,00 |
| sensibilidade | t_satt -> t_satt; t_glmin -> t_min; t_boot -> manly | 1,65 | 7,6 | 24/30 | 64,93 | 61375,14 | 1,30 a 1,90 |

- **primario**: β* = 1,55, SSE = 30,2; 16 dos 39 valores da grade ficam com SSE ≤ 1,5 x mínimo, na faixa [1,25; 2,00]. Em β = 0,10 o SSE é 134,0 (2/30 dentro do IC).
- **sensibilidade**: β* = 1,65, SSE = 7,6; 10 dos 39 valores da grade ficam com SSE ≤ 1,5 x mínimo, na faixa [1,30; 1,90]. Em β = 0,10 o SSE é 81,1 (7/30 dentro do IC).

## Contraste com a leitura literal de CV = 10%

Se a lognormal tivesse coeficiente de variação 10% (σ/μ = 0,1), β ≈ 0,0998 e a assimetria seria γ1 = 0,30 (γ2 = 0,16), quase simétrica. A varredura mostra que as taxas de rejeição publicadas pedem uma população bem mais assimétrica, com os γ1 e γ2 de β* na tabela acima.
