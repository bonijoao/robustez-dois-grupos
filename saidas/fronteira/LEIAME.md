# Fronteiras de robustez (fase 3)

Gerado por código (`robustez2m fronteira`); não editar à mão.

## Arquivos

- `ajustes.csv`: um ajuste do metamodelo (probit com splines em produto tensorial) por teste, n₁, n₂ e α: graus d, AIC, dispersão de Pearson, convergência, avisos do d escolhido (`aviso`) e dos descartados (`aviso_descartados`), sorteios do bootstrap das figuras (`n_boot`, semente `semente_boot`) e frações de classe de Bradley na malha das figuras.
- `validacao_retidos.csv`: previsão contra observado nos pontos retidos (nunca usados nos ajustes).
- `validacao_externa.csv`: o mesmo nas populações externas, com a marca de domínio (`dentro` ou `extrapolacao`).
- `sensibilidade.csv`: efeito de retirar os pontos não monótonos do ajuste.
- `acuracias_retidos.csv` e `acuracias_externas.csv`: acurácias por teste, combinação, α e total.
- `tabela_leitura_<n1>x<n2>_a<alfa>.md`: testes robustos por (γ₁, γ₂) e poder observado em k = 2.
- `fig_fronteira_<n1>x<n2>_a<alfa>.png`: classes, curvas 0,5α e 1,5α, banda bootstrap e pontos externos (○ acerto tolerante, × erro).

## Acurácias principais

- Ajustes: 108, dos quais 1 com aviso.
- Pontos retidos: n = 9180; estrita 96,2%; tolerante 100,0%.
- Populações externas dentro do domínio: n = 1080; estrita 97,2%; tolerante 99,9%.

## Observações

- Figuras e frações de classe usam malha de passo (0,02; 0,1) em (γ₁, γ₂), mais grossa que a padrão (0,01; 0,05), por custo.
- Acurácia estrita: classe prevista igual à observada; tolerante: só erra se o IC de 99% inteiro está noutra classe.

## Como regenerar

```
uv run python -m robustez2m.cli fronteira --resumo saidas\grade\resumo_grade.parquet --validacao saidas\grade\resumo_validacao.parquet --regiao saidas\grade\regiao_viavel.csv --saida saidas\fronteira --processos 2
```
