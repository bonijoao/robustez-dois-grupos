# robustez2m

Reprodução em Python de Silva e Ferreira (2002), *Comparação da robustez de alternativas do
teste de igualdade de duas médias populacionais sob não normalidade por simulação Monte
Carlo* (Acta Scientiarum, 24(6), 1771-1776), e base para estudar as fronteiras de robustez
desse teste.

Os resultados da reprodução (tabelas, figuras e achados) estão em `saidas/reproducao/`;
comece por `saidas/reproducao/LEIAME.md`.

## Como regenerar

Na raiz do repositório, nesta ordem (a varredura do β da lognormal precede a reprodução
final, que usa o β encontrado):

    uv sync
    uv run python -m robustez2m.cli achado3 --pasta resultados/varredura_lognormal --saida saidas/reproducao --processos 2
    uv run python -m robustez2m.cli reproducao --beta-lognormal 1.65 --pasta resultados/reproducao_final_b165 --processos 2
    uv run python -m robustez2m.cli relatorio-reproducao --pasta resultados/reproducao_final_b165 --saida saidas/reproducao
    uv run python -m robustez2m.cli achado4 --pasta resultados/reproducao_final_b165 --saida saidas/reproducao

Os resultados brutos (`resultados/`, um Parquet por bloco) não vão para o Git. Os testes
rodam com `uv run pytest`.

## Fluxo de números aleatórios

Cada bloco tem semente derivada do seu identificador e consome o gerador na ordem x1, x2 e
distribuição nula do Manly (ver `src/robustez2m/motor.py`). Testes novos com reamostragem
devem usar fluxos filhos próprios (`SeedSequence.spawn`), sem tocar nesse consumo.
