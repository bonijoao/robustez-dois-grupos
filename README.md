# robustez2m

Reprodução em Python de Silva e Ferreira (2002), *Comparação da robustez de alternativas do
teste de igualdade de duas médias populacionais sob não normalidade por simulação Monte
Carlo* (Acta Scientiarum, 24(6), 1771-1776), e base para estudar as fronteiras de robustez
desse teste.

Os resultados da reprodução (tabelas, figuras e achados) estão em `saidas/reproducao/`;
comece por `saidas/reproducao/LEIAME.md`.

## Como regenerar

Na raiz do repositório, nesta ordem (as varreduras do β da lognormal, só pela Tabela 1 e
conjunta com a Tabela 2, precedem a reprodução final, que usa o β conjunto; a segunda
varredura refina a grade em passo 0,01 em torno do mínimo; cada `achado3` roda também a
varredura com k = 1 e 4, por causa de `--pasta-k`):

    uv sync
    uv run python -m robustez2m.cli achado3 --betas 0.1:2.0:0.05 --pasta resultados/varredura_lognormal --pasta-k resultados/varredura_lognormal_k --saida saidas/reproducao --processos 2
    uv run python -m robustez2m.cli achado3 --betas 1.50:1.70:0.01 --pasta resultados/varredura_lognormal --pasta-k resultados/varredura_lognormal_k --saida saidas/reproducao --processos 2
    uv run python -m robustez2m.cli reproducao --beta-lognormal 1.56 --pasta resultados/reproducao_final_conjunto --processos 2
    uv run python -m robustez2m.cli relatorio-reproducao --pasta resultados/reproducao_final_conjunto --saida saidas/reproducao --varredura-k resultados/varredura_lognormal_k
    uv run python -m robustez2m.cli achado4 --pasta resultados/reproducao_final_conjunto --saida saidas/reproducao

Os resultados brutos (`resultados/`, um Parquet por bloco) não vão para o Git. Os testes
rodam com `uv run pytest`.

## Fluxo de números aleatórios

Cada bloco tem semente derivada do seu identificador e consome o gerador na ordem x1, x2 e
distribuição nula do Manly (ver `src/robustez2m/motor.py`). Testes novos com reamostragem
devem usar fluxos filhos próprios (`SeedSequence.spawn`), sem tocar nesse consumo.

## Artigo

O artigo está em `artigo/` (Quarto, PDF versionado). Para regenerar: `uv run python -m robustez2m.cli artigo-dados --saida artigo` e `quarto render artigo/artigo.qmd --to pdf`. Dentro de uma worktree em `.worktrees/` o Quarto não reconhece o projeto por causa do diretório oculto no caminho; o contorno, com os comandos exatos, está em `artigo/LEIAME.md`.
