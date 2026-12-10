# Operação no pc-novo-lad

Máquina Windows compartilhada (24 threads, 64 GB), acessada por Tailscale com chave SSH.
O shell remoto é o `cmd`: aspas aninhadas na linha do `ssh` quebram. Por isso os comandos
em PowerShell vão num arquivo `.ps1` enviado com `scp`.

Repositório no servidor: `C:\joao_bonifacio\robustez-dois-grupos`. As outras pastas de
`C:\joao_bonifacio` são de outros projetos e não devem ser tocadas. O `uv` não está no
PATH: `C:\Users\User\AppData\Roaming\Python\Python312\Scripts\uv.exe`.

## Fluxo

1. Conectar: `ssh user@pc-novo-lad` (ou, sem sessão, `ssh -o BatchMode=yes user@pc-novo-lad "<comando cmd>"`).
2. Atualizar o código:
   `cd /d C:\joao_bonifacio\robustez-dois-grupos && git fetch && git checkout <branch> && git pull`
3. Sincronizar o ambiente e testar:
   `C:\Users\User\AppData\Roaming\Python\Python312\Scripts\uv.exe sync` e `... uv.exe run pytest -q`
4. Lançar a execução, destacada da sessão (sobrevive à desconexão), com prioridade BelowNormal:
   ```
   scp scripts/servidor/lancar.ps1 user@pc-novo-lad:lancar.ps1
   ssh user@pc-novo-lad 'powershell -NoProfile -ExecutionPolicy Bypass -File lancar.ps1 -Comando "grade --processos 16 --pasta resultados/grade" -Log logs\grade.log'
   ```
   (Aspas simples por fora, no bash local; o `cmd` remoto repassa as duplas ao PowerShell.
   O `ssh` volta na hora; a execução continua no servidor.)
   O script imprime o PID e o grava em `<log>.pid`. Os processos filhos do `multiprocessing`
   herdam a prioridade. Em máquina compartilhada, use no máximo 16 processos.
5. Acompanhar (pode ser noutra sessão):
   ```
   scp scripts/servidor/estado.ps1 user@pc-novo-lad:estado.ps1
   ssh user@pc-novo-lad 'powershell -NoProfile -ExecutionPolicy Bypass -File estado.ps1 -Pasta resultados\grade -Log logs\grade.log'
   ```
   Mostra Parquets prontos, `.tmp` presentes, as últimas 5 linhas do log e se o PID está vivo.
6. Retomar: basta relançar o mesmo comando. Blocos prontos e válidos são pulados; os `.tmp`
   de uma execução interrompida são ignorados e refeitos.
7. Gerar o resumo no servidor (comando do CLI via `lancar.ps1`):
   `-Comando "resumo --pasta resultados/grade --saida saidas/grade/resumo_grade.parquet" -Log logs\resumo.log`
8. Trazer os resumos:
   `scp "user@pc-novo-lad:C:/joao_bonifacio/robustez-dois-grupos/saidas/grade/resumo_grade.parquet" saidas/grade/`

`resultados/` não vai para o Git; só os resumos agregados em `saidas/`.

## Calibração

`lancar.ps1 -Comando "calibrar --pasta resultados/grade --processos-alvo 16 --saida saidas/grade/calibracao.md" -Log logs\calibracao.log`
mede 3 blocos reais da grade (um processo) e grava os Parquets em `resultados/grade`, que a
execução completa reaproveita. Se o custo for recusado, a ordem de corte é fixa: B = 999,
depois só as combinações (5,5), (5,60), (60,60); isso muda os ids e exige nova calibração.
