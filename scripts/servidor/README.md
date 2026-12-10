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
   Mostra Parquets prontos, `.tmp` presentes, as últimas 5 linhas do log e se o PID está vivo,
   contando só os `python.exe` cuja linha de comando contém `robustez2m`. Com `-Esperado 2562`
   (grade) ou `-Esperado 72` (validação) mostra também o total esperado e o percentual.
6. Retomar: primeiro confirme com `estado.ps1` que o PID está encerrado (nunca lance duas
   execuções sobre a mesma pasta). Então basta relançar o mesmo comando. Blocos prontos e
   válidos são pulados; os `.tmp` de uma execução interrompida são ignorados e refeitos.
   Para parar uma execução: `taskkill /PID <pid> /T /F` (o PID está em `<log>.pid`; `/T` derruba
   os processos filhos do `multiprocessing`).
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

## Tempos reais (execução de dezembro de 2026)

16 processos, prioridade BelowNormal, Ryzen 9 9900X, código no commit `42700c1`:

- Calibração (3 blocos, um processo): cerca de 1 min 40 s; os Parquets foram reaproveitados.
- Grade (2562 blocos): 1 h 44 min (23:27 a 01:11), contra 1,1 h previstas pela calibração.
- Validação externa (72 blocos): 3 min 36 s.

Os fatos completos (commit, versões, horários) estão em `saidas/grade/proveniencia.json`; o
`LEIAME.md` de `saidas/grade` é regenerado por `leiame-grade --saida saidas/grade`.

## `git pull` no servidor

O servidor tem, sem rastreamento, `saidas/grade/{calibracao.md,resumo_grade.parquet,resumo_validacao.parquet}`
(cópias idênticas às versionadas, byte a byte). Enquanto existirem, `git pull` recusa a
atualização ("untracked working tree files would be overwritten"). Correção: conferir o hash
(`Get-FileHash`) contra o arquivo do repositório, apagar os três arquivos e só então
`git pull`. Nunca apague nada em `resultados/`.
