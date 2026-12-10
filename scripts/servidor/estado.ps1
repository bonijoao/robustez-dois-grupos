# Estado de uma execução: Parquets prontos, .tmp, últimas linhas do log e se o PID vive.
# Uso: powershell -NoProfile -ExecutionPolicy Bypass -File estado.ps1 -Pasta resultados\grade -Log logs\nome.log [-Esperado 2562]
# -Esperado: total de blocos esperado; se dado, mostra prontos/total e o percentual.
param(
    [Parameter(Mandatory = $true)][string]$Pasta,
    [Parameter(Mandatory = $true)][string]$Log,
    [int]$Esperado = 0
)
$repo = "C:\joao_bonifacio\robustez-dois-grupos"
$pasta = if ([System.IO.Path]::IsPathRooted($Pasta)) { $Pasta } else { Join-Path $repo $Pasta }
$log = if ([System.IO.Path]::IsPathRooted($Log)) { $Log } else { Join-Path $repo $Log }
$prontos = @(Get-ChildItem -Path $pasta -Filter "bloco_*.parquet" -ErrorAction SilentlyContinue).Count
$tmp = @(Get-ChildItem -Path $pasta -Filter "*.tmp" -ErrorAction SilentlyContinue).Count
if ($Esperado -gt 0) {
    Write-Output ("Parquets prontos: {0} de {1} ({2:P1})" -f $prontos, $Esperado, ($prontos / $Esperado))
} else {
    Write-Output "Parquets prontos: $prontos"
}
Write-Output ".tmp presentes: $tmp"
$pidArq = $log + ".pid"
if (Test-Path $pidArq) {
    $p = [int](Get-Content $pidArq)
    $vivo = Get-Process -Id $p -ErrorAction SilentlyContinue
    $filhos = @(Get-CimInstance Win32_Process -Filter "Name = 'python.exe'" -ErrorAction SilentlyContinue |
        Where-Object { $_.CommandLine -like "*robustez2m*" }).Count
    Write-Output ("PID {0}: {1} (python.exe do robustez2m em execucao: {2})" -f $p, $(if ($vivo) { "VIVO" } else { "encerrado" }), $filhos)
} else {
    Write-Output "PID: arquivo $pidArq ausente"
}
Write-Output "Ultimas 5 linhas do log:"
if (Test-Path $log) { Get-Content $log -Tail 5 } else { Write-Output "(log ausente)" }
