# Lança o CLI do robustez2m destacado da sessão SSH, com prioridade BelowNormal.
# Uso: powershell -NoProfile -ExecutionPolicy Bypass -File lancar.ps1 -Comando "<args do cli>" -Log logs\nome.log
param(
    [Parameter(Mandatory = $true)][string]$Comando,
    [Parameter(Mandatory = $true)][string]$Log
)
$repo = "C:\joao_bonifacio\robustez-dois-grupos"
$uv = "C:\Users\User\AppData\Roaming\Python\Python312\Scripts\uv.exe"
New-Item -ItemType Directory -Force -Path (Join-Path $repo "logs") | Out-Null
$logCompleto = if ([System.IO.Path]::IsPathRooted($Log)) { $Log } else { Join-Path $repo $Log }
$linha = "cmd.exe /c `"cd /d $repo && $uv run python -m robustez2m.cli $Comando > $logCompleto 2>&1`""
$inicio = New-CimInstance -ClassName Win32_ProcessStartup -ClientOnly -Property @{ PriorityClass = [uint32]16384 }
$r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{
    CommandLine = $linha
    CurrentDirectory = $repo
    ProcessStartupInformation = $inicio
}
if ($r.ReturnValue -ne 0) { Write-Error "falha ao criar o processo (codigo $($r.ReturnValue))"; exit 1 }
Set-Content -Path ($logCompleto + ".pid") -Value $r.ProcessId
Write-Output "PID $($r.ProcessId)"
