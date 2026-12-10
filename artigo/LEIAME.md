# Artigo

`artigo.qmd` é o texto; todo número dele vem de `_variables.yml` (`{{< var ... >}}`) ou de
`tabelas/*.md` (`{{< include ... >}}`), e as figuras de `figuras/`. Esses três são gerados
por código a partir de `saidas/` e não devem ser editados à mão.

## Regenerar (na raiz do repositório)

    uv run python -m robustez2m.cli artigo-dados --saida artigo
    quarto render artigo/artigo.qmd --to pdf

## Render dentro de uma worktree em `.worktrees/`

O Quarto (1.6) não reconhece o projeto (`_quarto.yml`, `_variables.yml`) quando o caminho
contém um diretório oculto, como `.worktrees/`: o PDF sai sem as variáveis e sem a
bibliografia. Nesse caso, renderize uma cópia fora do diretório oculto e traga o PDF de volta.

Git Bash:

    R="$(mktemp -d)" && cp -r artigo "$R/" && (cd "$R" && quarto render artigo/artigo.qmd --to pdf) && cp "$R/artigo/artigo.pdf" artigo/

PowerShell:

    $r = Join-Path $env:TEMP ("artigo-" + [guid]::NewGuid()); New-Item -ItemType Directory $r | Out-Null; Copy-Item -Recurse artigo $r; Push-Location $r; quarto render artigo/artigo.qmd --to pdf; Pop-Location; Copy-Item "$r\artigo\artigo.pdf" artigo\
