param([switch]$WorkspaceMiKTeX)

$ErrorActionPreference = 'Stop'

function Invoke-TeXCommand {
    param([string]$Executable, [string[]]$Arguments)

    & $Executable @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "$Executable exited with code $LASTEXITCODE."
    }
}

Push-Location -LiteralPath $PSScriptRoot
try {
    $build = New-Item -ItemType Directory -Force -Path 'build'
    $previousSettings = @{}
    if ($WorkspaceMiKTeX) {
        $engine = Get-Item -LiteralPath (Get-Command pdflatex.exe).Source
        $installRoot = $engine.Directory.Parent.Parent.Parent.FullName
        if (-not (Test-Path -LiteralPath (Join-Path $installRoot 'miktex/config'))) {
            throw 'The workspace-local option requires the standard Windows MiKTeX layout.'
        }

        $localInstall = Join-Path $build.FullName 'miktex-install'
        $ready = Join-Path $build.FullName 'miktex-install.ready'
        if (-not (Test-Path -LiteralPath $ready)) {
            foreach ($folder in @('tex', 'fonts', 'bibtex', 'pdftex', 'dvips',
                                  'fontname', 'miktex/config', 'tpm')) {
                robocopy (Join-Path $installRoot $folder) (Join-Path $localInstall $folder) /E /NFL /NDL /NJH /NJS /NP /R:0 /W:0
                if ($LASTEXITCODE -ge 8) { throw "Could not copy MiKTeX folder $folder." }
            }
            New-Item -ItemType File -Path $ready | Out-Null
        }

        $settings = @{
            MIKTEX_USERCONFIG = Join-Path $build.FullName 'miktex-config'
            MIKTEX_USERDATA = Join-Path $build.FullName 'miktex-data'
            MIKTEX_USERINSTALL = $localInstall
            MIKTEX_CORE_NOREGISTRY = 'true'
        }
        foreach ($name in $settings.Keys) {
            $previousSettings[$name] = [Environment]::GetEnvironmentVariable($name, 'Process')
            [Environment]::SetEnvironmentVariable($name, $settings[$name], 'Process')
        }
    }

    $miktexOptions = @()
    if ((& pdflatex --version | Select-Object -First 1) -match 'MiKTeX') {
        $miktexOptions = @('--disable-installer')
    }
    $latexArguments = $miktexOptions + @(
        '-halt-on-error', '-file-line-error', '-interaction=nonstopmode', '-no-shell-escape',
        '-output-directory=build', 'main.tex'
    )

    Invoke-TeXCommand pdflatex $latexArguments
    Invoke-TeXCommand bibtex ($miktexOptions + @('build/main'))
    Invoke-TeXCommand pdflatex $latexArguments
    Invoke-TeXCommand pdflatex $latexArguments
}
finally {
    foreach ($name in $previousSettings.Keys) {
        [Environment]::SetEnvironmentVariable($name, $previousSettings[$name], 'Process')
    }
    Pop-Location
}
