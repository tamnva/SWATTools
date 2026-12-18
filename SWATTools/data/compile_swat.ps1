param(
    [string]$Compiler = "C:\rtools44\x86_64-w64-mingw32.static.posix\bin\gfortran.exe",
    [string]$Output = (Join-Path $PSScriptRoot "default_data\swat_window.exe"),
    [string]$Source = (Join-Path $PSScriptRoot "..\model_code"),
    [string[]]$CompilerFlags = @('-O2', '-ffree-line-length-none', '-fallow-argument-mismatch', '-static')
)

$ErrorActionPreference = 'Stop'
if (-not (Test-Path -LiteralPath $Compiler -PathType Leaf)) {
    throw "Fortran compiler not found: $Compiler. Pass -Compiler with the path to gfortran.exe."
}
$outputDirectory = Split-Path -Parent $Output
if ($outputDirectory) { New-Item -ItemType Directory -Force -Path $outputDirectory | Out-Null }
$build = Join-Path $PSScriptRoot 'swat_build'
New-Item -ItemType Directory -Force -Path $build | Out-Null
$files = @(Get-ChildItem -LiteralPath $source -Filter '*.f90' -File | Sort-Object Name)
if ($files.Count -eq 0) { throw "No Fortran source files found in $source" }

# Build a module dependency graph so gfortran sees each .mod before it is used.
$modules = @{}
$dependencies = @{}
foreach ($file in $files) {
    $content = Get-Content -LiteralPath $file.FullName -Raw
    foreach ($match in [regex]::Matches($content, '(?im)^\s*module\s+(?!procedure\b|subroutine\b|function\b)(\w+)')) {
        $name = $match.Groups[1].Value.ToLowerInvariant()
        if ($modules.ContainsKey($name)) { throw "Duplicate Fortran module: $name" }
        $modules[$name] = $file.FullName
    }
    $dependencies[$file.FullName] = @([regex]::Matches($content, '(?im)^\s*use\s*(?:::)?\s*(\w+)') | ForEach-Object { $_.Groups[1].Value.ToLowerInvariant() })
}
$ordered = [System.Collections.Generic.List[string]]::new()
$remaining = [System.Collections.Generic.List[string]]::new()
foreach ($file in $files) { $remaining.Add($file.FullName) }
while ($remaining.Count -gt 0) {
    $ready = @($remaining | Where-Object {
        $path = $_
        @($dependencies[$path] | Where-Object { $modules.ContainsKey($_) -and $modules[$_] -ne $path -and $remaining.Contains($modules[$_]) }).Count -eq 0
    })
    if ($ready.Count -eq 0) { throw "Unresolved cyclic module dependencies: $($remaining -join ', ')" }
    foreach ($path in $ready) { $ordered.Add($path); [void]$remaining.Remove($path) }
}

$env:PATH = "$(Split-Path -Parent $Compiler);$env:PATH"
Push-Location $build
try {
    & $Compiler @CompilerFlags @ordered -o $Output
    if ($LASTEXITCODE -ne 0) { throw "Fortran compilation failed with exit code $LASTEXITCODE" }
    Write-Host "Built: $Output"
} finally { Pop-Location }
