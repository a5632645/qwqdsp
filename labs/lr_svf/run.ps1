param([string]$OutputDir = "lr-results", [switch]$Benchmark)
$ErrorActionPreference = 'Stop'
$dest = (New-Item -ItemType Directory -Force -Path $OutputDir).FullName
$multi = Join-Path $PSScriptRoot '../lr_multiband'
$include = Join-Path $PSScriptRoot '../../include'
function Invoke-LrExperiment($source, $name, $flags = @()) {
    $exe = Join-Path $dest "$name.exe"
    Write-Host "Running $name"
    clang++ -std=c++20 -O3 -g -march=native "-I$include" "-I$PSScriptRoot" @flags $source -o $exe
    if ($LASTEXITCODE) { throw "Compilation failed for $source" }
    & $exe > "$dest/$name.csv" 2> "$dest/$name-raw.csv"
    if ($LASTEXITCODE) { throw "Failed $name. See $dest" }
}
Invoke-LrExperiment "$PSScriptRoot/search.cpp" orders
python "$PSScriptRoot/design.py" --measurements "$dest/orders.csv" --out $dest
if ($LASTEXITCODE) { throw 'Offline design failed' }
Copy-Item "$PSScriptRoot/offline.cpp" "$dest/offline.cpp" -Force
Invoke-LrExperiment "$dest/offline.cpp" selected
Invoke-LrExperiment "$multi/verify.cpp" accuracy
Invoke-LrExperiment "$multi/verify.cpp" three @('-DLR_COMPARE_MIX')
Invoke-LrExperiment "$multi/bank_check.cpp" bank
if ($Benchmark) {
    Invoke-LrExperiment "$PSScriptRoot/bench.cpp" two_time
    Invoke-LrExperiment "$multi/bench.cpp" direct_time
    Invoke-LrExperiment "$multi/bench.cpp" three_time @('-DLR_COMPARE_MIX')
}
