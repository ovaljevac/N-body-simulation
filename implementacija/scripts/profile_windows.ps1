param(
    [string]$ToolsBin = '',
    [string]$CMake = '',
    [string]$VTune = '',
    [string]$Output = '',
    [string[]]$Backends = @('sequential', 'blocked', 'simd', 'openmp', 'openmp_simd', 'bh_sequential', 'bh_optimized', 'bh_openmp', 'bh_simd', 'bh_openmp_simd'),
    [int]$N = 8192,
    [int]$Threads = 4,
    [int]$Seconds = 15,
    [switch]$BuildOnly
)
$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$localTools = Join-Path $root '../.tools'
if (!$ToolsBin -and (Test-Path "$localTools/w64devkit/bin/g++.exe")) {
    $ToolsBin = (Resolve-Path "$localTools/w64devkit/bin").Path
}
if ($ToolsBin) { $env:PATH = $ToolsBin + ';' + $env:PATH }
if (!$CMake) {
    $cmd = Get-Command cmake -ErrorAction SilentlyContinue
    if ($cmd) { $CMake = $cmd.Source }
    else {
        $CMake = Get-ChildItem "$localTools/cmake/*/bin/cmake.exe" -ErrorAction SilentlyContinue |
            Select-Object -First 1 -ExpandProperty FullName
    }
}
if (!$CMake) { throw 'CMake nije pronadjen; zadajte -CMake i -ToolsBin.' }
$build = Join-Path $root 'build-profile'
& $CMake -S $root -B $build -G 'MinGW Makefiles' -DCMAKE_BUILD_TYPE=Release `
    -DNBODY_NATIVE=ON -DNBODY_PROFILE=ON -DNBODY_VIEWER=OFF -DNBODY_VECTOR_REPORT=ON `
    '-DCMAKE_CXX_FLAGS=-g -gdwarf-4 -fno-omit-frame-pointer'
if ($LASTEXITCODE) { throw 'Konfiguracija nije uspjela' }
& $CMake --build $build --parallel 4
if ($LASTEXITCODE) { throw 'Build nije uspio' }
& (Join-Path (Split-Path $CMake) 'ctest.exe') --test-dir $build --output-on-failure
if ($LASTEXITCODE) { throw 'Testovi nisu prosli' }
if ($BuildOnly) { return }
if (!$VTune) {
    $cmd = Get-Command vtune -ErrorAction SilentlyContinue
    if ($cmd) { $VTune = $cmd.Source }
    else { $VTune = "${env:ProgramFiles(x86)}/Intel/oneAPI/vtune/latest/bin64/vtune.exe" }
}
if (!(Test-Path -LiteralPath $VTune)) { throw 'VTune nije pronadjen; zadajte -VTune putanju.' }
if (!$Output) { $Output = Join-Path $root ('results/vtune-' + (Get-Date -Format 'yyyyMMdd-HHmmss')) }
New-Item -ItemType Directory -Force $Output | Out-Null
$Output = (Resolve-Path $Output).Path
foreach ($backend in $Backends) {
    $result = Join-Path $Output $backend
    if (Test-Path -LiteralPath $result) { throw "Rezultat vec postoji: $result" }
    # PowerShell 5.1 tretira preusmjereni native stderr kao ErrorRecord,
    # i kada VTune tamo ispisuje samo informativni napredak. Status provjeriti kodom.
    $ErrorActionPreference = 'Continue'
    & $VTune -collect hotspots -knob sampling-mode=sw -result-dir $result `
        -search-dir "bin=$build" -search-dir "src=$root" -- `
        "$build/nbody_profile.exe" --backend $backend --n $N --threads $Threads --seconds $Seconds `
        2>&1 | Tee-Object (Join-Path $Output "$backend-collection.log")
    $collectionExit = $LASTEXITCODE
    $ErrorActionPreference = 'Stop'
    if ($collectionExit) { throw "VTune prikupljanje nije uspjelo: $backend" }
    foreach ($report in @('summary', 'hotspots')) {
        & $VTune -report $report -r $result -format csv -csv-delimiter comma `
            -report-output (Join-Path $Output "$backend-$report.csv")
        if ($LASTEXITCODE) { throw "VTune izvoz nije uspio: $backend $report" }
    }
    & $VTune -report hotspots -r $result -group-by source-file,source-line -format csv -csv-delimiter comma `
        -report-output (Join-Path $Output "$backend-lines.csv")
    if ($LASTEXITCODE) { throw "VTune izvoz linija nije uspio: $backend" }
    & $VTune -report hotspots -r $result -inline-mode off -limit 1000 -format csv -csv-delimiter comma `
        -report-output (Join-Path $Output "$backend-functions.csv")
    if ($LASTEXITCODE) { throw "VTune izvoz funkcija nije uspio: $backend" }
}
