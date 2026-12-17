# Builds SCESS's quantum chemistry libraries for Windows from source with clang-cl, as static
# libraries (vcpkg has none of them, except OpenBLAS without LAPACK):
#
#   libcint    Gaussian integrals (Hartree-Fock, gradients, F12, Dirac-HF spinors), the version
#              pinned in Scripts/Build_libcint.sh, with the F12 integrals (WITH_F12)
#   Libxc      exchange-correlation functionals   v7.1.2
#   OpenBLAS   BLAS, LAPACK and LAPACKE           v0.3.34, LAPACK from its C translation (no Fortran)
#
# Everything is compiled with clang-cl, the Visual Studio component "C++ Clang Compiler for Windows"
# (Microsoft.VisualStudio.Component.VC.Llvm.Clang), as SCESS itself and Dahlia are.
#
# -Arch X64 builds x64 libraries for CPUs with AVX2 (/arch:AVX2; OpenBLAS's Haswell kernels). On an
# ARM64 machine the native ARM64 clang-cl cross-compiles them.
#
# The libraries are built without a default C runtime (/Zl), so Debug and Release builds of SCESS
# can both link them: the program supplies its own runtime.
#
#   C:\SCESSDeps\<Arch>\include        libcint, libxc and openblas headers
#   C:\SCESSDeps\<Arch>\lib            cint.lib, xc.lib, openblas.lib
#   C:\SCESSDeps\<Arch>\share\licenses Licences
#   C:\SCESSDeps\<Arch>\packages.txt   Installed versions
#
# cmake.ps1 finds them through SCESS_DEPS_DIR (default C:\SCESSDeps\<Arch>). Needs Visual Studio with
# the MSVC build tools for the architecture (and for this machine's) and its Clang component, CMake
# and git. No administrator rights. Everything takes about 20 minutes on 6 cores (OpenBLAS is most
# of it); the work folder (C:\SCESSDeps\work-<Arch>) is kept if the script fails, and finished steps
# are not repeated when it is run again. It is removed once everything is installed.
#
#   .\Scripts\Install-Dependencies.ps1
#   .\Scripts\Install-Dependencies.ps1 -Jobs 4        # fewer parallel compiles (less memory)
#   .\Scripts\Install-Dependencies.ps1 -Arch X64      # x64 (AVX2) libraries, in C:\SCESSDeps\X64
#   .\Scripts\Install-Dependencies.ps1 -Uninstall
param(
    [ValidateSet('ARM64', 'X64')]
    [string]$Arch = 'ARM64',
    [string]$InstallRoot = 'C:\SCESSDeps',
    [int]$Jobs = [Environment]::ProcessorCount,
    [switch]$KeepWork,
    [switch]$Uninstall
)
$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue' # Invoke-WebRequest is very slow with progress

$RepoRoot = Split-Path $PSScriptRoot
$dest = Join-Path $InstallRoot $Arch
$work = Join-Path $InstallRoot "work-$Arch"
$Arch = $Arch.ToUpperInvariant()
$vsArch = @{ ARM64 = 'arm64'; X64 = 'x64' }[$Arch]
$hostVsArch = if ($env:PROCESSOR_ARCHITECTURE -eq 'ARM64' -or $env:PROCESSOR_ARCHITEW6432 -eq 'ARM64') { 'arm64' } else { 'x64' }
# Options of every library build for the target architecture: when cross-compiling, the native
# clang-cl's target and the target processor (OpenBLAS picks its kernels from it)
$targetOptions = @()
if ($vsArch -ne $hostVsArch) {
    $clangTarget = @{ arm64 = 'aarch64-pc-windows-msvc'; x64 = 'x86_64-pc-windows-msvc' }[$vsArch]
    $targetOptions = @("-DCMAKE_C_COMPILER_TARGET=$clangTarget", "-DCMAKE_CXX_COMPILER_TARGET=$clangTarget",
                       "-DCMAKE_ASM_COMPILER_TARGET=$clangTarget", # OpenBLAS's assembly kernels
                       '-DCMAKE_SYSTEM_NAME=Windows', "-DCMAKE_SYSTEM_PROCESSOR=$(@{ arm64 = 'ARM64'; x64 = 'AMD64' }[$vsArch])")
}
# Compiler flags of the target: x64 code is for CPUs with AVX2
$archFlags = @{ arm64 = @(); x64 = @('/arch:AVX2') }[$vsArch]
$openblasTarget = @{ arm64 = 'ARMV8'; x64 = 'HASWELL' }[$vsArch]

# Sources, checked against their SHA-256
$libxcVersion = '7.1.2'
$libxcUrl = "https://gitlab.com/libxc/libxc/-/archive/$libxcVersion/libxc-$libxcVersion.tar.gz"
$libxcSha256 = 'C517CE61820EA8114664A4280B6A6BC74A4F22F1FD1EA4DDECD6DF0CAEEAE4F4'
$openblasVersion = '0.3.34'
$openblasUrl = "https://github.com/OpenMathLib/OpenBLAS/releases/download/v$openblasVersion/OpenBLAS-$openblasVersion.tar.gz"
$openblasSha256 = 'CD7E129868320CC2D033AFA920E31202DFE0B8066A5B66661900CCC0F197DFED'
# libcint: the version PySCF 2.14 bundles, as Scripts/Build_libcint.sh, and what SCESS calls (also
# checked there)
$libcintVersion = 'v6.1.3'
$libcintSymbols = @('int1e_ovlp_sph', 'int1e_kin_sph', 'int1e_nuc_sph', 'int1e_r_sph', 'int2e_sph',
                    'int1e_ipovlp_sph', 'int1e_ipkin_sph', 'int1e_ipnuc_sph', 'int1e_iprinv_sph', 'int2e_ip1_sph',
                    'int1e_ovlp_cart', 'int2e_cart', 'int2e_ip1_cart',
                    'int2e_stg_sph', 'int2e_yp_sph', 'int2e_stg_optimizer', 'int2e_yp_optimizer',
                    'CINTinit_int2e_stg_EnvVars', 'CINTinit_int2e_yp_EnvVars', 'CINTgout2e', 'CINT2e_drv',
                    'c2s_cart_2e1',
                    'int2e_spinor', 'int2e_spsp1_spinor', 'int2e_spsp1spsp2_spinor', 'int1e_spnucsp_spinor',
                    'CINTc2s_ket_sph', 'CINTc2s_ket_spinor_sf1')

if ($Uninstall) {
    foreach ($dir in $dest, $work) { if (Test-Path $dir) { Remove-Item -Recurse -Force $dir } }
    Write-Host "Removed SCESS's dependencies ($Arch) from $dest"
    return
}

# Runs a native command. With 'Stop', Windows PowerShell 5.1 turns a native command's stderr output
# into a terminating error when the caller redirects it. With -Log, the output goes to that file.
function Invoke-Native([string]$exe, [object[]]$arguments, [string]$Log) {
    $ErrorActionPreference = 'Continue'
    if ($Log) {
        & $exe @arguments *>> $Log
        if ($LASTEXITCODE -ne 0) { throw "$exe failed with exit code $LASTEXITCODE (see $Log)" }
    } else {
        & $exe @arguments
        if ($LASTEXITCODE -ne 0) { throw "$exe failed with exit code $LASTEXITCODE" }
    }
}

function Write-Step([string]$text) { Write-Host "[$(Get-Date -Format HH:mm:ss)] $text" }

# ---- Tools ----------------------------------------------------------------------------------------
$cmake = (Get-Command cmake -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1).Source
if (-not $cmake) { throw 'CMake is needed.' }
if (-not (Get-Command git -CommandType Application -ErrorAction SilentlyContinue)) { throw 'git is needed to fetch libcint.' }
$tar = Join-Path $env:SystemRoot 'System32\tar.exe'

# The Visual Studio developer environment: clang-cl, lib, dumpbin and ninja
$savedEnv = @{}
Get-ChildItem env: | ForEach-Object { $savedEnv[$_.Name] = $_.Value }
function Restore-Environment {
    foreach ($name in @(Get-ChildItem env: | ForEach-Object Name)) {
        if (-not $savedEnv.ContainsKey($name)) { Remove-Item "env:$name" -ErrorAction SilentlyContinue }
    }
    foreach ($entry in $savedEnv.GetEnumerator()) { Set-Item "env:$($entry.Key)" $entry.Value }
}

# Enters the developer environment for one target architecture (arm64 or x64), from a clean one
function Enter-DevShell([string]$targetArch) {
    Restore-Environment
    $vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe'
    if (-not (Test-Path $vswhere)) { throw 'Visual Studio is not installed (vswhere.exe not found).' }
    $toolsComponent = if ($targetArch -eq 'arm64') { 'Microsoft.VisualStudio.Component.VC.Tools.ARM64' } else { 'Microsoft.VisualStudio.Component.VC.Tools.x86.x64' }
    $clangComponent = 'Microsoft.VisualStudio.Component.VC.Llvm.Clang'
    $vs = & $vswhere -latest -products * -requires $toolsComponent $clangComponent -format json |
        ConvertFrom-Json | Select-Object -First 1
    if (-not $vs) {
        throw "No Visual Studio installation has both the MSVC $targetArch build tools ($toolsComponent) and " +
              "the C++ Clang Compiler for Windows ($clangComponent)."
    }
    $env:PATH = "$(Split-Path $vswhere);$env:PATH"
    Import-Module (Join-Path $vs.installationPath 'Common7\Tools\Microsoft.VisualStudio.DevShell.dll')
    Enter-VsDevShell -VsInstanceId $vs.instanceId -SkipAutomaticLocation `
        -DevCmdArguments "-arch=$targetArch -host_arch=$hostVsArch -no_logo" | Out-Null
    foreach ($tool in 'dumpbin', 'clang-cl', 'ninja') {
        if (-not (Get-Command $tool -ErrorAction SilentlyContinue)) { throw "$tool is not in the Visual Studio environment." }
    }
}

# Downloads and checks a source archive, and extracts it into <work>\src\<name> (once)
function Get-Source([string]$name, [string]$url, [string]$sha256, [string[]]$exclude = @()) {
    $dir = Join-Path $work "src\$name"
    if (Test-Path "$dir.done") { return $dir }
    $archive = Join-Path $work "src\$name.tar.gz"
    New-Item -ItemType Directory -Force (Split-Path $archive) | Out-Null
    if (-not (Test-Path $archive) -or (Get-FileHash -Algorithm SHA256 $archive).Hash -ne $sha256) {
        Write-Step "Downloading $url"
        Invoke-WebRequest -Uri $url -OutFile $archive
        $hash = (Get-FileHash -Algorithm SHA256 $archive).Hash
        if ($hash -ne $sha256) { throw "SHA-256 mismatch for $url`: expected $sha256, got $hash" }
    }
    if (Test-Path $dir) { Remove-Item -Recurse -Force $dir }
    New-Item -ItemType Directory -Force $dir | Out-Null
    $arguments = @('-x', '-f', $archive, '-C', $dir, '--strip-components', '1')
    foreach ($pattern in $exclude) { $arguments += '--exclude', $pattern }
    Invoke-Native $tar $arguments
    New-Item -ItemType File "$dir.done" | Out-Null
    return $dir
}

# Configures, builds and installs a CMake project with clang-cl (Release, Ninja) for the target
# architecture
function Invoke-CMakeBuild([string]$name, [string]$source, [string]$build, [string]$prefix,
                           [string[]]$options, [string[]]$targets = @()) {
    $log = Join-Path $work "$name.log"
    Write-Step "Building $name (log: $log)"
    Invoke-Native $cmake (@('-S', $source, '-B', $build, '-G', 'Ninja', '-DCMAKE_BUILD_TYPE=Release',
        '-DCMAKE_C_COMPILER=clang-cl', '-DCMAKE_CXX_COMPILER=clang-cl',
        "-DCMAKE_INSTALL_PREFIX=$prefix") + $targetOptions + $options) -Log $log
    $buildArgs = @('--build', $build, '--parallel', $Jobs)
    if ($targets) { $buildArgs += @('--target') + $targets }
    Invoke-Native $cmake $buildArgs -Log $log
    if ($prefix) { Invoke-Native $cmake @('--install', $build) -Log $log }
}

New-Item -ItemType Directory -Force $work | Out-Null
$completed = $false
try {
    # The libraries are built for the target architecture (cross-compiled by this machine's clang-cl)
    Enter-DevShell $vsArch

    # Compiled without a default C runtime (/Zl): CMake's compiler checks link programs, which need
    # one, so this is added after project() through CMAKE_PROJECT_INCLUDE. C++ objects would also
    # record MSVC's runtime and iterator debug level (#pragma detect_mismatch) for the linker to
    # check: the libraries have no C++ standard library types in their interfaces, so that is off.
    # The target's architecture flags (x64: /arch:AVX2) are added there too.
    $crtNeutral = (Join-Path $work 'CrtNeutral.cmake') -replace '\\', '/'
    @(
        'add_compile_options(/Zl)',
        'add_compile_definitions(_ALLOW_ITERATOR_DEBUG_LEVEL_MISMATCH _ALLOW_RUNTIME_LIBRARY_MISMATCH)'
    ) + @($archFlags | ForEach-Object { "add_compile_options($_)" }) | Set-Content -Encoding ascii $crtNeutral

    $stage = Join-Path $work 'stage' # every library's install prefix
    $versions = @()

    # ---- Libxc ------------------------------------------------------------------------------------
    $libxcPrefix = Join-Path $stage 'libxc'
    if (-not (Test-Path "$libxcPrefix.done")) {
        # ChangeLog and README are symbolic links, which tar cannot make without administrator rights
        $source = Get-Source 'libxc' $libxcUrl $libxcSha256 @("libxc-$libxcVersion/ChangeLog", "libxc-$libxcVersion/README")
        # Only the library: Libxc's programs (xc-info, ...) would need a C runtime
        Invoke-CMakeBuild 'libxc' $source (Join-Path $work 'libxc-build') $libxcPrefix @(
            "-DCMAKE_PROJECT_INCLUDE=$crtNeutral", '-DBUILD_SHARED_LIBS=OFF', '-DBUILD_TESTING=OFF',
            '-DENABLE_FORTRAN=OFF', '-DENABLE_PYTHON=OFF', '-DNAMESPACE_INSTALL_INCLUDEDIR=/libxc') @('xc')
        New-Item -ItemType File "$libxcPrefix.done" | Out-Null
    }
    $versions += "Libxc $libxcVersion (clang-cl)"

    # ---- OpenBLAS ---------------------------------------------------------------------------------
    $openblasPrefix = Join-Path $stage 'openblas'
    if (-not (Test-Path "$openblasPrefix.done")) {
        $source = Get-Source 'openblas' $openblasUrl $openblasSha256
        # ARMV8: the baseline kernels, which run on every ARM64 CPU. HASWELL: the AVX2 kernels on
        # x64. Without a Fortran compiler, LAPACK is compiled from OpenBLAS's C translation of it
        # (C_LAPACK).
        Invoke-CMakeBuild 'openblas' $source (Join-Path $work 'openblas-build') $openblasPrefix @(
            "-DCMAKE_PROJECT_INCLUDE=$crtNeutral", "-DTARGET=$openblasTarget", '-DBINARY=64', '-DNUM_THREADS=64',
            '-DNOFORTRAN=ON', '-DC_LAPACK=ON', '-DBUILD_WITHOUT_LAPACK=OFF', '-DBUILD_LAPACK_DEPRECATED=ON',
            '-DBUILD_SHARED_LIBS=OFF', '-DBUILD_STATIC_LIBS=ON', '-DBUILD_TESTING=OFF', '-DBUILD_BENCHMARKS=OFF') @('openblas_static')
        New-Item -ItemType File "$openblasPrefix.done" | Out-Null
    }
    $versions += "OpenBLAS $openblasVersion ($openblasTarget, C LAPACK; clang-cl)"

    # ---- libcint ----------------------------------------------------------------------------------
    $cintPrefix = Join-Path $stage 'libcint'
    $cintSource = Join-Path $work 'src\libcint'
    if (-not (Test-Path "$cintPrefix.done")) {
        if (Test-Path $cintSource) { Remove-Item -Recurse -Force $cintSource }
        Invoke-Native 'git' @('-c', 'advice.detachedHead=false', 'clone', '--quiet', '--depth', '1', '--branch',
                              $libcintVersion, 'https://github.com/sunqm/libcint.git', $cintSource)
        # The Windows SDK's <complex.h> has no C99 'double complex': this one, found first, maps what
        # libcint uses onto clang's builtins
        $shim = Join-Path $work 'cint-shim'
        New-Item -ItemType Directory -Force $shim | Out-Null
        @(
            '#pragma once',
            '#define complex _Complex',
            '#define _Complex_I (__extension__ 1.0iF)',
            '#define I _Complex_I',
            '#define creal(z) __builtin_creal(z)',
            '#define cimag(z) __builtin_cimag(z)',
            '#define conj(z) __builtin_conj(z)'
        ) | Set-Content -Encoding ascii (Join-Path $shim 'complex.h')
        Invoke-CMakeBuild 'libcint' $cintSource (Join-Path $work 'libcint-build') $cintPrefix @(
            "-DCMAKE_C_FLAGS=-imsvc $($shim -replace '\\', '/')", "-DCMAKE_PROJECT_INCLUDE=$crtNeutral",
            '-DBUILD_SHARED_LIBS=OFF', '-DENABLE_STATIC=ON', '-DWITH_FORTRAN=OFF', '-DWITH_CINT2_INTERFACE=OFF',
            '-DWITH_F12=ON')
        $members = dumpbin /nologo /linkermember:1 (Join-Path $cintPrefix 'lib\cint.lib')
        foreach ($symbol in $libcintSymbols) {
            if (-not ($members | Where-Object { $_.TrimEnd().EndsWith(" $symbol") })) { throw "libcint does not define $symbol" }
        }
        New-Item -ItemType File "$cintPrefix.done" | Out-Null
    }
    $versions += "libcint $libcintVersion (F12; clang-cl)"

    # ---- Install ----------------------------------------------------------------------------------
    Write-Step "Installing to $dest"
    if (Test-Path $dest) { Remove-Item -Recurse -Force $dest }
    New-Item -ItemType Directory -Force "$dest\include", "$dest\lib", "$dest\share\licenses" | Out-Null
    $libs = @{ 'xc.lib' = $libxcPrefix; 'openblas.lib' = $openblasPrefix; 'cint.lib' = $cintPrefix }
    foreach ($entry in $libs.GetEnumerator()) {
        $lib = Join-Path $entry.Value "lib\$($entry.Key)"
        if (-not (Test-Path $lib)) { throw "$lib was not built" }
        Copy-Item $lib "$dest\lib"
    }
    Copy-Item -Recurse "$libxcPrefix\include\libxc" "$dest\include"
    Copy-Item -Recurse "$openblasPrefix\include\openblas" "$dest\include"
    Copy-Item "$cintPrefix\include\*.h" "$dest\include"
    $licenses = [ordered]@{
        libxc    = Join-Path $work 'src\libxc\COPYING'
        openblas = Join-Path $work 'src\openblas\LICENSE'
        libcint  = Join-Path $cintSource 'LICENSE'
    }
    foreach ($entry in $licenses.GetEnumerator()) {
        New-Item -ItemType Directory -Force "$dest\share\licenses\$($entry.Key)" | Out-Null
        Copy-Item $entry.Value "$dest\share\licenses\$($entry.Key)"
    }
    $versions | Set-Content -Encoding utf8 "$dest\packages.txt"
    $completed = $true
    Write-Step "SCESS's dependencies ($Arch) installed to $dest"
}
finally {
    Restore-Environment
    if ($completed -and -not $KeepWork) { Remove-Item -Recurse -Force $work -ErrorAction SilentlyContinue }
    elseif (-not $completed) { Write-Host "The work folder $work is kept: run the script again to continue." }
}
