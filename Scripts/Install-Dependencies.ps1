# Builds SCESS's quantum chemistry libraries for Windows from source with clang-cl, as static
# libraries (vcpkg has none of them, except OpenBLAS without LAPACK):
#
#   libint2    Gaussian integrals                 v2.13.1, generated here up to angular momentum 5
#   Libxc      exchange-correlation functionals   v7.1.2
#   OpenBLAS   BLAS, LAPACK and LAPACKE           v0.3.34, LAPACK from its C translation (no Fortran)
#   libcint    spinor integrals (Dirac-HF)        the version pinned in Scripts/Build_libcint.sh
#
# Everything is compiled with clang-cl, the Visual Studio component "C++ Clang Compiler for Windows"
# (Microsoft.VisualStudio.Component.VC.Llvm.Clang), as SCESS itself and Dahlia are.
#
# libint2 is a library generator: its compiler (build_libint) writes the integral code for the
# chosen operators and angular momenta, which is then compiled. The generator needs GMP and Boost:
# they are built with vcpkg (Dahlia's checkout) and the clang-cl triplet of the building machine
# (cmake/triplets/<arch>-windows-clangcl.cmake), and only the generator uses them. The generator is
# a build tool: it is always built for the building machine (ARM64 on an ARM64 machine, also when
# the libraries are for x64), and the source it writes is the same for every architecture.
# libint2's source needs a few changes to build with clang-cl: see Get-LibintSource below.
#
# -Arch X64 builds x64 libraries for CPUs with AVX2 (/arch:AVX2; OpenBLAS's Haswell kernels). On an
# ARM64 machine the native ARM64 clang-cl cross-compiles them.
#
# The libraries are built without a default C runtime (/Zl), so Debug and Release builds of SCESS
# can both link them: the program supplies its own runtime.
#
#   C:\SCESSDeps\<Arch>\include        libint2, libxc, openblas and libcint headers
#   C:\SCESSDeps\<Arch>\lib            int2.lib, xc.lib, openblas.lib, cint.lib
#   C:\SCESSDeps\<Arch>\share\licenses Licences
#   C:\SCESSDeps\<Arch>\packages.txt   Installed versions
#
# cmake.ps1 finds them through SCESS_DEPS_DIR (default C:\SCESSDeps\<Arch>). Needs Visual Studio with
# the MSVC build tools for the architecture (and for this machine's) and its Clang component, CMake, git, and Dahlia's source checkout (for
# its vcpkg; or set VCPKG_ROOT). No administrator rights. Everything takes about an hour on 6 cores
# (GMP for the generator 25 minutes, OpenBLAS 15, generating and compiling libint2 15); the work folder (C:\SCESSDeps\work-<Arch>) is kept if the script fails, and finished
# steps are not repeated when it is run again. It is removed once everything is installed.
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
# libint2's generator runs here, so it and its GMP and Boost are built for this machine
$generatorTriplet = "$hostVsArch-windows-clangcl"
$tripletDir = Join-Path $RepoRoot 'cmake\triplets'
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
$libintVersion = '2.13.1'
$libintUrl = "https://github.com/evaleev/libint/archive/refs/tags/v$libintVersion.tar.gz"
$libintSha256 = '9651705C79F77418EF0230AAFC0CF1B71B17C1C89E413EE0E5EE7818650CE978'
$libxcVersion = '7.1.2'
$libxcUrl = "https://gitlab.com/libxc/libxc/-/archive/$libxcVersion/libxc-$libxcVersion.tar.gz"
$libxcSha256 = 'C517CE61820EA8114664A4280B6A6BC74A4F22F1FD1EA4DDECD6DF0CAEEAE4F4'
$openblasVersion = '0.3.34'
$openblasUrl = "https://github.com/OpenMathLib/OpenBLAS/releases/download/v$openblasVersion/OpenBLAS-$openblasVersion.tar.gz"
$openblasSha256 = 'CD7E129868320CC2D033AFA920E31202DFE0B8066A5B66661900CCC0F197DFED'
# libcint: the version PySCF 2.14 bundles, as Scripts/Build_libcint.sh
$libcintVersion = 'v6.1.3'
$libcintSymbols = @('int2e_spinor', 'int2e_spsp1_spinor', 'int2e_spsp1spsp2_spinor', 'int1e_spnucsp_spinor',
                    'CINTc2s_ket_spinor_sf1')

# libint2: what SCESS uses. One-body integrals (overlap, kinetic, nuclear, multipoles) and
# electron repulsion integrals (also the Gaussian-geminal ones of the explicitly correlated methods)
# with first derivatives for gradients; no 2- and 3-centre ERIs.
$libintOptions = @(
    '-DLIBINT2_MAX_AM=5', '-DLIBINT2_ERI_MAX_AM=5;4',
    '-DLIBINT2_ENABLE_ONEBODY=1', '-DLIBINT2_ENABLE_ERI=1',
    '-DLIBINT2_ENABLE_ERI3=-1', '-DLIBINT2_ENABLE_ERI2=-1', '-DLIBINT2_ENABLE_G12=-1',
    '-DLIBINT2_SHGAUSS_ORDERING=standard', '-DLIBINT2_CARTGAUSS_ORDERING=standard'
)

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

$vcpkgRoot = if ($env:VCPKG_ROOT) { $env:VCPKG_ROOT } else {
    $dahliaSource = if ($env:DAHLIA_SOURCE_DIR) { $env:DAHLIA_SOURCE_DIR } else { Join-Path (Split-Path $RepoRoot) 'Dahlia' }
    Join-Path $dahliaSource 'Libraries\vcpkg'
}
if (-not (Test-Path (Join-Path $vcpkgRoot 'bootstrap-vcpkg.bat'))) {
    throw "vcpkg not found in $vcpkgRoot. Check out Dahlia beside SCESS with its submodules, or set " +
          'DAHLIA_SOURCE_DIR or VCPKG_ROOT.'
}
$eigenSource = Join-Path $RepoRoot 'Libraries\Eigen'
if (-not (Test-Path (Join-Path $eigenSource 'CMakeLists.txt'))) {
    throw "Eigen not found in ${eigenSource}: run git submodule update --init --recursive."
}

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

# libint2's source, changed to build with clang-cl:
#   - its basis set files (*.g94) are left out: some names (6-311g**.g94) are not valid on Windows,
#     others are symbolic links, and SCESS gives libint2 its own shells. The step exporting the
#     generated library copies some of them: only those that exist.
#   - tar does not decode one header's UTF-8 name (comp_1_<sigma>pV<sigma>p_1.h), so it is renamed
#   - the generator's class_name() demangles with GCC's <cxxabi.h>: with MSVC's ABI it returns
#     typeid's name, which is already readable (it is only printed in debug output)
#   - the generator assumes a 64-bit long in the keys of numeric constants, which made it write
#     wrong code on Windows (see below). MSYS2's libint2 has the same fault.
function Get-LibintSource {
    $dir = Get-Source 'libint' $libintUrl $libintSha256 @('*.g94')
    if (Test-Path "$dir.patched") { return $dir }
    $generatorDir = Join-Path $dir 'src\bin\libint'
    $sigma = [string][char]0x03C3
    $header = "comp_1_${sigma}pV${sigma}p_1.h"
    if (-not (Test-Path -LiteralPath (Join-Path $generatorDir $header))) {
        $mangled = @(Get-ChildItem -LiteralPath $generatorDir -Filter 'comp_1_*pV*p_1.h' |
            Where-Object { $_.Name -match '[^\x20-\x7E]' })
        if ($mangled.Count -ne 1) { throw "Cannot find libint's $header in $generatorDir" }
        Rename-Item -LiteralPath $mangled[0].FullName $header
    }
    $util = Join-Path $generatorDir 'util.h'
    $text = [IO.File]::ReadAllText($util)
    $edits = [ordered]@{
        "#include <cxxabi.h>`n" = "#ifndef _MSC_VER`n#include <cxxabi.h>`n#endif`n"
        "std::string class_name(T* ptr = nullptr) {`n" =
            "std::string class_name(T* ptr = nullptr) {`n#ifdef _MSC_VER`n  return ptr == nullptr ? typeid(T).name() : typeid(ptr).name();`n#else`n"
        "return status == 0 ? result.get() : `"unknown`";`n" = "return status == 0 ? result.get() : `"unknown`";`n#endif`n"
    }
    foreach ($edit in $edits.GetEnumerator()) {
        if (-not $text.Contains($edit.Key)) { throw "Unexpected libint $libintVersion $util" }
        $text = $text.Replace($edit.Key, $edit.Value)
    }
    [IO.File]::WriteAllText($util, $text)
    # A compile-time constant's key (by which the generator merges equal vertices of its graph) is its
    # double's bits read as an unsigned long, which has 32 bits on Windows: the high half, all that
    # differs between 0.5, 1 and 2, was lost, so such constants were merged and the generated code was
    # wrong (kinetic energy integrals twice the right value for s functions). All 64 bits are used.
    $entity = Join-Path $generatorDir 'entity.h'
    $text = [IO.File]::ReadAllText($entity)
    $old = "return static_cast<typename DGVertex::KeyReturnType>(`n          *reinterpret_cast<const unsigned long*>(&value_));"
    if (-not $text.Contains($old)) { throw "Unexpected libint $libintVersion $entity" }
    [IO.File]::WriteAllText($entity, $text.Replace($old,
        "return KeyTypes::cast<unsigned long long>(`n          *reinterpret_cast<const unsigned long long*>(&value_));"))
    # The exported library source gets copies of some basis set files, which are left out here
    $populate = Join-Path $dir 'src\lib\libint\populate.cmake'
    $text = [IO.File]::ReadAllText($populate)
    $pattern = 'file\(\s*COPY_FILE\s*("[^"]+")\s*("[^"]+")\s*\)'
    if (-not [regex]::IsMatch($text, $pattern)) { throw "Unexpected libint $libintVersion $populate" }
    [IO.File]::WriteAllText($populate, [regex]::Replace($text, $pattern, 'if(EXISTS $1)
  file(COPY_FILE $1 $2)
endif()'))
    New-Item -ItemType File "$dir.patched" | Out-Null
    return $dir
}

# Configures, builds and installs a CMake project with clang-cl (Release, Ninja). -ForHost builds
# for this machine (libint2's generator), otherwise for the target architecture.
function Invoke-CMakeBuild([string]$name, [string]$source, [string]$build, [string]$prefix,
                           [string[]]$options, [string[]]$targets = @(), [switch]$ForHost) {
    $log = Join-Path $work "$name.log"
    Write-Step "Building $name (log: $log)"
    $archOptions = if ($ForHost) { @() } else { $targetOptions }
    Invoke-Native $cmake (@('-S', $source, '-B', $build, '-G', 'Ninja', '-DCMAKE_BUILD_TYPE=Release',
        '-DCMAKE_C_COMPILER=clang-cl', '-DCMAKE_CXX_COMPILER=clang-cl',
        "-DCMAKE_INSTALL_PREFIX=$prefix") + $archOptions + $options) -Log $log
    $buildArgs = @('--build', $build, '--parallel', $Jobs)
    if ($targets) { $buildArgs += @('--target') + $targets }
    Invoke-Native $cmake $buildArgs -Log $log
    if ($prefix) { Invoke-Native $cmake @('--install', $build) -Log $log }
}

New-Item -ItemType Directory -Force $work | Out-Null
$completed = $false
try {
    # libint2's generator and what it needs are built for this machine first
    Enter-DevShell $hostVsArch

    # Compiled without a default C runtime (/Zl): CMake's compiler checks link programs, which need
    # one, so this is added after project() through CMAKE_PROJECT_INCLUDE. C++ objects would also
    # record MSVC's runtime and iterator debug level (#pragma detect_mismatch) for the linker to
    # check: libint2's library has no C++ standard library types in its interface, so that is off.
    # The target's architecture flags (x64: /arch:AVX2) are added there too.
    $crtNeutral = (Join-Path $work 'CrtNeutral.cmake') -replace '\\', '/'
    @(
        'add_compile_options(/Zl)',
        'add_compile_definitions(_ALLOW_ITERATOR_DEBUG_LEVEL_MISMATCH _ALLOW_RUNTIME_LIBRARY_MISMATCH)'
    ) + @($archFlags | ForEach-Object { "add_compile_options($_)" }) | Set-Content -Encoding ascii $crtNeutral

    $stage = Join-Path $work 'stage' # every library's install prefix
    $versions = @()

    # ---- GMP and Boost for libint2's generator (vcpkg) --------------------------------------------
    $vcpkgExe = Join-Path $vcpkgRoot 'vcpkg.exe'
    if (-not (Test-Path $vcpkgExe)) {
        Write-Step 'Bootstrapping vcpkg'
        Invoke-Native (Join-Path $vcpkgRoot 'bootstrap-vcpkg.bat') @('-disableMetrics')
    }
    $vcpkgDir = Join-Path $work 'vcpkg'
    $vcpkgInstalled = Join-Path $vcpkgDir 'installed'
    $generatorPrefix = Join-Path $vcpkgInstalled $generatorTriplet
    if (-not (Test-Path "$vcpkgDir.done")) {
        Write-Step "Building GMP and Boost for libint2's generator with vcpkg ($generatorTriplet; log: $vcpkgDir.log)"
        New-Item -ItemType Directory -Force $vcpkgDir | Out-Null
        $baseline = (Get-Content -Raw (Join-Path $RepoRoot 'vcpkg.json') | ConvertFrom-Json).'builtin-baseline'
        [ordered]@{
            name               = 'scess-libint-generator'
            version            = '1.0.0'
            'builtin-baseline' = $baseline
            dependencies       = @('gmp', 'boost-headers', 'boost-bind', 'boost-container', 'boost-mpl',
                                   'boost-preprocessor', 'boost-tuple', 'boost-type-traits')
        } | ConvertTo-Json | Set-Content -Encoding ascii (Join-Path $vcpkgDir 'vcpkg.json')
        $env:VCPKG_DISABLE_METRICS = '1'
        Invoke-Native $vcpkgExe @('install', "--x-manifest-root=$vcpkgDir", "--x-install-root=$vcpkgInstalled",
            "--overlay-triplets=$tripletDir", "--triplet=$generatorTriplet", "--host-triplet=$generatorTriplet") -Log "$vcpkgDir.log"
        New-Item -ItemType File "$vcpkgDir.done" | Out-Null
    }

    # ---- Eigen (libint2's C++ interface; SCESS's own copy) ----------------------------------------
    $eigenPrefix = Join-Path $work 'eigen'
    if (-not (Test-Path "$eigenPrefix.done")) {
        Invoke-CMakeBuild 'eigen' $eigenSource (Join-Path $work 'eigen-build') $eigenPrefix @(
            '-DBUILD_TESTING=OFF', '-DEIGEN_BUILD_DOC=OFF', '-DEIGEN_BUILD_BLAS=OFF', '-DEIGEN_BUILD_LAPACK=OFF') -ForHost
        New-Item -ItemType File "$eigenPrefix.done" | Out-Null
    }
    $prefixPath = "$($generatorPrefix -replace '\\', '/');$($eigenPrefix -replace '\\', '/')"

    # ---- libint2: the generator, and the library source it writes ---------------------------------
    $libintSource = Get-LibintSource
    $libintGenBuild = Join-Path $work 'libint-generator'
    $export = Get-ChildItem $libintGenBuild -Filter "libint-$libintVersion*.tgz" -ErrorAction SilentlyContinue | Select-Object -First 1
    if (-not $export) {
        # The generator uses POSIX functions MSVC's runtime names differently (random, srandom), and
        # libint's check for posix_memalign (which its headers map to _aligned_malloc) fails here
        $compat = Join-Path $work 'libint-msvc-compat.h'
        @(
            '#pragma once',
            '// Added by SCESS''s Scripts/Install-Dependencies.ps1: POSIX functions libint''s generator uses',
            '#ifdef _MSC_VER',
            '#include <cstdlib>',
            '#include <string>',
            'inline long random() { return std::rand(); }',
            'inline void srandom(unsigned int seed) { std::srand(seed); }',
            '#endif'
        ) | Set-Content -Encoding ascii $compat
        Invoke-CMakeBuild 'libint-generator' $libintSource $libintGenBuild '' (@(
            "-DCMAKE_PREFIX_PATH=$prefixPath", "-DMultiprecision_ROOT=$($generatorPrefix -replace '\\', '/')",
            "-DCMAKE_CXX_FLAGS_INIT=/FI$($compat -replace '\\', '/')", '-DHAVE_POSIX_MEMALIGN=1',
            '-DLIBINT2_ENABLE_MPFR=OFF', '-DBUILD_SHARED_LIBS=OFF', '-DBUILD_TESTING=OFF',
            '-DLIBINT2_REQUIRE_CXX_API_COMPILED=OFF') + $libintOptions) @('libint-library-export') -ForHost
        $export = Get-ChildItem $libintGenBuild -Filter "libint-$libintVersion*.tgz" | Select-Object -First 1
        if (-not $export) { throw "libint2's generator did not export the library source in $libintGenBuild" }
    }

    # The libraries are built for the target architecture
    if ($vsArch -ne $hostVsArch) { Enter-DevShell $vsArch }

    # ---- libint2: the library ---------------------------------------------------------------------
    $libintPrefix = Join-Path $stage 'libint'
    if (-not (Test-Path "$libintPrefix.done")) {
        $librarySource = Join-Path $work 'src\libint-library'
        if (Test-Path $librarySource) { Remove-Item -Recurse -Force $librarySource }
        New-Item -ItemType Directory -Force $librarySource | Out-Null
        Invoke-Native $tar @('-x', '-f', $export.FullName, '-C', $librarySource, '--strip-components', '1')
        Invoke-CMakeBuild 'libint-library' $librarySource (Join-Path $work 'libint-library-build') $libintPrefix @(
            "-DCMAKE_PREFIX_PATH=$prefixPath", "-DCMAKE_PROJECT_INCLUDE=$crtNeutral",
            '-DBUILD_SHARED_LIBS=OFF', '-DBUILD_TESTING=OFF', '-DLIBINT2_ENABLE_MPFR=OFF',
            '-DLIBINT2_REQUIRE_CXX_API=ON', '-DLIBINT2_REQUIRE_CXX_API_COMPILED=OFF') @('int-static')
        New-Item -ItemType File "$libintPrefix.done" | Out-Null
    }
    $versions += "libint2 $libintVersion (maximum angular momentum 5; clang-cl)"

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
            '-DBUILD_SHARED_LIBS=OFF', '-DENABLE_STATIC=ON', '-DWITH_FORTRAN=OFF', '-DWITH_CINT2_INTERFACE=OFF')
        $members = dumpbin /nologo /linkermember:1 (Join-Path $cintPrefix 'lib\cint.lib')
        foreach ($symbol in $libcintSymbols) {
            if (-not ($members | Where-Object { $_.TrimEnd().EndsWith(" $symbol") })) { throw "libcint does not define $symbol" }
        }
        New-Item -ItemType File "$cintPrefix.done" | Out-Null
    }
    $versions += "libcint $libcintVersion (clang-cl)"

    # ---- Install ----------------------------------------------------------------------------------
    Write-Step "Installing to $dest"
    if (Test-Path $dest) { Remove-Item -Recurse -Force $dest }
    New-Item -ItemType Directory -Force "$dest\include", "$dest\lib", "$dest\share\licenses" | Out-Null
    $libs = @{ 'int2.lib' = $libintPrefix; 'xc.lib' = $libxcPrefix; 'openblas.lib' = $openblasPrefix; 'cint.lib' = $cintPrefix }
    foreach ($entry in $libs.GetEnumerator()) {
        $lib = Join-Path $entry.Value "lib\$($entry.Key)"
        if (-not (Test-Path $lib)) { throw "$lib was not built" }
        Copy-Item $lib "$dest\lib"
    }
    Copy-Item -Recurse "$libintPrefix\include\*" "$dest\include"
    Copy-Item -Recurse "$libxcPrefix\include\libxc" "$dest\include"
    Copy-Item -Recurse "$openblasPrefix\include\openblas" "$dest\include"
    Copy-Item "$cintPrefix\include\*.h" "$dest\include"
    $licenses = [ordered]@{
        libint2  = Join-Path $libintSource 'LICENSE'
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
