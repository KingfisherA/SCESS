# CMake wrapper for Windows. Runs cmake inside the Visual Studio ARM64 developer environment with
# SCESS's Windows dependencies set up; every argument is passed through to cmake.
#
#   ./cmake.ps1 -S . -B build                          # configure (Release, the default)
#   ./cmake.ps1 -S . -B build-debug "-DCMAKE_BUILD_TYPE=Debug"
#   ./cmake.ps1 --build ./build                        # build
#   ./cmake.ps1 -S . -B build -DSCESS_USE_MESA=ON      # run the viewer's OpenGL on Mesa llvmpipe
#
# SCESS builds against an installed Dahlia (cmake --install of Dahlia), found through the
# DAHLIA_INSTALL_DIR environment variable. If it is not set, ..\Dahlia\install is used (Dahlia
# checked out beside this repository and installed with its own ./cmake.ps1 --install ./build).
#
# Before running cmake it:
#   - enters the VS developer environment for ARM64 (clang-cl, lld-link, ninja on PATH)
#   - sets VULKAN_SDK to the LunarG SDK whose version Dahlia pins
#     (Dahlia's Scripts/VulkanSDKVersion.txt and Scripts/Install-VulkanSDK.ps1) and puts its Bin
#     (glslc) on PATH
#   - fetches SCESS's git submodules (Libraries) if they are missing
#   - sets VCPKG_ROOT to Dahlia's vcpkg checkout (Dahlia's Libraries/vcpkg) unless already set, and
#     bootstraps it if needed. vcpkg.json here pins the same baseline as Dahlia's, so glm and Boost
#     match the ones Dahlia was built with.
#   - checks that libint2, Libxc, OpenBLAS and libcint are installed in SCESS_DEPS_DIR
#     (Scripts/Install-Dependencies.ps1)
#   - sets DH_MESA_DIR to Mesa's software renderers (Dahlia's Scripts/Install-Mesa.ps1), for
#     -DSCESS_USE_MESA=ON
#   - when configuring, adds -G Ninja, clang-cl as the compiler, the vcpkg toolchain and the
#     arm64-windows-clangcl triplet (cmake/triplets: static libraries, the DLL C runtime, built
#     with clang-cl), -DSCESS_DAHLIA_INSTALL_DIR and -DSCESS_DEPS_DIR unless they were given.
#     Everything is compiled with clang-cl, VS's "C++ Clang Compiler for Windows" component: SCESS,
#     its vcpkg libraries and those of Scripts/Install-Dependencies.ps1, and Dahlia (its own
#     cmake.ps1). MSVC's own compiler would also need over 13 GB of memory for libint2's engine
#     header (its Boost.Preprocessor dispatch), in every source using it.
#
# Environment variables it reads:
#   DAHLIA_INSTALL_DIR  the installed Dahlia (default: ..\Dahlia\install)
#   DAHLIA_SOURCE_DIR   Dahlia's source checkout, for its scripts and vcpkg (default: the install's
#                       parent folder)
#   VCPKG_ROOT          a vcpkg checkout to use instead of Dahlia's
#   SCESS_DEPS_DIR      SCESS's other dependencies (default: C:\SCESSDeps\ARM64)
#
# The calling shell's environment is restored afterwards.
#
# Quote -D arguments whose values contain '.' or ',' ("-DFOO=a.b"); PowerShell splits them
# otherwise. PowerShell also removes a bare --, so quote it to pass arguments to the build tool:
#   ./cmake.ps1 --build ./build '--' -k 0

$ErrorActionPreference = 'Stop'

# Only ARM64 for now, as Dahlia. x64 will use x64 / x64-windows-static-md / the -X64 Vulkan SDK.
$Arch = 'arm64'
$VcpkgTriplet = 'arm64-windows-clangcl'
$VcpkgHostTriplet = 'arm64-windows-clangcl'
$VulkanSdkArch = 'ARM64'

$Root = $PSScriptRoot
$CMakeArgs = @($args)

# Use the CMake on PATH now, before the VS environment prepends its own bundled copy, so configure
# and build always run the same CMake.
$CMakeExe = (Get-Command cmake -CommandType Application -ErrorAction SilentlyContinue |
    Select-Object -First 1).Source

$savedEnv = @{}
Get-ChildItem env: | ForEach-Object { $savedEnv[$_.Name] = $_.Value }
$savedLocation = Get-Location

function Restore-Environment {
    foreach ($name in @(Get-ChildItem env: | ForEach-Object Name)) {
        if (-not $savedEnv.ContainsKey($name)) {
            Remove-Item "env:$name" -ErrorAction SilentlyContinue
        }
    }
    foreach ($entry in $savedEnv.GetEnumerator()) {
        Set-Item "env:$($entry.Key)" $entry.Value
    }
}

# Runs a native command. With 'Stop', Windows PowerShell 5.1 turns a native command's stderr output
# into a terminating error when the caller redirects it (2>&1), e.g. on the first CMake warning.
function Invoke-Native([string]$exe, [object[]]$arguments) {
    $ErrorActionPreference = 'Continue'
    & $exe @arguments
}

function Enter-DevShell {
    if ($env:VSCMD_ARG_TGT_ARCH -eq $Arch -and (Get-Command cl.exe -ErrorAction SilentlyContinue)) {
        return # Already in an ARM64 developer environment
    }
    $vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe'
    if (-not (Test-Path $vswhere)) {
        throw 'Visual Studio is not installed (vswhere.exe not found).'
    }
    $vs = & $vswhere -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.ARM64 `
        -format json | ConvertFrom-Json | Select-Object -First 1
    if (-not $vs) {
        throw 'No Visual Studio installation with the MSVC ARM64 build tools ' +
              '(Microsoft.VisualStudio.Component.VC.Tools.ARM64) was found.'
    }
    # VsDevCmd's own scripts call vswhere.exe from PATH
    $env:PATH = "$(Split-Path $vswhere);$env:PATH"
    Import-Module (Join-Path $vs.installationPath 'Common7\Tools\Microsoft.VisualStudio.DevShell.dll')
    Enter-VsDevShell -VsInstanceId $vs.instanceId -SkipAutomaticLocation `
        -DevCmdArguments "-arch=$Arch -host_arch=$Arch -no_logo" | Out-Null
}

function Test-ConfigureCommand {
    if ($CMakeArgs.Count -eq 0) { return $false }
    $first = [string]$CMakeArgs[0]
    $modes = @('--build', '--install', '--open', '-E', '-P', '--help', '-h', '/?', '--version',
               '--find-package', '--workflow', '--list-presets')
    return -not ($modes | Where-Object { $first -eq $_ -or $first.StartsWith("$_=") })
}

function Test-HasArg([string]$pattern) {
    return [bool]($CMakeArgs | Where-Object { [string]$_ -match $pattern })
}

try {
    # ---- Dahlia -----------------------------------------------------------------------------------
    if (-not $env:DAHLIA_INSTALL_DIR) {
        $env:DAHLIA_INSTALL_DIR = Join-Path (Split-Path $Root) 'Dahlia\install'
    }
    $dahliaInstall = [System.IO.Path]::GetFullPath($env:DAHLIA_INSTALL_DIR)
    $env:DAHLIA_INSTALL_DIR = $dahliaInstall
    if (-not (Test-Path (Join-Path $dahliaInstall 'lib\cmake\Dahlia\DahliaConfig.cmake'))) {
        throw "Dahlia is not installed in $dahliaInstall. Install it with Dahlia's " +
              "'./cmake.ps1 --install ./build', or set DAHLIA_INSTALL_DIR to where it is installed."
    }
    $dahliaSource = if ($env:DAHLIA_SOURCE_DIR) { $env:DAHLIA_SOURCE_DIR } else { Split-Path $dahliaInstall }
    $dahliaSource = [System.IO.Path]::GetFullPath($dahliaSource)

    # ---- SCESS's submodules (Libraries) -----------------------------------------------------------
    if (-not (Test-Path (Join-Path $Root 'Libraries\Eigen\Eigen')) -or
        -not (Test-Path (Join-Path $Root 'Libraries\ImPlot\implot.h'))) {
        Write-Host '-- cmake.ps1: fetching git submodules'
        Invoke-Native git @('-C', $Root, 'submodule', 'update', '--init', '--recursive')
        if ($LASTEXITCODE -ne 0) { throw 'git submodule update failed' }
    }

    # ---- vcpkg ------------------------------------------------------------------------------------
    $vcpkgRoot = if ($env:VCPKG_ROOT) { $env:VCPKG_ROOT } else { Join-Path $dahliaSource 'Libraries\vcpkg' }
    if (-not (Test-Path (Join-Path $vcpkgRoot 'bootstrap-vcpkg.bat'))) {
        throw "vcpkg not found in $vcpkgRoot. Fetch Dahlia's submodules (git submodule update " +
              "--init --recursive in $dahliaSource), or set VCPKG_ROOT or DAHLIA_SOURCE_DIR."
    }
    if (-not (Test-Path (Join-Path $vcpkgRoot 'vcpkg.exe'))) {
        Write-Host '-- cmake.ps1: bootstrapping vcpkg'
        Invoke-Native (Join-Path $vcpkgRoot 'bootstrap-vcpkg.bat') @('-disableMetrics')
        if ($LASTEXITCODE -ne 0) { throw 'bootstrap-vcpkg.bat failed' }
    }

    # ---- Visual Studio developer environment ------------------------------------------------------
    Enter-DevShell
    if (-not $CMakeExe) {
        $CMakeExe = (Get-Command cmake -CommandType Application | Select-Object -First 1).Source
    }

    # ---- Windows specific environment -------------------------------------------------------------
    $vulkanVersionFile = Join-Path $dahliaSource 'Scripts\VulkanSDKVersion.txt'
    if (-not (Test-Path $vulkanVersionFile)) {
        throw "Cannot find Dahlia's $vulkanVersionFile. Set DAHLIA_SOURCE_DIR to Dahlia's source checkout."
    }
    $vulkanVersion = (Get-Content -Raw $vulkanVersionFile).Trim()
    $vulkanSdk = "C:\VulkanSDK\$vulkanVersion-$VulkanSdkArch"
    if (-not (Test-Path (Join-Path $vulkanSdk 'Bin\glslc.exe'))) {
        throw "Vulkan SDK $vulkanVersion ($VulkanSdkArch) not found in $vulkanSdk. " +
              "Install it from an elevated PowerShell with Dahlia's Scripts\Install-VulkanSDK.ps1"
    }
    $env:VULKAN_SDK = $vulkanSdk
    $env:PATH = "$vulkanSdk\Bin;$env:PATH"

    $env:VCPKG_ROOT = $vcpkgRoot
    $env:VCPKG_DEFAULT_TRIPLET = $VcpkgTriplet
    $env:VCPKG_DEFAULT_HOST_TRIPLET = $VcpkgHostTriplet
    $env:VCPKG_DISABLE_METRICS = '1'

    # Mesa software rendering (Dahlia's Scripts/Install-Mesa.ps1), used with -DSCESS_USE_MESA=ON
    $env:DH_MESA_DIR = "C:\Mesa\$VulkanSdkArch"

    # libint2, Libxc, OpenBLAS and libcint (Scripts/Install-Dependencies.ps1)
    $depsDir = if ($env:SCESS_DEPS_DIR) { $env:SCESS_DEPS_DIR } else { "C:\SCESSDeps\$VulkanSdkArch" }
    $depsDir = [System.IO.Path]::GetFullPath($depsDir)
    if (-not (Test-Path (Join-Path $depsDir 'lib\int2.lib'))) {
        throw "SCESS's dependencies are not installed in $depsDir. Install them with " +
              "Scripts\Install-Dependencies.ps1, or set SCESS_DEPS_DIR to where they are."
    }

    # ---- Configure defaults -----------------------------------------------------------------------
    if (Test-ConfigureCommand) {
        $extra = @()
        if (-not (Test-HasArg '^-G')) { $extra += '-G', 'Ninja' }
        if (-not (Test-HasArg '^-DCMAKE_C_COMPILER[:=]')) { $extra += '-DCMAKE_C_COMPILER=clang-cl' }
        if (-not (Test-HasArg '^-DCMAKE_CXX_COMPILER[:=]')) { $extra += '-DCMAKE_CXX_COMPILER=clang-cl' }
        if (-not (Test-HasArg '^-DCMAKE_TOOLCHAIN_FILE[:=]')) {
            $extra += "-DCMAKE_TOOLCHAIN_FILE=$vcpkgRoot\scripts\buildsystems\vcpkg.cmake"
        }
        if (-not (Test-HasArg '^-DVCPKG_TARGET_TRIPLET[:=]')) { $extra += "-DVCPKG_TARGET_TRIPLET=$VcpkgTriplet" }
        if (-not (Test-HasArg '^-DVCPKG_HOST_TRIPLET[:=]')) { $extra += "-DVCPKG_HOST_TRIPLET=$VcpkgHostTriplet" }
        if (-not (Test-HasArg '^-DVCPKG_OVERLAY_TRIPLETS[:=]')) { $extra += "-DVCPKG_OVERLAY_TRIPLETS=$Root\cmake\triplets" }
        if (-not (Test-HasArg '^-DSCESS_DAHLIA_INSTALL_DIR[:=]')) {
            $extra += "-DSCESS_DAHLIA_INSTALL_DIR=$($dahliaInstall -replace '\\', '/')"
        }
        if (-not (Test-HasArg '^-DSCESS_DEPS_DIR[:=]')) {
            $extra += "-DSCESS_DEPS_DIR=$($depsDir -replace '\\', '/')"
        }
        $CMakeArgs = $extra + $CMakeArgs
    }

    Set-Location $savedLocation
    Invoke-Native $CMakeExe $CMakeArgs
    $exitCode = $LASTEXITCODE
}
catch {
    Write-Host "cmake.ps1: $_" -ForegroundColor Red
    $exitCode = 1
}
finally {
    Restore-Environment
    Set-Location $savedLocation
}
exit $exitCode
