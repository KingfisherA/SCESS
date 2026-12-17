# Windows ARM64 port: summary

How SCESS was made to build and run on Windows ARM64 (December 2026), following Dahlia's port
(Dahlia's `WindowsPort.md`) and Space Visualiser's (its `WindowsPort.md`). Windows x64 is the next
step, after Dahlia's.

> **Since this port, SCESS uses libcint for every integral and no longer needs libint2.** The libint2 build described
> below has been removed from `Scripts/Install-Dependencies.ps1` and the CMake files; libcint is now built with its
> F12 integrals (`WITH_F12`). This document records the port as it was done.

## Toolchain and dependencies

| Piece | How |
|---|---|
| Compiler | **clang-cl** (VS 2026's C++ Clang Compiler for Windows component) and its `lld-link`, with MSVC 14.52's headers, C++ library and `/MD` runtime. **Everything** is compiled with it: SCESS, Dahlia, Space Visualiser, every vcpkg library and the quantum chemistry libraries. Why not MSVC's `cl`: see below |
| Generator | Ninja (the copy that ships with VS) |
| Dahlia | The installed package (`cmake --install` of Dahlia, Debug and Release side by side), found through `DAHLIA_INSTALL_DIR`, as Space Visualiser |
| vcpkg libraries | Dahlia's vcpkg checkout in manifest mode. `vcpkg.json` asks for Boost (Algorithm, Filesystem, Math, Preprocessor, Range), fmt and glm at the same baseline as Dahlia's, so Boost and glm match `Dahlia.dll`. Triplet `arm64-windows-clangcl` (below), the same as Dahlia's |
| libint2, Libxc, OpenBLAS, libcint | **Built from source** with clang-cl as static libraries by `Scripts/Install-Dependencies.ps1` (below) into `C:\SCESSDeps\ARM64`. No DLLs |
| Vulkan SDK | The version Dahlia pins (Dahlia's `Scripts/VulkanSDKVersion.txt`), for glslc |
| Software rendering | Mesa from Dahlia's `Scripts/Install-Mesa.ps1` (`C:\Mesa\ARM64`) |

## Why clang-cl

MSVC's compiler front end needs **over 13 GB** of memory, and 35 s, to compile a file that only
includes `libint2.hpp`, with or without optimisation: libint2's `engine.impl.h` builds its
operator dispatch with `BOOST_PP_LIST_FOR_EACH_PRODUCT`, which MSVC's conforming preprocessor
expands very expensively (its traditional preprocessor gets it wrong). About 25 of QuantumSCESS's
sources include it, so even a one-job build ran out of memory on a 12 GB VM (one `cl.exe` reached
10 GB). clang-cl compiles the same file in 13 s with 1.9 GB. libcint needs C99 `double complex`,
which `cl` does not have either. To keep one compiler throughout, Dahlia, Space Visualiser and all
the libraries are compiled with clang-cl too.

## The `arm64-windows-clangcl` vcpkg triplet

`cmake/triplets/` (the same files in Dahlia and Space Visualiser) has an overlay triplet that
`cmake.ps1` passes as `VCPKG_OVERLAY_TRIPLETS` and uses as both the target and the host triplet:
static libraries with the DLL C runtime (as `arm64-windows-static-md`), compiled with clang-cl.

- `VCPKG_LOAD_VCVARS_ENV ON`: vcpkg enters the VS developer environment for each port, which
  chainloaded toolchains do not get by default.
- `clang-cl-toolchain.cmake` (the chainloaded toolchain) finds `clang-cl.exe` in VS's
  `VC\Tools\Llvm\ARM64\bin`, then includes vcpkg's own `scripts/toolchains/windows.cmake` for the
  usual flags.
- Resource scripts are compiled with `rc.exe` and `CMAKE_NINJA_CMCLDEPS_RC OFF`. Otherwise
  CMake's Ninja generator preprocesses `.rc` files through the C compiler with `rc`'s flags,
  and clang-cl rejects `/c65001` (freetype's `ftver.rc`).

Changing the triplet changes vcpkg's ABI hash, so every port is rebuilt the first time (GMP, for
libint2's generator, takes about 25 minutes).

## `Scripts/Install-Dependencies.ps1`

Builds the quantum chemistry libraries that vcpkg does not have from source with clang-cl, as
static libraries, and installs them to `C:\SCESSDeps\ARM64` (`-InstallRoot`, `-Jobs`,
`-KeepWork`, `-Uninstall`). No administrator rights. It takes about an hour on 6 cores. Finished
steps are not repeated if it is run again after a failure.

| Library | Version | Notes |
|---|---|---|
| libint2 | 2.13.1 | Generated here up to angular momentum 5 (below) |
| Libxc | 7.1.2 | Target `xc` only |
| OpenBLAS | 0.3.34 | `TARGET=ARMV8`, no Fortran: LAPACK from its C translation (`C_LAPACK`) |
| libcint | v6.1.3 | The version `Scripts/Build_libcint.sh` pins |

Every source archive is checked against a pinned SHA-256.

- **No default C runtime (`/Zl`)**, so Debug (`/MDd`) and Release (`/MD`) builds of SCESS both
  link the same libraries; for libint2's C++ also `_ALLOW_ITERATOR_DEBUG_LEVEL_MISMATCH` and
  `_ALLOW_RUNTIME_LIBRARY_MISMATCH`. They are added through `CMAKE_PROJECT_INCLUDE`, after
  CMake's compiler checks, which must link a program. Only the library targets are built: the
  projects' own test programs cannot link without a runtime.
- **libint2** is a library generator, built in two stages:
  1. The generator (`build_libint`), which needs GMP and Boost, built with vcpkg and the same
     triplet, writes the integral code for SCESS's operators and exports it as a source tarball.
     Options: one-body and four-centre ERIs (and their geminal versions for F12) with first
     derivatives; no two- and three-centre ERIs; maximum angular momentum 5 (4 for ERI first
     derivatives); standard orderings. Generation takes about 3 minutes.
  2. That tarball is compiled into `int2.lib` (about 10,000 files, about 5 minutes on 3 jobs).
- **libint2's source changes** (in `Get-LibintSource`):
  - Its basis set files (`*.g94`) are not extracted: some names are not valid Windows file names
    and others are symbolic links. The export step copies only those that exist.
  - One header's UTF-8 name (`comp_1_σpVσp_1.h`) is renamed, because tar does not decode it.
  - The generator's `class_name()` uses GCC's `<cxxabi.h>`. With MSVC's ABI it returns
    `typeid`'s name instead.
  - **A generator bug that broke the integrals on Windows**, described below. MSYS2's prebuilt
    `libint2` has it too.
  - For the generator only: `random` and `srandom` come from a small force-included header, and
    `HAVE_POSIX_MEMALIGN` is set. libint's headers map `posix_memalign` to `_aligned_malloc`,
    but its check for the function fails on Windows.
- **libcint**: the Windows SDK's `<complex.h>` has no C99 complex, so the build puts a small
  `<complex.h>` first on the include path. It maps `complex`, `I`, `creal`, `cimag` and `conj`
  onto clang's builtins. The script checks that the library defines the spinor integrals DHF
  needs.

### The libint2 generator bug on Windows

The generator merges equal vertices of its computation graph by key. A compile-time constant's key
(`CTimeEntity::key()` in `src/bin/libint/entity.h`) is the constant's `double` bits read as an
`unsigned long`. That type is 64 bits on Linux and macOS, but 32 bits on Windows (LLP64), so only
the low half of the bits was kept. For 0.5, 1.0 and 2.0 the low half is zero: they got the same
key and were merged. The generated code was then wrong in places:

- The kinetic energy integrals of s functions were doubled.
- p functions got 2.0 instead of 2.5 on the diagonal.
- With d functions the overlap, nuclear attraction and ERIs were wrong too.
- Every SCF energy was far off.

The script reads all 64 bits (`unsigned long long`). After the change the integrals match SCESS's
own contracted Gaussian integrals to the test tolerances, and every SCF, MP2, CC, CI, F12 and
gradient test passes. MSYS2's `clangarm64` libint2 was built with the same fault.

The **maximum angular momentum is 5** (first derivatives up to 4), against 7 for the macOS build.
`BasisSet.cpp` already refuses basis sets beyond `LIBINT_MAX_AM`.

## `./cmake.ps1` wrapper

Adapted from Space Visualiser's. Every CMake command goes through it, and it passes its arguments
on to CMake. First it:

1. Sets `DAHLIA_INSTALL_DIR` to `..\Dahlia\install` unless it is set, and checks that Dahlia is
   installed there. `DAHLIA_SOURCE_DIR` (default: the install's parent) is where Dahlia's scripts
   and vcpkg are.
2. Fetches SCESS's submodules (`Libraries`) if they are missing, as Dahlia's does.
3. Sets `VCPKG_ROOT` to Dahlia's vcpkg unless it is set, and bootstraps it if needed.
4. Enters the ARM64 developer shell, sets `VULKAN_SDK` and puts its `Bin` on PATH.
5. Sets the vcpkg triplets and `DH_MESA_DIR`, and checks `SCESS_DEPS_DIR` (default
   `C:\SCESSDeps\ARM64`).
6. When configuring, adds `-G Ninja`, clang-cl as the C and C++ compiler, the vcpkg toolchain and
   triplets, `-DSCESS_DAHLIA_INSTALL_DIR` and `-DSCESS_DEPS_DIR`.

It restores the caller's environment afterwards and returns CMake's exit code.

```powershell
.\Scripts\Install-Dependencies.ps1
./cmake.ps1 -S . -B build [-DSCESS_USE_MESA=ON]      # Release
./cmake.ps1 --build ./build '--' -j 3                 # -j 3 on a 12 GB machine
./build/SCESS/SCESS.exe test
```

## CMake changes

- **Installed Dahlia everywhere** (macOS and Linux too), as Space Visualiser:
  `find_package(Dahlia CONFIG)` in `SCESS_DAHLIA_INSTALL_DIR` (from `DAHLIA_INSTALL_DIR`, default
  `../Dahlia/install`) replaces `add_subdirectory(../Dahlia)`, `SCESS_DAHLIA_DIR` and
  `DAHLIA_INCLUDE_DIR`. Targets are `Dahlia::Dahlia`, `Dahlia::ImGui` and `Dahlia::DahliaTools`;
  QuantumSCESS gets Dahlia's headers from `Dahlia::DahliaTools`. `cmake.sh` sets
  `DAHLIA_INSTALL_DIR`.
- **Release by default on Windows too**: CMake makes single configuration MSVC builds Debug in
  `project()`, before SCESS's own default, so `CMAKE_BUILD_TYPE` now defaults to Release before
  `project()`.
- **`cmake/SCESSWindowsDependencies.cmake`** (Windows): static imported targets for the libraries
  in `SCESS_DEPS_DIR`, with the names used elsewhere (`Libint2::cxx`, `Libxc::xc`,
  `libcint::cint`; OpenBLAS as `LAPACK_LIBRARIES` and `LIB_LAPACKE`). Other platforms keep their
  `find_package` calls.
- **`scess_target_defaults`** gains Dahlia's MSVC settings (`/utf-8 /Zc:__cplusplus
  /permissive- /wd4251 /wd4275`, `NOMINMAX`, `WIN32_LEAN_AND_MEAN`, `_CRT_SECURE_NO_WARNINGS`),
  plus `/bigobj` and `_USE_MATH_DEFINES`. `/Zc:preprocessor` is passed to `cl` only, because
  clang-cl's preprocessor already conforms.
- **QuantumSCESS.dll** exports everything (`WINDOWS_EXPORT_ALL_SYMBOLS`): the sources have no
  export annotations, and a Windows DLL exports nothing by default. That reads the symbols from the
  object files, which link-time optimised objects do not have, so `SCESS_LTO` is off on Windows.
- **Optimisation flags with clang-cl**: `-mcpu=native` (`SCESS_NATIVE_ARCH`) and
  `-fno-math-errno` are passed as `/clang:-mcpu=native` and `/clang:-fno-math-errno`.
- **No C++20 module scanning** (`CMAKE_CXX_SCAN_FOR_MODULES OFF`, every platform): SCESS has no
  modules, and the scan preprocesses every source a second time.
- **Runtime DLLs** (`scess_copy_runtime_dlls`): an always-run target copies `Dahlia.dll`
  (`Dahliad.dll` in Debug) and `QuantumSCESS.dll` next to `SCESS.exe` and `ViewerSCESS.exe` (the
  other libraries are static). It replaces the viewer's POST_BUILD copy, which Ninja skips when
  only a DLL changes.
- **`SCESS_USE_MESA` / `SCESS_MESA_DIR`** (Windows): copies Mesa's DLLs, minus its
  `vulkan-1.dll`, next to `ViewerSCESS.exe`. Turning it off removes `opengl32.dll` again.
- **ImGui**: the viewer and ImPlot link `Dahlia::ImGui` (ImPlot used to resolve ImGui from
  libDahlia), and the viewer calls `GRAPHICS_APP_INIT_IMGUI_CTX` in `OnInit`, as Space
  Visualiser, so the executable's ImGui uses Dahlia's context.
- **Icon**: `Scripts/MakeIco.ps1` (from Space Visualiser) makes `Assets/Icon/SCESS.ico` from
  `SCESS Icon.png`; `src/Viewer/Platform/ViewerSCESS.rc` embeds it in `ViewerSCESS.exe` as
  `GLFW_ICON`, for Explorer and for GLFW's title bar and taskbar icon.

## Source changes

- `Utilities/Profiler.cpp`: the peak memory comes from `GetProcessMemoryInfo` (peak working set)
  on Windows, which has no `getrusage`.
- `Tensor/TensorParallel.h`: the spin-wait uses MSVC's `__yield()` (ARM64) and `_mm_pause()`
  (x64) intrinsics; MSVC has no GCC inline assembly or `__builtin_ia32_pause`.
- `Viewer/Application/Application.cpp`: `GRAPHICS_APP_INIT_IMGUI_CTX` (above).
- `SCESS/TestsDensity.cpp`: closes the cube file before removing it (Windows does not remove an
  open file).

## Verification

On a Windows 11 ARM64 VM (6 cores, 12 GB), in December 2026, with clang-cl and lld-link:

- Dahlia, rebuilt from scratch with clang-cl and installed, Debug and Release.
- SCESS, Release, `-DSCESS_USE_MESA=ON`, built against it and against `C:\SCESSDeps\ARM64`.

| Test group (`SCESS.exe test [group]`) | Result |
|---|---|
| Regression: integrals against the CGF code, SCF, DFT, MP2, CC up to CCSDTQ, CI, F12, analytic gradients, GDIIS, DHF and Dirac-Coulomb correlation, QED, UFF, structure | 289 pass, 1 fail (Kr DHF, below) |
| `io` (file formats) | Crashes on the missing PDB files (below); with them skipped, 124 pass |
| `solvers` | 40 pass |
| `density` | 32 pass |
| `excited` | 118 pass |
| `cas` | 30 pass |

Viewer on llvmpipe (`SCESS_USE_MESA=ON`): `--opengl` runs on Mesa's llvmpipe (OpenGL 4.6), and
`--vulkan` on lavapipe (with `VK_ADD_DRIVER_FILES` set to Mesa's `lvp_icd.aarch64.json`).
Mesa's "ZINK: failed to choose pdev" message on start-up is harmless: it tries Zink first and
there is no hardware GPU.

**Build memory**: build with `'--' -j 3` on a 12 GB machine. Ninja's default (cores + 2) ran out
of memory (`LLVM ERROR: out of memory`) on the coupled cluster sources.

## Known issues / follow-ups

- **`Kr / cc-pVDZ E(DHF), Gaussian nucleus`** fails on every platform: its reference
  (`Kr_DZ_DHF_GAUSSIAN` in `Tests.cpp`) is still a placeholder `0.0`. SCESS gives -2786.3501962516.
- **The PDB test files are not in the repository**: `.gitignore` ignores `*.pdb` (meant for MSVC
  debug symbols), which also matches `Scripts/verification/formats/*.pdb` from `format_check.py`.
  `test io`, and so the full `test`, ends with an unhandled exception on a fresh clone, on every
  platform. Fix: add `!Scripts/verification/formats/*.pdb` to `.gitignore` and commit the files.
- **Fixed in the tests**: `TestsDensity.cpp` removed the cube file while it was still open, which
  Windows does not allow (`std::filesystem::remove` threw). It now closes it first.
- **macOS and Linux**: the switch to the installed Dahlia (`cmake.sh`, `ViewerSCESSApp`'s bundled
  libDahlia) has not been built there.
- **Maximum angular momentum 5**. Higher needs `LIBINT2_MAX_AM` raised in
  `Install-Dependencies.ps1`. The generated library grows quickly, and so do its compile time
  and memory.

## Windows x64 (December 2026)

Everything is compiled with clang-cl for **CPUs with AVX2** (`/arch:AVX2`). On the ARM64 VM the
native ARM64 clang-cl cross-compiles, and the x64 programs run under emulation.

```powershell
.\Scripts\Install-Dependencies.ps1 -Arch X64 -Jobs 4   # C:\SCESSDeps\X64, about 45 minutes
./cmake.ps1 -Arch x64 -S . -B build-x64                 # against ..\Dahlia\install-x64
./cmake.ps1 --build ./build-x64 '--' -j 2
```

- **`cmake.ps1 -Arch arm64|x64`**, as Dahlia's. For x64 it does the following:
  - enters the x64 developer environment;
  - uses Dahlia's x64 install, `C:\SCESSDeps\X64` and the `-X64` Vulkan SDK;
  - sets the compiler target and the `CMAKE_SYSTEM_*` variables when cross-compiling;
  - adds `/arch:AVX2` through `CFLAGS`/`CXXFLAGS`;
  - turns off `SCESS_NATIVE_ARCH`, because AVX2 replaces tuning for the building machine.

  `--build` reads the architecture from the build folder. The triplet `x64-windows-clangcl` (and
  its `clang-cl-x64-toolchain.cmake`) is a copy of Dahlia's.
- **`Install-Dependencies.ps1 -Arch X64`**:
  - **libint2's generator** is a build tool. It, and its GMP and Boost, are always built for the
    building machine (ARM64 here, with the `arm64-windows-clangcl` triplet). The source it
    writes is the same for every architecture.
  - **The four libraries are built for x64.** They are compiled with the native clang-cl and
    `CMAKE_{C,CXX,ASM}_COMPILER_TARGET=x86_64-pc-windows-msvc` (OpenBLAS's assembly kernels
    need the ASM target too), plus `CMAKE_SYSTEM_PROCESSOR=AMD64`.
  - **`/arch:AVX2`** is added in `CrtNeutral.cmake`, with `/Zl`.
  - **OpenBLAS** uses `TARGET=HASWELL`, its AVX2 kernels.
  - Every library is `x86_64` (`llvm-readobj`).
- **Build memory**: one coupled cluster source (`RCCSDT.cpp`) needs 3.7 GB with AVX2. Use `-j 2`
  on a 12 GB machine (`-j 3` ran out of memory).

Tests on the ARM64 VM, under x64 emulation (Release):

| Test group | Result |
|---|---|
| `solvers`, `density`, `cas`, `excited` | 40, 32, 30 and 118 pass, as ARM64 |
| `uff`, `structure` | 64 and 51 pass, as ARM64 |
| Regression (`test`) | Every check before the QED group passes. The only failure is Kr DHF's placeholder reference (above), as ARM64 |
| `qed` | 26 shown before an abort. The run ends with an uncaught `std::bad_alloc` in the HBr Dirac-Coulomb part (`MakeSpinorIntegrals`), so later output was lost from the buffer |
| `io` | Ends with the exception from the missing PDB files, as ARM64 |

The `std::bad_alloc` is the VM's memory, not wrong results. The VM has **no page file**, so only
the 11.7 GB of RAM can be committed, and about 6.5 GB of that is already in use. The `qed` group
peaks at 5.15 GB committed on ARM64, which just fits. On x64 it had reached 5.75 GB when the
allocation failed. Every energy computed before that matches the references. The same HBr
calculation from the command line (`SCESS DC_MP2 hbr.xyz x2c-SVPall --qed-vp uehling --qed-se fg`)
completes, with DC-MP2 matching the reference. A page file, or more memory, should let the whole
group run.

The viewer was not run on x64: x64 Mesa's JIT stops with an illegal instruction under emulation
(see Dahlia's `WindowsPort.md`).

## Windows installers (December 2026)

`./cmake.ps1 --build <build> --target package` makes an Inno Setup installer for the build's
architecture: `SCESS-1.0.0-arm64-Setup.exe` and `SCESS-1.0.0-x64-Setup.exe`. It needs Inno Setup
6.7 or later (`winget install JRSoftware.InnoSetup`), a Release build, and `SCESS_NATIVE_ARCH` off.
With it on, `-mcpu=native`/`-march=native` would tie the quantum chemistry code to the CPU that
built it. x64 builds already have it off; for ARM64 a separate folder was configured:

```powershell
./cmake.ps1 -S . -B build-arm64-package -DSCESS_NATIVE_ARCH=OFF
./cmake.ps1 --build ./build-arm64-package --target package '--' -j 1
./cmake.ps1 --build ./build-x64 --target package '--' -j 1
```

(`-j 2` ran out of memory on `RHF.cpp` and the coupled cluster sources on this 12 GB VM, while the x64 SV
build was also running; `-j 1` built it in one go.)

- **Install rules.** `cmake/SCESSPackaging.cmake` (the Linux packaging) is now included on Windows
  too. It installs `bin\SCESS.exe`, `ViewerSCESS.exe` and the viewer's runtime DLLs
  (`$<TARGET_RUNTIME_DLLS:ViewerSCESS>`: `QuantumSCESS.dll` and `Dahlia.dll`, never Mesa's), and
  `share\scess\Assets`, which `Resources/AssetFolder.cpp` already finds from the executable's
  folder.
- **`cmake/SCESSInstaller.cmake`** finds `ISCC.exe` (`SCESS_ISCC`) and Visual Studio's
  `vc_redist.<arch>.exe` (`SCESS_VC_REDIST`). The `package` target installs into
  `<build>/Installer`, then runs ISCC on `src/Viewer/Platform/Windows/Installer/SCESS.iss`. In a
  Debug or `SCESS_NATIVE_ARCH` build, or without Inno Setup or the redistributable, the target
  stops with the reason.
- **C++ runtime.** As in Space Visualiser's installer: the Visual C++ Redistributable SCESS was
  built with (14.52.37029) is run silently before the files are copied, only when the version in
  `HKLM\SOFTWARE\Microsoft\VisualStudio\14.0\VC\Runtimes\<arch>` is missing or older. This is why
  the installer needs administrator rights and installs for all users.
- **GPU drivers.** No software renderer is installed. Setup warns when `System32\vulkan-1.dll` is
  missing: the viewer can't start without it, though `SCESS.exe` can.
- **x64 and AVX2.** The x64 installer warns, defaulting to No, on an x64 CPU without AVX2. Both
  installers share one AppId.
- **Other options.** The license page shows `LICENSE` (GPL 3). There are optional tasks for a
  desktop shortcut and for adding `bin` to the machine's PATH, for `SCESS.exe`. The PATH entry is
  removed on uninstall, or when reinstalling without the task. The Start menu shortcut opens
  ViewerSCESS.
- **Theme.** `WizardStyle=modern dynamic windows11`, with teal page tints in light and dark mode. A
  panel on the Welcome and Finished pages shows the icon inside an atom's orbits, with SCESS's
  full name. `Scripts/MakeInstallerImages.ps1` makes these images from `Assets/Icon/SCESS Icon.png`.

Verified on the ARM64 VM:

- Both installers build: arm64 is 35 MB, x64 is 42 MB.
- The staged `SCESS.exe` (ARM64, `SCESS_NATIVE_ARCH=OFF`) passes `test solvers`.
- A non-administrator copy of the ARM64 installer (only `PrivilegesRequired` changed) was installed
  silently into a scratch folder:
  - The log shows the runtime check skipped the redistributable, because 14.52.37029 is installed.
  - The installed `SCESS.exe` found `share\scess\Assets` and computed water RHF/cc-pVDZ (-76.026808
    hartrees).
  - The silent uninstall removed everything.
- Screenshots of the wizard in forced dark mode, including the license page, look right.

Not tested here: the administrator installers themselves (they need a UAC prompt), the PATH task
(it writes to the machine's environment), installing the redistributable on a machine without it,
and the viewer on a real GPU driver.

**`cmake.ps1` fix.** Configuring an existing build folder again without `-Arch` used to fall back
to arm64, so `./cmake.ps1 -S . -B build-x64` rewrote an x64 folder's vcpkg triplet to arm64 and
the next build linked x64 objects against ARM64 libraries. A configure now takes the architecture
from the `-B` folder's cache, as `--build` and `--install` do (the same change is in Dahlia's and
SCESS's `cmake.ps1`).
