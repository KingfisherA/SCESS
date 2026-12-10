# Windows ARM64 port: summary

How SCESS was made to build and run on Windows ARM64 (December 2026), following Dahlia's port
(Dahlia's `WindowsPort.md`) and Space Visualiser's (its `WindowsPort.md`). Windows x64 is the next
step, after Dahlia's.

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
- **x64**: `Install-Dependencies.ps1` and `cmake.ps1` are ARM64 only for now. x64 needs an
  `x64-windows-clangcl` triplet and an architecture switch, when Dahlia has one.
