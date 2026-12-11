# Ubuntu Linux port: summary

How SCESS was built and run on Ubuntu Linux (December 2026), following Dahlia's and Space
Visualiser's ports (their `UbuntuPort.md`). Tested on Ubuntu 26.04.1 LTS, **ARM64** (aarch64), in a
VMware Fusion VM on a MacBook Pro (6 cores, 8 GB of memory).

## Toolchain and dependencies

| Piece | How |
|---|---|
| Compiler | **Clang 21.1** with libstdc++, for SCESS and every library built here. Clang is enforced: see [Clang only](#clang-only) |
| Generator | Ninja 1.13, CMake 4.2 |
| Dahlia | The installed package in `../Dahlia/install`, found through `DAHLIA_INSTALL_DIR` / `SCESS_DAHLIA_INSTALL_DIR` |
| Distribution packages | Boost, fmt 10.1, **OpenBLAS** (BLAS and LAPACK; `libblas.so.3`/`liblapack.so.3` resolve to it) with LAPACKE, GTK 3 (nfd's file dialogs), GMP (for libint2's generator), and Dahlia's packages. `Scripts/Get_Packages.sh` lists them |
| libint2, Libxc, libcint | **Built from source** by the new `Scripts/Install-Dependencies.sh` (below) into `~/opt`, as static libraries |

```sh
sudo Scripts/Get_Packages.sh
git submodule update --init --recursive
Scripts/Install-Dependencies.sh            # about 20 minutes
Scripts/Build.sh Release                   # about 6 minutes on 3 jobs
./build/SCESS/SCESS test
./build/ViewerSCESS/ViewerSCESS [--opengl | --vulkan]
```

Compared with the old `Get_Packages.sh`:
- OpenBLAS replaces the reference `libblas-dev`/`liblapack-dev`.
- `libxc-dev` is gone, because Libxc is now built from source.
- `libboost-all-dev` is narrowed to the headers and Boost.Filesystem.
- `lld`, `pkg-config`, `libgmp-dev` and Dahlia's Vulkan packages are added.

## `Scripts/Install-Dependencies.sh`

The Linux counterpart of `Install-Dependencies.ps1`, with the same versions and SHA-256s. It needs
no root rights and takes `--prefix` (default `~/opt`), `--jobs` (default 3), `--max-am`
(default 6), `--keep-work` and `--uninstall`.

- Every library is compiled with Clang, as static, position-independent code, because it is
  linked into `libQuantumSCESS.so`.
- Finished steps are skipped when the script is run again.
- Downloads use `curl`, `wget` or Python's `urllib`, whichever is installed (the VM had no
  `curl`).

| Library | Version | Into | Notes |
|---|---|---|---|
| libint2 | 2.13.1, **maximum angular momentum 6** (ERI first derivatives to 5) | `~/opt/libint2-am6` | Generated with Windows' option set (one-body, four-centre ERIs with first derivatives, no 2-/3-centre ERIs, standard orderings), with the AM raised from 5. Generation produced 7,483 sources, which compiled in 15 minutes on 3 jobs. SCESS's own Eigen (`Libraries/Eigen`, 5.0.1) is installed with it, for libint2's C++ interface and CMake package. Ubuntu's `libint2-dev` (2.7.2) can't be used: it has no Gaussian-geminal integrals for F12, and SCESS only takes a static build from `SCESS_LIBINT2_ROOT` |
| Libxc | 7.1.2 | `~/opt/libxc` | Ubuntu has 5.2.3. 7.1.2 matches Windows (and Homebrew), so DFT results agree across platforms |
| libcint | v6.1.3 | `~/opt/libcint` | Through the existing `Scripts/Build_libcint.sh` |

The whole run took 21 minutes. The Windows script's source changes to libint2 aren't needed on
Linux: the `unsigned long` key bug, the `.g94` file names and `cxxabi.h` are all Windows-only.

## CMake changes

- **libint2's default prefix**: `SCESS_LIBINT2_ROOT` is `~/opt/libint2-am6` on Linux (where the
  script installs it) and still `~/opt/libint2-am7` on macOS.
- **Libxc**: a new `SCESS_LIBXC_ROOT` (default `~/opt/libxc`) is passed to `find_package(Libxc)`
  as a hint. The script's build is found first when it is there; otherwise Libxc is found as
  before (Homebrew's on macOS). The configure now prints the Libxc version and location, as it
  does for libint2 and libcint.
- Nothing else needed changing. The Linux branches were already in place: nfd with GTK 3 through
  pkg-config, `OS_LINUX`, `find_package(LAPACK)` and LAPACKE, and RPATHs to
  `libQuantumSCESS.so` and `libDahlia.so`.

## Clang only

The same as Dahlia and Space Visualiser:

- **`cmake.sh`** checks `uname -s`:
  - Darwin: Homebrew's `CMAKE_PREFIX_PATH`, as before.
  - Linux: `CC=clang CXX=clang++`.
  - Anything else: an error.
- **`CMakeLists.txt`**: on Linux it selects `clang`/`clang++` before `project()` unless a compiler
  is given with `-D`, so `CC`/`CXX` are ignored. After `project()`, the configure stops if the C
  or C++ compiler isn't Clang, AppleClang or clang-cl.

Tested on Linux:
- Plain `cmake` with `CC=gcc CXX=g++` gives Clang 21.
- `-DCMAKE_CXX_COMPILER=g++` is rejected.
- The existing `./build` reconfigures unchanged.

The wrapper's macOS and other-system branches were checked with a fake `uname`.

`Scripts/Build.sh`'s comment about `cmake.sh` is updated.

## Source changes

None. The code's Linux branches already work:
- `dgemm_` from the system BLAS (`TensorBLAS.cpp`)
- `getrusage`'s `ru_maxrss` in kilobytes (`Profiler.cpp`)
- the AArch64 `yield` spin-wait (`TensorParallel.h`)
- `/proc/self/exe` and `$XDG_CONFIG_HOME`/`~/.config/SCESS` (`AssetFolder.cpp`)
- `localtime_r`

## Verification

- **Build** (Release, `Scripts/Build.sh`, `-j 3`): 6 min 15 s, no warnings or errors. The largest
  process used 3.1 GB, so 3 jobs fit comfortably in 8 GB. `libQuantumSCESS.so` is 114 MB.
- **Tests** (`SCESS test`):

  | Run | Result |
  |---|---|
  | `test uff` | 64 pass |
  | `test structure` | 51 pass |
  | `test solvers` | 40 pass |
  | `test io` | Aborts on the missing PDB files (below). With the PDB fixtures skipped, 124 pass, as on Windows |
  | `test` (regression, then every group), with the PDB fixtures skipped | **635 pass, 1 fail**, in 5 min (peak 4.7 GB). The failure is `Kr / cc-pVDZ E(DHF), Gaussian nucleus`, whose reference is still a placeholder `0.0`. SCESS gives **-2786.3501962516, the same value as on Windows to every digit** |

  The PDB fixtures were skipped with a temporary one-line edit to `TestsStructure.cpp`, which
  removed `.pdb` from the formats read for each molecule. It was built into a copy of `SCESS` in
  a scratch folder and then reverted, so the tree and `build/` are unchanged.
- **Viewer** (Release; Dahlia enables the Vulkan validation layer whenever it is installed):

  | Run | Result |
  |---|---|
  | `--opengl`, Wayland | SVGA3D, OpenGL 4.3. Used and closed by hand: works, exits with 0 |
  | `--opengl`, X11/XWayland | SVGA3D (GLX). Water in ball and stick, the docked panels, about 80 fps. Closed through `WM_DELETE_WINDOW`: exits with 0 |
  | `--vulkan`, X11/XWayland | lavapipe. The same image, about 75 fps. Exits with 0 and no validation messages |
  | `--vulkan`, Wayland | lavapipe. Starts with no errors (stopped after 20 s) |

  The X11 runs used `XDG_SESSION_TYPE=x11` with `WAYLAND_DISPLAY` unset; unsetting
  `WAYLAND_DISPLAY` alone leaves GLFW on Wayland (see Dahlia's `UbuntuPort.md`). A small Xlib
  helper (not committed) found the window, saved its contents and sent `WM_DELETE_WINDOW`.
- The viewer's settings and layout were written to `~/.config/SCESS`.

## Debian package

`cmake/SCESSPackaging.cmake` (included on Linux only) adds install rules and CPack, so a Release
build makes a `.deb` with the standard `package` target:

```sh
Scripts/Build.sh Release
cmake --build build --target package       # or: cd build && cpack
sudo apt install ./build/scess_1.0.0-1_arm64.deb    # and Dahlia's libdahlia
```

`scess_1.0.0-1_arm64.deb` is 50 MB (131 MB installed):

| Path | Contents |
|---|---|
| `/usr/bin/SCESS`, `/usr/bin/ViewerSCESS` | The command-line program and the viewer, with `RUNPATH` `$ORIGIN/../lib/scess` |
| `/usr/lib/scess/libQuantumSCESS.so` | Private library, kept out of the linker's search path |
| `/usr/share/scess/Assets` | Basis sets, fonts, molecules, help text and the icon (without the `.icns`/`.ico`) |
| `/usr/share/applications/scess.desktop` | Launches `ViewerSCESS`, with the `scess` icon (PNG and SVG in `hicolor`) |

- **Finding the assets:** `Resources/AssetFolder.cpp` now also looks in
  `<executable>/../share/scess/Assets`, after the macOS bundle's `Resources/Assets`. The installed
  assets are found from any prefix, and `settings.json`'s `assetsPath` still overrides them.
- **Dependencies:** libint2, Libxc and libcint are static, so the package doesn't need them.
  - It depends on `libdahlia (>= 0.1.0), libdahlia (<< 0.2~)` (written out by hand, as
    `dpkg-shlibdeps` finds `libDahlia` in Dahlia's install rather than in a package).
  - `dpkg-shlibdeps` adds the rest: OpenBLAS, LAPACKE, GTK 3, fmt, Boost and the C++ runtime.
- **Maintainer field:** binaries are stripped, and the maintainer field is
  `SCESS_PACKAGE_MAINTAINER` (default `Kingfishera`).

Checked:
- **Setup:** the package and Dahlia's `libdahlia` were unpacked into a scratch root, and
  everything was run from there.
- **Command line:** the packaged `SCESS` found its assets in `share/scess/Assets`. `test uff`
  (64) and `test solvers` (40) all passed.
- **Viewer:** under X11, the packaged `ViewerSCESS` rendered the water molecule on OpenGL
  (SVGA3D) and Vulkan (lavapipe), and closed with exit code 0.
- **Not tried:** installing with `apt` (no root access).

## Known issues / follow-ups

- **`Kr / cc-pVDZ E(DHF), Gaussian nucleus`**: the reference in `Tests.cpp` is still `0.0`. This
  affects every platform. Linux and Windows agree on -2786.3501962516.
- **The PDB test files are not in the repository**: `.gitignore`'s `*.pdb` (meant for MSVC debug
  symbols) also matches `Scripts/verification/formats/*.pdb`, so `test io` and the full `test`
  abort on a fresh clone, on every platform. Fix: add `!Scripts/verification/formats/*.pdb` to
  `.gitignore` and commit the files (`format_check.py` makes them, and needs RDKit).
- **Maximum angular momentum differs by platform**: 6 here, 5 on Windows and 7 on macOS. So the
  largest usable basis sets differ. `BasisSet.cpp` refuses shells beyond `LIBINT_MAX_AM`.
- **The viewer is cramped at this display's scale**: at the default 1280×800 window, some panel
  headers overlap (the Results panel's "Export CSV" and "Clear") and the Molecule panel's values
  are cut off. Likely not Linux-specific: it's the window size against the interface scale.
- **Window icon**: the package installs `scess.desktop` and the icon, so the launcher entry has
  it, but the running window shows a generic icon on Wayland. The icon comes from the `.desktop`
  file that matches the window's app ID, which needs Dahlia to set `GLFW_WAYLAND_APP_ID` (to
  `scess`).
- `WindowsPort.md` says the macOS and Linux builds against the installed Dahlia were untested.
  Linux now is.
- Nothing has been committed.
