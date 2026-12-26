<p align="center">
  <img src="Assets/Icon/SCESS%20Icon.svg" alt="SCESS icon" width="200" height="200" />
</p>

<h1 align="center">SCESS</h1>
<p align="center"><em>Schrödinger's Cat's Electronic System Solver</em></p>

# About
SCESS is an implementation of a range of *ab initio* quantum chemistry methods, with a graphical
viewer to explore the solutions. It is made up of:

- **QuantumSCESS**: a shared library containing the quantum chemistry code
- **SCESS**: a command line driver for running single-point calculations
- **ViewerSCESS**: a graphical viewer built on the [Dahlia](https://github.com/KingfisherA/GraphicsEngine)
  graphics engine (Metal by default on macOS, OpenGL 4.1 elsewhere; also Vulkan 1.3)

# Features
- Loads and displays XYZ molecule files
- Draws isosurface plots of the SCF orbital solutions (and of the four component spinors of Dirac-Hartree-Fock)
- Calculates single-point energies with a variety of methods:
    - SCF methods:
        - RHF (with DIIS)
        - UHF (with DIIS)
        - Kohn-Sham DFT
        - Four component Dirac-Hartree-Fock (Dirac-Coulomb Hamiltonian, restricted kinetic balance), with optional
          (SS|SS) integrals and a point or Gaussian (Visscher-Dyall) nucleus. It is Kramers-unrestricted, the
          relativistic analogue of UHF, so open shells are allowed (`DHF`, or `UDHF`/`DUHF`, on the command line).
          The spinor integrals come from [libcint](https://github.com/sunqm/libcint) and are held in memory
        - Optional effective QED potentials in the DHF reference: Uehling vacuum polarisation (with an optional
          Wichmann-Kroll term) and the electron self-energy as either the Flambaum-Ginges radiative potential or
          the Shabaev-Tupitsyn-Yerokhin model QED operator. The first order energies are reported, and the spinors
          are then relaxed with the potentials in the Fock matrix (used by the DC methods) unless `--qed-relax off`
    - Relativistic correlation methods on the DHF reference, over the positive energy spinors (no-pair
      approximation): DC-MP2, DC-CCSD and DC-CCSD(T), with an optional frozen core and virtual energy cutoff
    - Correlation methods:
        - MP2 and MP2-F12 (fixed and optimised amplitudes)
        - Full-CI and truncated CI (Davidson diagonalisation; string-driven Hamiltonian products for full CI)
        - CCSD (closed-shell, spatial orbitals, with DIIS)
        - CCSD(T) (closed-shell triples over the unique virtual triples)
        - CCSD-F12b (3C(FIX) ansatz with the CABS approximation, closed-shell spatial-orbital CCSD)
        - CCQMC and FCIQMC
        - CCSD-QMC[MP2-F12]
- Optimises geometries with GDIIS (Csaszar-Pulay, with the Farkas-Schlegel safeguards) in Cartesian coordinates,
  starting from Lindh's model Hessian with BFGS updates, RFO fallback steps and a trust radius:
    - analytic RHF and UHF gradients (libcint first-derivative integrals)
    - central finite-difference gradients for every other deterministic method (6 energies per atom per geometry;
      not the stochastic QMC methods)
- Relaxes geometries in milliseconds with the Universal Force Field (UFF, Rappé et al. 1992) for every element up to
  xenon, to give the quantum optimisations a good starting point: bonds, bond orders, aromaticity and atom types are
  perceived from the coordinates, and the energies reproduce RDKit's UFF (`Scripts/verification/uff_check.py`). It is
  minimised by L-BFGS, live in the viewer (where atoms can be dragged while the rest relaxes) or before a GDIIS
  optimisation (`--preopt`)

# Building

## Prerequisites
SCESS builds against an installed Dahlia engine. Clone both repositories side by side:

```sh
git clone --recursive git@github.com:KingfisherA/SCESS.git
git clone --recursive git@github.com:KingfisherA/GraphicsEngine.git Dahlia
```

If you cloned without `--recursive`, run `git submodule update --init --recursive` in each repository.

Build and install Dahlia first (see its README). It installs to `Dahlia/install` by default:

```sh
cd Dahlia
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release   # or Debug
cmake --build build
cmake --install build
```

SCESS finds it through the `DAHLIA_INSTALL_DIR` environment variable, or `-DSCESS_DAHLIA_INSTALL_DIR=...` when
configuring, and otherwise in `../Dahlia/install`. Reinstall Dahlia after changing it; SCESS's next build picks it up.

On Windows, see [Windows](#windows) below; on Linux, see [Linux](#linux). You will also need:

- CMake 3.24 or newer, Ninja and Clang with C++20 (Clang 18+ on Linux, Apple Clang on macOS, clang-cl on
  Windows). Other compilers (GCC, MSVC's `cl`) are rejected when configuring
- Boost, fmt, LAPACK/LAPACKE and [Libxc](https://libxc.gitlab.io)
- [libcint](https://github.com/sunqm/libcint) 6.1.3, which evaluates every Gaussian integral, as a static library
  with its F12 integrals: `Scripts/Build_libcint.sh` builds it into `~/opt/libcint` (set `SCESS_LIBCINT_ROOT` for
  another prefix). PySCF's bundled copy and the distributions' packages are built without the F12 integrals
- Dahlia's dependencies: `glslc` (from shaderc or the Vulkan SDK), GLFW, GLEW, GLM and FreeType, plus
  optionally the Vulkan SDK and [metal-cpp](https://developer.apple.com/metal/cpp/) (see Dahlia's README)
- Linux only: GTK 3 (for the file dialogs)

On macOS, with Homebrew:

```sh
brew install cmake ninja boost fmt lapack libxc shaderc glfw glew glm freetype
```

On Debian/Ubuntu, `sudo Scripts/Get_Packages.sh` installs everything except Libxc and libcint, which
`Scripts/Install-Dependencies.sh` builds (see [Linux](#linux)).

## Configure and build
SCESS always builds into `./build`:

```sh
Scripts/Build.sh Release        # or Debug
```

This runs CMake through `cmake.sh`, which sets `DAHLIA_INSTALL_DIR` (if it is not set), uses ccache when it is
installed, and tells macOS from Linux: on macOS it adds Homebrew's packages to the search path, and on Linux it selects
`clang` and `clang++`. Plain `cmake` also gets clang on Linux (`CMakeLists.txt` selects it unless a compiler is given
with `-DCMAKE_<LANG>_COMPILER`, and stops if the compiler isn't Clang); a build directory configured with another
compiler has to be deleted first. The equivalent commands are:

```sh
./cmake.sh -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
./cmake.sh --build build
```

In VS Code, the CMake Tools extension uses the same `build` folder (see `.vscode/settings.json`).

Release builds of the quantum chemistry library use link-time optimisation (`-DSCESS_LTO=OFF` skips it) and run on
any CPU of the architecture. To tune a build for your own machine, configure with `-DSCESS_NATIVE_ARCH=ON`: it may
not run on other CPUs, so the `package` targets refuse to package it. A build folder configured when this was on by
default keeps it on until it is configured with `-DSCESS_NATIVE_ARCH=OFF`. Linux x64 builds made with `--arch` on an ARM64 machine (see
[x64 (AVX2)](#x64-avx2)) target AVX2 CPUs instead.

Each target is built into its own folder:

| Output                              | Contents                                    |
|-------------------------------------|---------------------------------------------|
| `build/QuantumSCESS/`               | `libQuantumSCESS` (`QuantumSCESS.dll` on Windows) |
| `build/SCESS/SCESS`                 | the command line driver                     |
| `build/ViewerSCESS/ViewerSCESS`     | the graphical viewer                        |
| `build/ViewerSCESS/ViewerSCESS.app` | the macOS app bundle (see below)            |

## Linux
Ubuntu (tested on 26.04, ARM64) is built as Dahlia is (see Dahlia's `UbuntuPort.md` and SCESS's `UbuntuPort.md`):

```sh
sudo Scripts/Get_Packages.sh                    # the distribution's packages (Dahlia's too)
Scripts/Install-Dependencies.sh                 # libcint (with F12) and Libxc 7.1.2 into ~/opt
Scripts/Build.sh Release
./build/SCESS/SCESS test
```

`Install-Dependencies.sh` builds the quantum chemistry libraries from source with Clang, as static libraries, in a
few minutes:

- libcint through `Scripts/Build_libcint.sh`, with its F12 integrals, into `~/opt/libcint`. Ubuntu's `libcint-dev`
  is a shared library built without them.
- Libxc 7.1.2 into `~/opt/libxc` (`SCESS_LIBXC_ROOT`, searched first). Ubuntu has 5.2.3.

Earlier versions of SCESS used libint2, which this script built into `~/opt/libint2-am6`; SCESS no longer needs it
(`--uninstall` removes it with the rest). Run the script again after updating: configuring stops with a message if
`~/opt/libcint` was built without the F12 integrals.

BLAS, LAPACK and LAPACKE come from OpenBLAS (`libopenblas-dev`, `liblapacke-dev`). The executables find
`libQuantumSCESS.so` and `libDahlia.so` through their RPATH. Mesa's software renderers need no build option: Vulkan
uses lavapipe when there is no GPU Vulkan driver, and `LIBGL_ALWAYS_SOFTWARE=1` puts OpenGL on llvmpipe.

Debian package: `cmake --build build --target package` (CPack, `cmake/SCESSPackaging.cmake`) makes
`build/scess_<version>_<arch>.deb` with `SCESS`, `ViewerSCESS`, `libQuantumSCESS.so` (in `/usr/lib/scess`), the
assets (in `/usr/share/scess/Assets`, where the installed programs find them) and a desktop entry. It needs Dahlia's
`libdahlia` package.

### x64 (AVX2)

`--arch x64` builds for x64 CPUs with AVX2 (`-march=x86-64-v3`, the same baseline as Windows' `/arch:AVX2`), as
Dahlia's `./cmake.sh --arch x64` does, into `./build-x64`, against `../Dahlia/install-x64`. It uses
`cmake/toolchains/linux-x64-clang.cmake`. On an ARM64 machine clang cross-compiles against the amd64 multiarch
libraries, and the x64 programs run under qemu:

```sh
sudo Scripts/Get_Packages.sh --x64                  # once: the amd64 libraries, LLVM's tools and qemu
Scripts/Install-Dependencies.sh --arch x64          # libcint and Libxc for x64, into ~/opt/x86_64
Scripts/Build.sh --arch x64 Release                 # ./build-x64 (or ./cmake.sh --arch x64 -S . -B build-x64 ...)
cmake --build build-x64 --target package            # build-x64/scess_<version>_amd64.deb
```

Dahlia must be installed for x64 first (its `./cmake.sh --arch x64 ...` and `--install build-x64`). When
cross-compiling, `CMakeLists.txt` looks for libcint and Libxc in `~/opt/x86_64` rather than `~/opt`, and
`SCESS_NATIVE_ARCH` is not used (it would describe the ARM64 machine). On an x64 machine the same commands make a
native build, with the libraries in `~/opt`. `--build` and later configures read the architecture from the build
folder.

### AppImage and Flatpak

Distribution-independent packages, with Dahlia and the quantum chemistry libraries bundled, for
`--arch arm64` or `--arch x64`. They need Dahlia's working copy next to SCESS (`../Dahlia`, whose
`packaging/` they use):

```sh
Scripts/Package_AppImage.sh --arch x64   # build-appimage-x64/SCESS-<version>-x86_64.AppImage
Scripts/Build_Flatpak.sh --arch arm64    # build-flatpak/SCESS-<version>-aarch64.flatpak
```

- **AppImage.** It is built in an Ubuntu 24.04 container (podman or docker), so it runs on
  Ubuntu 24.04, Debian 13, Fedora 40 and later. Libxc and libcint are built for the
  container the first time, into `build-appimage-<arch>/deps`. GTK 3 is bundled for the file
  dialogs. The AppImage starts the viewer; `./SCESS-....AppImage --cli <args>` runs `SCESS`.
- **Flatpak.** It uses `packaging/flatpak/io.github.kingfishera.SCESS.yml` on the GNOME 49 runtime
  (Flathub, added as a user remote). Libxc and libcint (with its F12 integrals) are built as
  modules of the manifest. `--install` also installs the build. The command line program is
  `flatpak run --command=SCESS io.github.kingfishera.SCESS <args>`. The Flatpak has access to the
  home folder, because nfd's GTK dialogs don't use the file chooser portal.

The AppStream metadata is `packaging/io.github.kingfishera.SCESS.metainfo.xml` (also in the Debian
package).

## Windows
Windows ARM64 is built much as Dahlia is (see Dahlia's `WindowsPort.md`): Visual Studio 2026 with the MSVC ARM64
build tools **and its C++ Clang Compiler for Windows component**, Ninja, vcpkg and the LunarG Vulkan SDK.
Everything is compiled with clang-cl (with MSVC's headers, C++ library and runtime) and linked with lld-link:

- SCESS
- Dahlia and Space Visualiser
- the vcpkg libraries, through the `arm64-windows-clangcl` triplet in `cmake/triplets`
- the quantum chemistry libraries

The quantum chemistry libraries, which vcpkg does not have, are built from source once with
`Scripts/Install-Dependencies.ps1` (about 20 minutes; no administrator rights needed) into `C:\SCESSDeps\ARM64`, as
static libraries:

- libcint, the version `Scripts/Build_libcint.sh` pins, with its F12 integrals.
- Libxc 7.1.2.
- OpenBLAS 0.3.34: BLAS, LAPACK and LAPACKE, with LAPACK from its C translation, so no Fortran compiler is needed.

Dependencies installed for an earlier SCESS (with libint2) must be installed again: configuring stops with a message
if `cint.lib` has no F12 integrals.

Every CMake command then goes through `./cmake.ps1`, which enters the developer shell and sets the environment up:

- `DAHLIA_INSTALL_DIR`: the installed Dahlia, `..\Dahlia\install` unless already set (install it with Dahlia's
  `./cmake.ps1 --install ./build`; Debug and Release can share it);
- `VCPKG_ROOT`: Dahlia's vcpkg (`Libraries\vcpkg`) unless already set. `vcpkg.json` asks for Boost.Filesystem, fmt
  and glm at the same baseline as Dahlia's, so Boost and glm match the ones Dahlia was built with;
- `SCESS_DEPS_DIR`: the libraries above, `C:\SCESSDeps\ARM64` unless already set;
- `VULKAN_SDK`: the version Dahlia pins (Dahlia's `Scripts\Install-VulkanSDK.ps1`);
- `DH_MESA_DIR`: Mesa's software renderers (Dahlia's `Scripts\Install-Mesa.ps1`).

It also fetches SCESS's submodules if they are missing. `DAHLIA_SOURCE_DIR` names Dahlia's source checkout, if it is
not the install's parent folder.

```powershell
.\Scripts\Install-Dependencies.ps1                            # once
./cmake.ps1 -S . -B build                                     # Release
./cmake.ps1 -S . -B build-debug "-DCMAKE_BUILD_TYPE=Debug"
./cmake.ps1 --build ./build '--' -j 3                         # -j 3 with 12 GB of memory
./build/SCESS/SCESS.exe test
./build/ViewerSCESS/ViewerSCESS.exe
```

On a machine without a GPU driver (e.g. a VM), configure with `-DSCESS_USE_MESA=ON` to copy Mesa's DLLs next to
`ViewerSCESS.exe`: OpenGL then runs on llvmpipe, and Vulkan on lavapipe (registered by `Install-Mesa.ps1`). Every
build copies the DLLs the executables need next to them: Dahlia's (`Dahlia.dll`, or `Dahliad.dll` in Debug) and
`QuantumSCESS.dll`.

On Windows the quantum chemistry library does not use link-time optimisation (`QuantumSCESS.dll` exports all its
symbols, which needs the object files' symbol tables); `SCESS_NATIVE_ARCH` works as elsewhere.
`ViewerSCESS.exe` has the SCESS icon, `Assets/Icon/SCESS.ico`, which `Scripts/MakeIco.ps1` makes from
`SCESS Icon.png`.

### Installers
`--target package` makes an installer with [Inno Setup](https://jrsoftware.org/isinfo.php) 6.7 or later
(`winget install JRSoftware.InnoSetup`), for the build's architecture. It is made from a Release build with
`SCESS_NATIVE_ARCH` off, so that the quantum chemistry code runs on any CPU of the architecture (it is off by
default; x64 builds use AVX2):

```powershell
./cmake.ps1 -S . -B build-arm64-package                    # ARM64
./cmake.ps1 --build ./build-arm64-package --target package '--' -j 2   # build-arm64-package/SCESS-1.0.0-arm64-Setup.exe
./cmake.ps1 -Arch x64 -S . -B build-x64                            # x64
./cmake.ps1 --build ./build-x64 --target package '--' -j 2         # build-x64/SCESS-1.0.0-x64-Setup.exe
```

The installer puts `bin\ViewerSCESS.exe`, `SCESS.exe`, `QuantumSCESS.dll` and `Dahlia.dll` in Program Files, with
the assets in `share\scess\Assets`, and can add `bin` to the PATH for the command line program. It installs the
Microsoft Visual C++ Redistributable it carries (`vc_redist.<arch>.exe`, from Visual Studio) when the computer's
runtime is missing or older than the one SCESS was built with. It never installs Mesa, even from a build configured
with `SCESS_USE_MESA`: the viewer renders with the computer's own graphics driver, and the installer warns when there
is no Vulkan driver. The x64 installer also warns on a processor without AVX2. Its wizard follows Windows' light or
dark mode, with images that `Scripts/MakeInstallerImages.ps1` makes from the icon. See `cmake/SCESSInstaller.cmake`
and `src/Viewer/Platform/Windows/Installer/SCESS.iss`.

## macOS app bundle
```sh
Scripts/Build.sh Release --target ViewerSCESSApp
```

This builds `build/ViewerSCESS/ViewerSCESS.app`, which has the SCESS icon and contains the `Assets`
folder and every non-system library it needs (including libDahlia and Homebrew's libraries), so it
can be moved anywhere and started from Finder. The bundle is ad-hoc signed.

### Disk image
```sh
Scripts/Build.sh Release --target package    # build/SCESS-1.0.0-arm64.dmg
```

This makes a disk image to install SCESS from. It opens on a window showing `SCESS.app` (the viewer
app above, renamed) and a link to `Applications` to drag it onto, with the SCESS icon as the disk's
icon. The command line driver is not included. The image is made by
[dmgbuild](https://github.com/dmgbuild/dmgbuild), which needs no Finder, so it also works over SSH.
A `dmgbuild` on `PATH` is used (or set `SCESS_DMGBUILD`). Otherwise the first `package` installs it
into a Python virtual environment in `build/dmgbuild-venv`, which needs Python 3.11 or later
(`brew install python`) and the network. See `cmake/SCESSDmg.cmake` and `cmake/MakeDmg.cmake`. The
window's layout is in `src/Viewer/Platform/macOS/DMG/dmg_settings.py`, and its background is made
by `Scripts/Generate_DmgBackground.sh` (needs Inkscape).

The image is only made with `SCESS_NATIVE_ARCH` off (the default), so that it does not depend on the
building Mac's CPU. The app is signed ad
hoc, not with a Developer ID, and is not notarized. So macOS will not open it the first time it is
opened from a downloaded image: allow it in System Settings > Privacy & Security ("Open Anyway"),
or run `xattr -dr com.apple.quarantine /Applications/SCESS.app`.

# Running
```sh
./build/ViewerSCESS/ViewerSCESS              # Metal on macOS, OpenGL elsewhere
./build/ViewerSCESS/ViewerSCESS --opengl     # or --metal / --vulkan
./build/SCESS/SCESS                          # prints the available methods, molecules and basis sets
./build/SCESS/SCESS RHF H2O sto-3g
./build/SCESS/SCESS CCSD_F12b H2O cc-pVDZ-F12                      # CABS defaults to cc-pVDZ-F12-OptRI
./build/SCESS/SCESS CCSD_F12b H2O cc-pVDZ --CABS aug-cc-pVDZ-OptRI
./build/SCESS/SCESS CCSD_T NH3 aug-cc-pVTZ --profile               # prints the time of each stage and the peak memory
./build/SCESS/SCESS CCQMC H2O sto-3g --seed 42                      # reproducible QMC
./build/SCESS/SCESS RHF H2O cc-pVDZ --opt                           # GDIIS geometry optimisation
./build/SCESS/SCESS DHF Xe x2c-SVPall --nucleus gaussian            # Dirac-Hartree-Fock (also --ssss off)
./build/SCESS/SCESS DHF "Hydrogen Bromide.xyz" sto-3g               # any .xyz file, or one in Assets/Molecules
./build/SCESS/SCESS DC_CCSD_T Ar x2c-SVPall --frozen 10             # DC-CCSD(T) with the 1s2s2p frozen (also --vcut)
./build/SCESS/SCESS DHF Xe x2c-SVPall --nucleus gaussian --qed-vp uehling+wk --qed-se sty   # DHF + QED, relaxed
./build/SCESS/SCESS DC_CCSD Xe x2c-SVPall --qed-vp uehling --qed-se fg --qed-relax off      # first order QED only
./build/SCESS/SCESS test qed                                        # only the QED regression tests
./build/SCESS/SCESS MP2 NH3 6-31G --opt --convergence tight         # loose, normal (default), tight or verytight
./build/SCESS/SCESS MP2 rough.xyz sto-3g --opt --preopt             # relax with UFF first, then optimise with MP2
./build/SCESS/SCESS test uff                                        # only the (fast) force field regression tests
```

## The viewer
The viewer opens on water with its panels docked around the 3D view:

- **Molecule**: choose an example (including the noble gas atoms He–Xe, the silver atom and silver hydride for
  Dirac-Hartree-Fock), a file in `Assets/Molecules` or any XYZ file (File > Open XYZ..., coordinates in
  angstrom). Shows the formula, electron count, nuclear repulsion, the number of basis functions in the chosen basis
  set and the geometry (with each atom's UFF type), and sets how the molecule is drawn. **Force field (UFF)** relaxes
  the geometry in real time (Relax geometry, the viewport's Relax (UFF) button or Cmd/Ctrl + U), showing the energy,
  largest force and the energy of each kind of term as the atoms move, and Revert goes back to the geometry before.
  Alt/Option + drag an atom in the viewport to move it: with Relax on drag the rest of the molecule follows. The bonds
  are perceived when the force field first takes a molecule and kept while it moves the atoms, so a dragged atom
  returns to its bonds.
- **Calculation**: the method, its reference, the basis set (searchable) and, for the F12 methods, the CABS. Problems
  which would stop the calculation (e.g. RHF with an odd number of electrons, or a basis set missing an element) are
  shown before it is run. Advanced options set the SCF convergence and the seed of the QMC methods. Set the task to
  Geometry optimisation to optimise the geometry with GDIIS instead: the view follows each geometry as it is reached,
  and the optimised geometry replaces the molecule when it finishes, so the next calculation starts from it. Tick UFF
  first to relax a rough geometry with the force field before the quantum optimisation.
- **Results**: every calculation of the session, with energy differences from a chosen baseline in hartree, kcal/mol,
  kJ/mol, eV or cm^-1, the energy components of the selected one and CSV export. Right click a value to copy it at full
  precision. An optimisation also lists its steps and can copy the optimised geometry as XYZ.
- **Orbitals**: the molecular orbitals of the selected result (alpha and beta for UHF) and their isosurfaces. For
  Dirac-Hartree-Fock these are the positive energy spinors, plotted as |psi| (the same for either spinor of a
  Kramers pair), |psi| of the small component, or the real and imaginary parts of the large component.
- **Live Monitor**: the SCF, CC and CI convergence and the QMC energies and populations of the running calculation,
  reported by the methods through `Utilities/Progress.h`. An optimisation plots the energy, forces and steps of each
  geometry instead.
- **Console**: the calculation output, with a filter and a save button.

Drag with the left mouse button to rotate, the right to pan, and scroll (or shift + drag) to zoom; F frames the
molecule; Alt/Option + drag moves an atom. Cmd/Ctrl + R runs the calculation and Esc stops it. Help > Mouse and Keyboard lists the rest.

## Performance
Every method runs on all hardware threads. Set `SCESS_NUM_THREADS` to use fewer (to run several calculations side by
side, for instance); the BLAS (Accelerate on macOS) takes its own `VECLIB_MAXIMUM_THREADS`. `--profile` prints the
wall time of each stage of a calculation and the peak memory at the end, which is the place to start when a
calculation is slow.

The QMC methods split each cycle's spawning attempts into chunks with one random number stream each (seeded from
`--seed`, the cycle and the chunk), so for a given seed the result is the same on any number of threads. Their
parallel speed-up grows with the population: FCIQMC holds about 100 walkers, a single chunk, and so still runs on one
thread.

## Basis sets
The basis sets are Basis Set Exchange JSON files in `Assets/Basis`, one folder per family. The folder is the family
shown in the viewer and the help text, and the file name (without `.json`) is the basis set name. Names are
case-insensitive, and `6-31G*`-style names are accepted for the `6-31G(d)`-style files.

| Folder      | Basis sets                                                                 |
|-------------|----------------------------------------------------------------------------|
| `Pople`     | STO-3G, 3-21G, 6-21G, 6-31G, 6-31G(d), 6-31G(d,p), 6-31+G(d), 6-311G(d,p), 6-311+G(d,p) |
| `Dunning`   | cc-pVXZ (X = D, T, Q, 5), aug-cc-pVXZ (X = D, T, Q)                        |
| `Karlsruhe` | def2-SVP, def2-SVPD, def2-TZVP, def2-TZVPP, def2-TZVPD, def2-QZVP, def2-QZVPD, x2c-SVPall (H–Xe) |
| `F12`       | cc-pVXZ-F12 (X = D, T, Q)                                                  |
| `CABS`      | cc-pVXZ-F12-OptRI and aug-cc-pVXZ-OptRI (X = D, T, Q)                      |

The new sets cover H–Kr where the family defines them (no ECPs are used). Beyond Kr the def2 sets need ECPs, which
SCESS ignores, so use STO-3G or the all-electron x2c-SVPall (H–Xe) there.

Dirac-Hartree-Fock builds its small component basis from the large component (kinetic balance), so a contracted
basis set contracts the small component too. For heavy atoms the energy then lies below the basis set limit (Xe /
x2c-SVPall is about 90 hartrees below the numerical Dirac-Hartree-Fock energy, exactly as in PySCF); uncontracted
basis sets avoid this but quickly outgrow the in-core integrals, which need 3 x 16 n^4 bytes for n spinor functions
(16 GB at most, or `SCESS_DHF_MAX_GB`).

The QED potentials of DHF (`--qed-vp off|uehling|uehling+wk`, `--qed-se off|fg|sty`, `--qed-relax on|off`, or the
QED rows of the viewer's setup panel) are one electron operators of each nucleus, added to the Dirac-Coulomb core
Hamiltonian:

- **VP**: the Uehling potential, convolved with the Gaussian charge distribution for a Gaussian nucleus, plus
  optionally the simple Wichmann-Kroll potential of Flambaum and Ginges (PRA 72, 052115 (2005), Eq. 12, with their
  factor 2/3). VP applies to every nucleus.
- **SE, `fg`**: the Flambaum-Ginges radiative potential (high- and low-frequency electric form factor terms and the
  magnetic form factor term, which couples the large and small components).
- **SE, `sty`**: the model QED operator of Shabaev, Tupitsyn and Yerokhin (PRA 88, 012513 (2013)). It is a
  semilocal potential plus projectors on hydrogen-like ns (n <= 3), np and nd (n <= 4) states. These reproduce the
  paper's tabulated hydrogen-like SE matrix elements, using the point or extended-nucleus tables to match the
  nuclear model. `Scripts/verification/sty_tables.py` extracts the tables from the arXiv PDF into
  `src/Quantum/HF/QED/QEDSTYData.cpp`.
- **Z range**: SE applies to the nuclei with 10 <= Z (and Z <= 120 for `sty`); it is negligible for lighter ones.

How the potentials are applied:

- The hydrogen-like states, A_kappa and B_ik of the model operator come from a radial Dirac solver in the same
  nuclear model.
- The matrices are integrated on spheres around the nuclei: Gauss-Legendre in ln r, Lebedev's 194 point grid, and
  Becke's partition for the local terms.
- They are projected onto the positive energy spinors of the converged DHF, as the effective QED Hamiltonian
  acts in the no-pair space. Without this projection, relaxation mixes in the negative energy states and raises
  the energy, by 0.17 Eh for Xe with the model operator.
- DHF reports the first order energy of each term, tr(V D). It then converges again with the potentials in the
  Fock matrix and reports the relaxation energy. `E(DHF)` and the DC totals include the QED energy.

The QED corrections come from the core spinors close to the nucleus, which is exactly where a contracted basis set
prolapses. With x2c-SVPall the Xe 1s spinor has an Uehling shift 1.7 times that of the hydrogen-like 1s, and the FG
and STY self-energies differ by a factor of 3. A warning is printed in that case. Quantitative QED energies need an
uncontracted basis set: in one, the grid matrices reproduce the radial expectation values of the hydrogen-like
states (`SCESS test qed`). F12 methods need a complementary auxiliary
basis set: pass `--CABS` to the command line driver, or choose one in the viewer when an F12 method is selected. By
default the matching OptRI set is used (`cc-pVXZ-F12` → `cc-pVXZ-F12-OptRI`, `cc-pVXZ` and `aug-cc-pVXZ` →
`aug-cc-pVXZ-OptRI`). Any basis set can be used as the CABS; the OBS is projected out of the union of the two.
All integrals are evaluated with libcint on every hardware thread. The F12 methods use the Slater-type geminal
exp(-γr₁₂) itself (libcint's `int2e_stg` and `int2e_yp`), not a fit of it by Gaussians. libcint evaluates the
geminal by a quadrature tabulated for a limited range of exponents, which every F12 and OptRI basis set in `Assets`
is within; a basis set beyond it (such as cc-pV5Z on the heavier elements) is refused with a message. Shells use solid harmonic (spherical)
functions unless the basis set file marks them as Cartesian (`gto_cartesian`, as for the Pople sets' d shells), as in
PySCF; Scripts/verification/spherical_check.py gives the PySCF references used by the regression tests.

To add a basis set, download it from the Basis Set Exchange in JSON format and put it in one of these folders (or a
new one).

Both programs find the `Assets` folder (basis sets, molecules and periodic table data) in this order:

1. The `assetsPath` in a `settings.json` in the working directory or next to the executable
2. `Contents/Resources/Assets` inside the app bundle
3. An `Assets` folder next to the executable or in the working directory
4. The source tree's `Assets` folder

The viewer saves its window layout (`imgui.ini`) and settings (`viewer-settings.json`: text size, units, recent files
and so on) to `~/Library/Application Support/SCESS` (macOS), `~/.config/SCESS` (Linux) or `%APPDATA%\SCESS`
(Windows). On the first run, and from View > Reset Layout, the panels are docked in the default layout.

# Project layout
| Path                 | Contents                                                              |
|----------------------|-----------------------------------------------------------------------|
| `src/Quantum`        | The quantum chemistry methods, integrals and basis sets               |
| `src/SCESS`          | The command line driver                                               |
| `src/Viewer`         | The graphical viewer                                                  |
| `src/Resources`      | Asset lookup and the viewer's shaders (GLSL compiled to SPIR-V)       |
| `Assets`             | Basis sets, molecules, periodic table data, fonts and icons           |
| `cmake`              | The per-target CMake scripts and helpers                              |
| `cmake.sh`, `cmake.ps1` | CMake wrappers for macOS/Linux and Windows                         |
| `cmake/toolchains`   | The Linux x64 (AVX2) toolchain, used by `cmake.sh --arch x64`         |
| `vcpkg.json`         | Windows dependencies from vcpkg                                       |
| `Libraries`          | Git submodules: Eigen, cppitertools, nlohmann JSON, ImPlot and nfd    |
| `Scripts`            | Build, package and icon scripts, plus the verification scripts        |

The icon is drawn in `Assets/Icon/SCESS Icon.svg`. After changing it, run
`Scripts/Generate_Icons.sh` (needs [Inkscape](https://inkscape.org)) to regenerate the splash
screen image (`SCESS Icon.png`) and the macOS app icon (`SCESS Icon.icns`), then `Scripts/MakeIco.ps1` on
Windows for the Windows icon (`SCESS.ico`).

# Dependencies
[Dahlia](https://github.com/KingfisherA/GraphicsEngine) (with Dear ImGui and SPIRV-Cross), built and installed
separately.

Built as part of SCESS:
- [Eigen](https://gitlab.com/libeigen/eigen)
- [cppitertools](https://github.com/ryanhaining/cppitertools)
- [nlohmann JSON](https://github.com/nlohmann/json)
- [ImPlot](https://github.com/epezent/implot)
- [nativefiledialog](https://github.com/mlabbe/nativefiledialog)
- ImSpinner

Installed separately: Boost, fmt, LAPACK/LAPACKE, Libxc, libcint, GLFW, GLEW, GLM and FreeType (on
Windows: vcpkg, `Scripts/Install-Dependencies.ps1` and Dahlia's vcpkg; on Linux: the distribution's packages and
`Scripts/Install-Dependencies.sh`).

# Warnings
- This software is missing references to some of the modified code it uses. This will be fixed soon.
- The basis set assets do not have individual references, but all of them are derived from the
  [Basis Set Exchange](https://www.basissetexchange.org/).
- This software is unstable and may crash. Every method stores the AO two-electron integrals (N⁴ doubles, 1.4 GB for
  N = 115), and full CI scales factorially with the number of orbitals. Use at your own risk! (NH₃/aug-cc-pVTZ
  CCSD(T), N = 115, peaks at about 2.8 GB: the closed-shell CCSD keeps only the integral blocks with an occupied index
  and the all-virtual integrals packed by their pair symmetry, rather than all N⁴ MO integrals. H₂O/6-31G full CI
  needs about 730 MB, and H₂O/cc-pVTZ-F12 CCSD-F12b about 2 GB.)
