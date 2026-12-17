#!/bin/sh
# Builds libcint (the spinor integrals used by Dirac-Hartree-Fock) as a static library and installs it
# into a prefix that CMake finds through SCESS_LIBCINT_ROOT (default ~/opt/libcint).
#
#   Scripts/Build_libcint.sh [install prefix]
#
# A CMAKE_TOOLCHAIN_FILE environment variable is used by cmake (Install-Dependencies.sh --arch x64 sets
# it to cross-compile).
#
# The version is pinned to the one PySCF 2.14 bundles, so the PySCF reference values used by the
# regression tests come from the same integral code. libcint uses C99 _Complex, which MSVC does not
# support: on Windows build it with clang-cl instead.
set -eu

VERSION="v6.1.3"
PREFIX="${1:-$HOME/opt/libcint}"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

git clone --depth 1 --branch "$VERSION" https://github.com/sunqm/libcint.git "$WORK/libcint"

# Static and position independent: it is linked into the shared QuantumSCESS library
cmake -S "$WORK/libcint" -B "$WORK/build" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DBUILD_SHARED_LIBS=OFF \
    -DENABLE_STATIC=ON \
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DWITH_FORTRAN=OFF \
    -DWITH_CINT2_INTERFACE=OFF
cmake --build "$WORK/build"
cmake --install "$WORK/build"

# DHF needs the small component integrals and the Cartesian to spinor transformation (orbital plots)
LIB="$(find "$PREFIX" -name 'libcint.a' | head -n 1)"
# LLVM's nm reads every architecture's objects (the system nm only the host's)
NM=nm
for tool in llvm-nm llvm-nm-22 llvm-nm-21 llvm-nm-20; do
    if command -v "$tool" >/dev/null 2>&1; then NM="$tool"; break; fi
done
for symbol in int2e_spinor int2e_spsp1_spinor int2e_spsp1spsp2_spinor int1e_spnucsp_spinor CINTc2s_ket_spinor_sf1; do
    if ! "$NM" "$LIB" 2>/dev/null | grep -q "T _\{0,1\}$symbol\$"; then
        echo "error: $LIB does not define $symbol" >&2
        exit 1
    fi
done
echo "libcint $VERSION installed into $PREFIX"
