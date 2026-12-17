#!/bin/sh
# Builds libcint, SCESS's Gaussian integral library, as a static library and installs it into a prefix that CMake
# finds through SCESS_LIBCINT_ROOT (default ~/opt/libcint). It provides every integral: the one- and two-electron
# integrals and first derivatives of the SCF methods, the Slater-type geminal integrals of the F12 methods
# (WITH_F12) and the spinor integrals of Dirac-Hartree-Fock.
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
    -DWITH_CINT2_INTERFACE=OFF \
    -DWITH_F12=ON
cmake --build "$WORK/build"
cmake --install "$WORK/build"

# What SCESS calls: the SCF integrals and their first derivatives, the F12 geminal integrals (only built WITH_F12) and
# the internal functions SCESS builds their Cartesian versions from (src/Quantum/Integrals/IntegralsCint.cpp), the
# DHF small component integrals and the Cartesian to spherical and spinor transformations (orbital plots)
LIB="$(find "$PREFIX" -name 'libcint.a' | head -n 1)"
# LLVM's nm reads every architecture's objects (the system nm only the host's)
NM=nm
for tool in llvm-nm llvm-nm-22 llvm-nm-21 llvm-nm-20; do
    if command -v "$tool" >/dev/null 2>&1; then NM="$tool"; break; fi
done
for symbol in int1e_ovlp_sph int1e_kin_sph int1e_nuc_sph int1e_r_sph int2e_sph \
              int1e_ipovlp_sph int1e_ipkin_sph int1e_ipnuc_sph int1e_iprinv_sph int2e_ip1_sph \
              int1e_ovlp_cart int2e_cart int2e_ip1_cart \
              int2e_stg_sph int2e_yp_sph int2e_stg_optimizer int2e_yp_optimizer \
              CINTinit_int2e_stg_EnvVars CINTinit_int2e_yp_EnvVars CINTgout2e CINT2e_drv c2s_cart_2e1 \
              int2e_spinor int2e_spsp1_spinor int2e_spsp1spsp2_spinor int1e_spnucsp_spinor \
              CINTc2s_ket_sph CINTc2s_ket_spinor_sf1; do
    if ! "$NM" "$LIB" 2>/dev/null | grep -q "T _\{0,1\}$symbol\$"; then
        echo "error: $LIB does not define $symbol" >&2
        exit 1
    fi
done
echo "libcint $VERSION installed into $PREFIX"
