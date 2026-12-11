#!/bin/bash
# Builds the quantum chemistry libraries SCESS needs that Linux distributions don't package in a usable form, from
# source with Clang, as static, position independent libraries (they are linked into libQuantumSCESS.so). The Linux
# counterpart of Scripts/Install-Dependencies.ps1 (Windows):
#
#   libint2   Gaussian integrals                 v2.13.1, generated here up to angular momentum 6 (--max-am)
#             (Ubuntu's libint2-dev is 2.7 without the integrals the F12 methods use, and is shared)
#   Libxc     exchange-correlation functionals   v7.1.2 (Ubuntu 26.04 has 5.2.3; macOS and Windows use 7)
#   libcint   spinor integrals (DHF)             v6.1.3, through Scripts/Build_libcint.sh
#
#   Scripts/Install-Dependencies.sh [--prefix <dir>] [--jobs <n>] [--max-am <n>] [--keep-work] [--uninstall]
#
# Installs into <prefix> (default ~/opt), where SCESS's CMakeLists.txt looks on Linux:
#
#   <prefix>/libint2-am<n>   libint2 (lib/libint2.a, CMake package) and the Eigen its C++ interface was built with
#   <prefix>/libxc           Libxc (lib/libxc.a, CMake package)
#   <prefix>/libcint         libcint (lib/libcint.a)
#
# BLAS, LAPACK and LAPACKE come from the distribution (libopenblas-dev, liblapacke-dev). Sources are downloaded with
# curl, wget or Python's urllib, and checked against their SHA-256. libint2's generator needs GMP's
# C++ interface (libgmp-dev) and Boost's headers. No root rights are needed.
#
# libint2 is a library generator: its compiler (build_libint) writes the integral code for SCESS's operators into a
# source tarball, which is then compiled. With angular momentum 6 that is the long step (and needs memory: keep --jobs
# low on a small machine; the default, 3, suits 8 GB). Finished steps are not repeated when the script is run again
# after a failure; the work folder (<prefix>/scess-deps-work) is removed at the end unless --keep-work is given.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PREFIX="$HOME/opt"
JOBS=3
MAX_AM=6
KEEP_WORK=0
UNINSTALL=0
while [ $# -gt 0 ]; do
    case "$1" in
        --prefix) PREFIX="$2"; shift 2 ;;
        --jobs) JOBS="$2"; shift 2 ;;
        --max-am) MAX_AM="$2"; shift 2 ;;
        --keep-work) KEEP_WORK=1; shift ;;
        --uninstall) UNINSTALL=1; shift ;;
        -h|--help) sed -n '2,27p' "$0"; exit 0 ;;
        *) echo "Unknown option: $1 (see --help)" >&2; exit 1 ;;
    esac
done
case "$MAX_AM" in [4-9]) ;; *) echo "--max-am must be between 4 and 9" >&2; exit 1 ;; esac
mkdir -p "$PREFIX"
PREFIX="$(cd "$PREFIX" && pwd)"

LIBINT_PREFIX="$PREFIX/libint2-am$MAX_AM"
LIBXC_PREFIX="$PREFIX/libxc"
LIBCINT_PREFIX="$PREFIX/libcint"
WORK="$PREFIX/scess-deps-work"

if [ "$UNINSTALL" = 1 ]; then
    rm -rf "$LIBINT_PREFIX" "$LIBXC_PREFIX" "$LIBCINT_PREFIX" "$WORK"
    echo "Removed SCESS's dependencies from $PREFIX"
    exit 0
fi

# Sources, checked against their SHA-256 (the same as Install-Dependencies.ps1)
LIBINT_VERSION=2.13.1
LIBINT_URL="https://github.com/evaleev/libint/archive/refs/tags/v$LIBINT_VERSION.tar.gz"
LIBINT_SHA256=9651705c79f77418ef0230aafc0cf1b71b17c1c89e413ee0e5ee7818650ce978
LIBXC_VERSION=7.1.2
LIBXC_URL="https://gitlab.com/libxc/libxc/-/archive/$LIBXC_VERSION/libxc-$LIBXC_VERSION.tar.gz"
LIBXC_SHA256=c517ce61820ea8114664a4280b6a6bc74a4f22f1fd1ea4ddecd6df0caeeae4f4

# libint2: what SCESS uses. One-body integrals (overlap, kinetic, nuclear, multipoles) and electron repulsion integrals
# (also the Gaussian-geminal ones of the explicitly correlated methods) with first derivatives for gradients (one
# angular momentum lower); no 2- and 3-centre ERIs.
LIBINT_OPTIONS=(
    "-DLIBINT2_MAX_AM=$MAX_AM" "-DLIBINT2_ERI_MAX_AM=$MAX_AM;$((MAX_AM - 1))"
    -DLIBINT2_ENABLE_ONEBODY=1 -DLIBINT2_ENABLE_ERI=1
    -DLIBINT2_ENABLE_ERI3=-1 -DLIBINT2_ENABLE_ERI2=-1 -DLIBINT2_ENABLE_G12=-1
    -DLIBINT2_SHGAUSS_ORDERING=standard -DLIBINT2_CARTGAUSS_ORDERING=standard
)

# Everything is compiled with Clang, as SCESS is
export CC=clang CXX=clang++
for tool in clang clang++ cmake ninja sha256sum tar git; do
    command -v "$tool" >/dev/null || { echo "$tool is needed (see SCESS's README)" >&2; exit 1; }
done

step() { echo "[$(date +%H:%M:%S)] $*"; }

# Downloads <url> to <file> with curl, wget or Python, whichever is installed
download() {
    if command -v curl >/dev/null; then
        curl -fsSL -o "$2" "$1"
    elif command -v wget >/dev/null; then
        wget -q -O "$2" "$1"
    else
        python3 -I -c 'import sys, urllib.request; urllib.request.urlretrieve(sys.argv[1], sys.argv[2])' "$1" "$2"
    fi
}

# Runs a command with its output in a log file, showing the end of the log if it fails
run() {
    local log="$1"; shift
    if ! "$@" >>"$log" 2>&1; then
        echo "Failed: $* (log: $log)" >&2
        tail -n 30 "$log" >&2
        exit 1
    fi
}

# Downloads and unpacks a source archive into $WORK/src/<name>, checking its SHA-256
get_source() {
    local name="$1" url="$2" sha256="$3"
    local archive="$WORK/$name.tar.gz" dir="$WORK/src/$name"
    if [ ! -f "$dir.done" ]; then
        [ -f "$archive" ] || download "$url" "$archive"
        if ! echo "$sha256  $archive" | sha256sum -c --status; then
            echo "SHA-256 mismatch for $archive (expected $sha256)" >&2
            rm -f "$archive"
            exit 1
        fi
        rm -rf "$dir"
        mkdir -p "$dir"
        tar -xzf "$archive" -C "$dir" --strip-components=1
        touch "$dir.done"
    fi
    SOURCE_DIR="$dir"
}

#   cmake_build <name> <source> <prefix or ""> [cmake options...] -- [targets...]
cmake_build() {
    local name="$1" source="$2" prefix="$3"; shift 3
    local options=() targets=()
    while [ $# -gt 0 ] && [ "$1" != "--" ]; do options+=("$1"); shift; done
    [ $# -gt 0 ] && shift
    targets=("$@")
    local build="$WORK/$name-build" log="$WORK/$name.log"
    : >"$log"
    run "$log" cmake -S "$source" -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_POSITION_INDEPENDENT_CODE=ON ${prefix:+"-DCMAKE_INSTALL_PREFIX=$prefix"} "${options[@]}"
    if [ ${#targets[@]} -gt 0 ]; then
        run "$log" cmake --build "$build" -j "$JOBS" --target "${targets[@]}"
    else
        run "$log" cmake --build "$build" -j "$JOBS"
    fi
    if [ -n "$prefix" ]; then run "$log" cmake --install "$build"; fi
}

mkdir -p "$WORK/src"
start=$(date +%s)

# ---- Eigen (libint2's C++ interface; SCESS's own copy) ------------------------------------------------------------
# Installed with libint2, whose CMake package asks for it
if [ ! -f "$WORK/eigen.done" ]; then
    [ -f "$ROOT/Libraries/Eigen/CMakeLists.txt" ] || { echo "Run: git submodule update --init --recursive" >&2; exit 1; }
    step "Installing Eigen (SCESS's Libraries/Eigen) into $LIBINT_PREFIX"
    cmake_build eigen "$ROOT/Libraries/Eigen" "$LIBINT_PREFIX" \
        -DBUILD_TESTING=OFF -DEIGEN_BUILD_DOC=OFF -DEIGEN_BUILD_BLAS=OFF -DEIGEN_BUILD_LAPACK=OFF \
        -DEIGEN_BUILD_PKGCONFIG=OFF --
    touch "$WORK/eigen.done"
fi

# ---- Libxc ------------------------------------------------------------------------------------------------------
if [ ! -f "$WORK/libxc.done" ]; then
    get_source libxc "$LIBXC_URL" "$LIBXC_SHA256"
    step "Building Libxc $LIBXC_VERSION (log: $WORK/libxc.log)"
    cmake_build libxc "$SOURCE_DIR" "$LIBXC_PREFIX" \
        -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF -DENABLE_FORTRAN=OFF -DENABLE_PYTHON=OFF --
    touch "$WORK/libxc.done"
fi

# ---- libcint ----------------------------------------------------------------------------------------------------
if [ ! -f "$WORK/libcint.done" ]; then
    step "Building libcint (Scripts/Build_libcint.sh; log: $WORK/libcint.log)"
    : >"$WORK/libcint.log"
    run "$WORK/libcint.log" "$ROOT/Scripts/Build_libcint.sh" "$LIBCINT_PREFIX"
    touch "$WORK/libcint.done"
fi

# ---- libint2: the generator, and the library source it writes ---------------------------------------------------
export_tarball() { find "$WORK/libint-generator-build" -maxdepth 1 -name "libint-$LIBINT_VERSION*.tgz" 2>/dev/null | head -n 1; }
if [ -z "$(export_tarball)" ]; then
    get_source libint "$LIBINT_URL" "$LIBINT_SHA256"
    step "Building libint2's generator and generating the library (maximum angular momentum $MAX_AM; log: $WORK/libint-generator.log)"
    cmake_build libint-generator "$SOURCE_DIR" "" \
        "-DCMAKE_PREFIX_PATH=$LIBINT_PREFIX" -DLIBINT2_ENABLE_MPFR=OFF -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF \
        -DLIBINT2_REQUIRE_CXX_API_COMPILED=OFF "${LIBINT_OPTIONS[@]}" -- libint-library-export
    [ -n "$(export_tarball)" ] || { echo "libint2's generator did not export the library source" >&2; exit 1; }
fi

# ---- libint2: the library ---------------------------------------------------------------------------------------
if [ ! -f "$WORK/libint-library.done" ]; then
    library_source="$WORK/src/libint-library"
    rm -rf "$library_source"
    mkdir -p "$library_source"
    tar -xzf "$(export_tarball)" -C "$library_source" --strip-components=1
    files=$(find "$library_source/src" -name '*.cc' | wc -l)
    step "Compiling libint2's library ($files sources, $JOBS jobs; log: $WORK/libint-library.log)"
    cmake_build libint-library "$library_source" "$LIBINT_PREFIX" \
        "-DCMAKE_PREFIX_PATH=$LIBINT_PREFIX" -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF -DLIBINT2_ENABLE_MPFR=OFF \
        -DLIBINT2_REQUIRE_CXX_API=ON -DLIBINT2_REQUIRE_CXX_API_COMPILED=OFF -- int-static
    touch "$WORK/libint-library.done"
fi

# ---- Checks -----------------------------------------------------------------------------------------------------
am=$(sed -n 's/^#define LIBINT_MAX_AM \([0-9]*\).*/\1/p' "$LIBINT_PREFIX/include/libint2/config.h")
[ "$am" = "$MAX_AM" ] || { echo "libint2's LIBINT_MAX_AM is '$am', expected $MAX_AM" >&2; exit 1; }
for lib in libint2.a:"$LIBINT_PREFIX" libxc.a:"$LIBXC_PREFIX" libcint.a:"$LIBCINT_PREFIX"; do
    [ -n "$(find "${lib#*:}" -name "${lib%%:*}" | head -n 1)" ] || { echo "${lib%%:*} is missing in ${lib#*:}" >&2; exit 1; }
done

[ "$KEEP_WORK" = 1 ] || rm -rf "$WORK"
step "Done in $(( ($(date +%s) - start) / 60 )) minutes:"
printf '  %-48s %s\n' "libint2 $LIBINT_VERSION (maximum angular momentum $MAX_AM)" "$LIBINT_PREFIX" \
    "Libxc $LIBXC_VERSION" "$LIBXC_PREFIX" "libcint (Scripts/Build_libcint.sh)" "$LIBCINT_PREFIX"
