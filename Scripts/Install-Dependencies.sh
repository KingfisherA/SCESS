#!/bin/bash
# Builds the quantum chemistry libraries SCESS needs that Linux distributions don't package in a usable form, from
# source with Clang, as static, position independent libraries (they are linked into libQuantumSCESS.so). The Linux
# counterpart of Scripts/Install-Dependencies.ps1 (Windows):
#
#   libcint   Gaussian integrals (Hartree-Fock, gradients, F12, DHF spinors)   v6.1.3 with the F12 integrals,
#             through Scripts/Build_libcint.sh (Ubuntu's libcint-dev is shared and built without them)
#   Libxc     exchange-correlation functionals   v7.1.2 (Ubuntu 26.04 has 5.2.3; macOS and Windows use 7)
#
#   Scripts/Install-Dependencies.sh [--arch arm64|x64] [--prefix <dir>] [--jobs <n>] [--keep-work] [--uninstall]
#
# Installs into <prefix> (default ~/opt), where SCESS's CMakeLists.txt looks on Linux:
#
#   <prefix>/libcint         libcint (lib/libcint.a)
#   <prefix>/libxc           Libxc (lib/libxc.a, CMake package)
#
# --arch picks the architecture the libraries are built for (default: this machine's), as cmake.sh's --arch does for
# SCESS. x64 is built with cmake/toolchains/linux-x64-clang.cmake (AVX2). On an ARM64 machine that cross-compiles,
# and the default prefix is ~/opt/x86_64, where SCESS's CMakeLists.txt looks when cross-compiling.
#
# BLAS, LAPACK and LAPACKE come from the distribution (libopenblas-dev, liblapacke-dev). Sources are downloaded with
# curl, wget or Python's urllib, and checked against their SHA-256. No root rights are needed. Both libraries take a
# few minutes. Finished steps are not repeated when the script is run again after a failure; the work folder
# (<prefix>/scess-deps-work) is removed at the end unless --keep-work is given. --uninstall also removes the libint2
# builds (<prefix>/libint2-am<n>) that earlier versions of SCESS used.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PREFIX=
ARCH=
JOBS=3
KEEP_WORK=0
UNINSTALL=0
while [ $# -gt 0 ]; do
    case "$1" in
        --arch) ARCH="$2"; shift 2 ;;
        --arch=*) ARCH="${1#--arch=}"; shift ;;
        --prefix) PREFIX="$2"; shift 2 ;;
        --jobs) JOBS="$2"; shift 2 ;;
        --keep-work) KEEP_WORK=1; shift ;;
        --uninstall) UNINSTALL=1; shift ;;
        -h|--help) sed -n '2,/^set -euo pipefail/p' "$0" | sed '$d'; exit 0 ;;
        *) echo "Unknown option: $1 (see --help)" >&2; exit 1 ;;
    esac
done

# The target architecture: x64 is built with the toolchain file (cross-compiling on an ARM64 machine)
case "$(uname -m)" in
    aarch64 | arm64) HOST_ARCH=arm64 ;;
    x86_64 | amd64) HOST_ARCH=x64 ;;
    *) HOST_ARCH="$(uname -m)" ;;
esac
ARCH="${ARCH:-$HOST_ARCH}"
TOOLCHAIN=()
case "$ARCH" in
    x64) TOOLCHAIN=("-DCMAKE_TOOLCHAIN_FILE=$ROOT/cmake/toolchains/linux-x64-clang.cmake") ;;
    arm64) [ "$HOST_ARCH" = arm64 ] || { echo "arm64 is only built on an ARM64 machine" >&2; exit 1; } ;;
    *) echo "Unknown architecture '$ARCH' (use --arch arm64 or --arch x64)" >&2; exit 1 ;;
esac
if [ -z "$PREFIX" ]; then
    if [ "$ARCH" = "$HOST_ARCH" ]; then PREFIX="$HOME/opt"; else PREFIX="$HOME/opt/x86_64"; fi
fi
mkdir -p "$PREFIX"
PREFIX="$(cd "$PREFIX" && pwd)"

LIBXC_PREFIX="$PREFIX/libxc"
LIBCINT_PREFIX="$PREFIX/libcint"
WORK="$PREFIX/scess-deps-work"

if [ "$UNINSTALL" = 1 ]; then
    rm -rf "$LIBXC_PREFIX" "$LIBCINT_PREFIX" "$WORK" "$PREFIX"/libint2-am*
    echo "Removed SCESS's dependencies from $PREFIX"
    exit 0
fi

# Sources, checked against their SHA-256 (the same as Install-Dependencies.ps1)
LIBXC_VERSION=7.1.2
LIBXC_URL="https://gitlab.com/libxc/libxc/-/archive/$LIBXC_VERSION/libxc-$LIBXC_VERSION.tar.gz"
LIBXC_SHA256=c517ce61820ea8114664a4280b6a6bc74a4f22f1fd1ea4ddecd6df0caeeae4f4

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
# Built for the target architecture: pass "${TOOLCHAIN[@]}" among the options (the host's otherwise)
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

# ---- Libxc ------------------------------------------------------------------------------------------------------
if [ ! -f "$WORK/libxc.done" ]; then
    get_source libxc "$LIBXC_URL" "$LIBXC_SHA256"
    step "Building Libxc $LIBXC_VERSION (log: $WORK/libxc.log)"
    cmake_build libxc "$SOURCE_DIR" "$LIBXC_PREFIX" "${TOOLCHAIN[@]}" \
        -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF -DENABLE_FORTRAN=OFF -DENABLE_PYTHON=OFF --
    touch "$WORK/libxc.done"
fi

# ---- libcint ----------------------------------------------------------------------------------------------------
# Always rebuilt when the script runs, so a libcint installed for an earlier SCESS (without the F12 integrals) is
# replaced
if [ ! -f "$WORK/libcint.done" ]; then
    step "Building libcint with the F12 integrals (Scripts/Build_libcint.sh; log: $WORK/libcint.log)"
    : >"$WORK/libcint.log"
    if [ ${#TOOLCHAIN[@]} -gt 0 ]; then
        run "$WORK/libcint.log" env "CMAKE_TOOLCHAIN_FILE=${TOOLCHAIN[0]#-DCMAKE_TOOLCHAIN_FILE=}" \
            "$ROOT/Scripts/Build_libcint.sh" "$LIBCINT_PREFIX"
    else
        run "$WORK/libcint.log" "$ROOT/Scripts/Build_libcint.sh" "$LIBCINT_PREFIX"
    fi
    touch "$WORK/libcint.done"
fi

# ---- Checks -----------------------------------------------------------------------------------------------------
for lib in libxc.a:"$LIBXC_PREFIX" libcint.a:"$LIBCINT_PREFIX"; do
    [ -n "$(find "${lib#*:}" -name "${lib%%:*}" | head -n 1)" ] || { echo "${lib%%:*} is missing in ${lib#*:}" >&2; exit 1; }
done

[ "$KEEP_WORK" = 1 ] || rm -rf "$WORK"
step "Done in $(( ($(date +%s) - start) / 60 )) minutes:"
printf '  %-48s %s\n' "libcint (Scripts/Build_libcint.sh, with F12)" "$LIBCINT_PREFIX" \
    "Libxc $LIBXC_VERSION" "$LIBXC_PREFIX"
