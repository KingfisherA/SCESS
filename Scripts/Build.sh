#!/bin/sh
# Configures SCESS into ./build and builds it (from any directory)
#
#   Scripts/Build.sh [--arch x64] [Debug|Release] [cmake --build options...]
#
# e.g. Scripts/Build.sh Release --target ViewerSCESSApp
# --arch x64 (Linux) builds for x64 (AVX2) into ./build-x64 instead, see cmake.sh.
set -eu

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BUILD="$ROOT/build"
ARCH=
if [ "${1:-}" = --arch ]; then
    [ $# -ge 2 ] || { echo "Build.sh: --arch needs a value (arm64 or x64)" >&2; exit 1; }
    ARCH="$2"
    shift 2
    if [ "$ARCH" = x64 ]; then BUILD="$ROOT/build-x64"; fi
fi
CONFIG="${1:-Release}"
[ $# -gt 0 ] && shift

# cmake.sh adds Homebrew's LAPACK on macOS, selects clang on Linux (and the x64 toolchain for --arch x64),
# and uses ccache when available
"$ROOT/cmake.sh" ${ARCH:+--arch "$ARCH"} -S "$ROOT" -B "$BUILD" -G Ninja -DCMAKE_BUILD_TYPE="$CONFIG"
"$ROOT/cmake.sh" --build "$BUILD" "$@"
