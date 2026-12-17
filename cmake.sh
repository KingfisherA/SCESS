#!/bin/sh
# CMake wrapper for macOS and Linux (./cmake.ps1 on Windows); every argument is passed through to cmake.
#
# SCESS builds against an installed Dahlia (cmake --install of Dahlia), found through
# DAHLIA_INSTALL_DIR: ../Dahlia/install (../Dahlia/install-x64 for x64) unless it is already set.

#   macOS: Homebrew's LAPACK (keg-only), then Homebrew itself so its packages win over others found via
#          PATH (e.g. a conda fmt whose version doesn't match the Homebrew headers on the include path).
#          The compiler is AppleClang (Xcode's default).
#   Linux: clang and clang++. SCESS is compiled with Clang only, as Dahlia (see CMakeLists.txt); a build
#          directory first configured with another compiler must be deleted.
#
# Linux only: --arch arm64|x64 picks the target architecture (default: the architecture an existing
# build folder was configured for, otherwise this machine's), as Dahlia's cmake.sh. It is taken out of
# the arguments given to cmake. x64 is built with cmake/toolchains/linux-x64-clang.cmake (AVX2:
# -march=x86-64-v3; on an ARM64 machine clang cross-compiles, with the amd64 libraries from
# multiarch, see README.md) against ../Dahlia/install-x64. arm64 is only built on an ARM64 machine.
#
#   ./cmake.sh --arch x64 -S . -B build-x64 -G Ninja -DCMAKE_BUILD_TYPE=Release
#   ./cmake.sh --build build-x64                  # the architecture is read from the build folder
ROOT="$(cd "$(dirname "$0")" && pwd)"

# ---- --arch: taken out of the arguments -----------------------------------------------------------
ARCH=
n=$#
i=0
while [ "$i" -lt "$n" ]; do
    a=$1
    shift
    i=$((i + 1))
    case "$a" in
        --arch)
            if [ "$i" -ge "$n" ]; then
                echo "cmake.sh: --arch needs a value (arm64 or x64)" >&2
                exit 1
            fi
            ARCH=$1
            shift
            i=$((i + 1))
            ;;
        --arch=*) ARCH=${a#--arch=} ;;
        *) set -- "$@" "$a" ;;
    esac
done

# The build folder the command works on: that of --build/--install, otherwise the last -B
build_folder() {
    case "$1" in
        --build | --install) printf '%s\n' "$2"; return ;;
    esac
    folder=
    while [ $# -gt 0 ]; do
        case "$1" in
            -B) folder=$2; shift ;;
            -B?*) folder=${1#-B} ;;
        esac
        shift
    done
    printf '%s\n' "$folder"
}

# Whether the command configures (rather than --build, --install, -E, -P, --help...)
is_configure() {
    case "$1" in
        --build | --install | --open | -E | -P | --help* | --version | -h | -H | --system-information | --workflow)
            return 1 ;;
    esac
    return 0
}

# Whether an option (a regular expression for its start, e.g. -DCMAKE_INSTALL_PREFIX[:=]) was given
has_arg() {
    pattern=$1
    shift
    for a in "$@"; do
        if printf '%s\n' "$a" | grep -Eq "^$pattern"; then return 0; fi
    done
    return 1
}

case "$(uname -s)" in
    Darwin)
        if [ -n "$ARCH" ] && [ "$ARCH" != arm64 ]; then
            echo "cmake.sh: --arch $ARCH is not supported on macOS (only arm64)" >&2
            exit 1
        fi
        export CMAKE_PREFIX_PATH=/opt/homebrew/opt/lapack:/opt/homebrew
        ;;
    Linux)
        export CC=clang CXX=clang++
        case "$(uname -m)" in
            aarch64 | arm64) HOST_ARCH=arm64 ;;
            x86_64 | amd64) HOST_ARCH=x64 ;;
            *) HOST_ARCH=$(uname -m) ;;
        esac
        if [ -z "$ARCH" ]; then
            folder=$(build_folder "$@")
            if [ -n "$folder" ] && [ -f "$folder/CMakeCache.txt" ]; then
                # The target processor CMake recorded when the folder was first configured
                case "$(cat "$folder"/CMakeFiles/*/CMakeSystem.cmake 2>/dev/null |
                        sed -n 's/^set(CMAKE_SYSTEM_PROCESSOR "\(.*\)")$/\1/p' | head -n 1)" in
                    x86_64) ARCH=x64 ;;
                    aarch64 | arm64) ARCH=arm64 ;;
                esac
            fi
        fi
        [ -n "$ARCH" ] || ARCH=$HOST_ARCH
        case "$ARCH" in
            arm64 | x64) ;;
            *)
                echo "cmake.sh: unknown architecture '$ARCH' (use --arch arm64 or --arch x64)" >&2
                exit 1
                ;;
        esac
        if [ "$ARCH" = arm64 ] && [ "$HOST_ARCH" != arm64 ]; then
            echo "cmake.sh: arm64 is only built on an ARM64 machine" >&2
            exit 1
        fi
        if [ "$ARCH" = x64 ] && is_configure "$@"; then
            if ! has_arg '-DCMAKE_TOOLCHAIN_FILE[:=]' "$@"; then
                set -- "-DCMAKE_TOOLCHAIN_FILE=$ROOT/cmake/toolchains/linux-x64-clang.cmake" "$@"
            fi
        fi
        ;;
    *)
        echo "cmake.sh: unsupported system '$(uname -s)' (use ./cmake.ps1 on Windows)" >&2
        exit 1
        ;;
esac

# Dahlia, installed for the same architecture: ../Dahlia/install (../Dahlia/install-x64 for an x64
# build on Linux, Dahlia's ./cmake.sh --arch x64) unless DAHLIA_INSTALL_DIR is already set. It is
# read when a build folder is first configured.
if [ -z "$DAHLIA_INSTALL_DIR" ]; then
    if [ "$ARCH" = x64 ]; then
        DAHLIA_INSTALL_DIR="$(cd "$ROOT/.." && pwd)/Dahlia/install-x64"
    else
        DAHLIA_INSTALL_DIR="$(cd "$ROOT/.." && pwd)/Dahlia/install"
    fi
fi
export DAHLIA_INSTALL_DIR

# Route compiles through ccache when it is installed; CMake reads these at configure time
if command -v ccache >/dev/null 2>&1; then
    export CMAKE_C_COMPILER_LAUNCHER=ccache
    export CMAKE_CXX_COMPILER_LAUNCHER=ccache
fi

exec cmake "$@"
