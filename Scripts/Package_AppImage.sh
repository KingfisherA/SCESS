#!/bin/sh
# Makes the SCESS AppImage, with Dahlia (../Dahlia), Libxc, libcint and the other
# libraries bundled:
#
#   Scripts/Package_AppImage.sh [--arch arm64|x64]
#
#   build-appimage-<arch>/SCESS-<version>-<aarch64|x86_64>.AppImage
#       ./SCESS-....AppImage                  ViewerSCESS
#       ./SCESS-....AppImage --cli <args>     the SCESS command line program
#
# It runs in the Ubuntu 24.04 build container (../Dahlia/packaging/appimage/container.sh, which
# needs podman or docker) so the AppImage runs on distributions as old as that. On an ARM64 machine
# --arch x64 cross-compiles, as cmake.sh --arch x64 does, and runs the x64 linuxdeploy under qemu
# (qemu-user-binfmt on the host). The first run builds Libxc and libcint for the container
# (Scripts/Install-Dependencies.sh, a few minutes) into build-appimage-<arch>/deps; later runs reuse them.
set -eu
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DAHLIA="$(cd "$ROOT/../Dahlia" 2>/dev/null && pwd)" || {
    echo "Dahlia's working copy is needed next to SCESS (../Dahlia)" >&2; exit 1; }

# Into the build container, unless already in it
if [ ! -f /run/.containerenv ] && [ ! -f /.dockerenv ]; then
    exec "$DAHLIA/packaging/appimage/container.sh" "$ROOT/Scripts/Package_AppImage.sh" "$@"
fi

ARCH=
while [ $# -gt 0 ]; do
    case "$1" in
        --arch) ARCH=$2; shift 2 ;;
        -h | --help) sed -n '2,17p' "$0"; exit 0 ;;
        *) echo "Package_AppImage.sh: unknown option $1 (see --help)" >&2; exit 1 ;;
    esac
done
case "$(uname -m)" in
    aarch64) HOST_ARCH=arm64 ;;
    *) HOST_ARCH=x64 ;;
esac
ARCH=${ARCH:-$HOST_ARCH}
case "$ARCH" in
    arm64) APPIMAGE_ARCH=aarch64 TRIPLET=aarch64-linux-gnu ;;
    x64) APPIMAGE_ARCH=x86_64 TRIPLET=x86_64-linux-gnu ;;
    *) echo "Package_AppImage.sh: unknown architecture '$ARCH' (use arm64 or x64)" >&2; exit 1 ;;
esac
VERSION=$(sed -n 's/^project(SCESS VERSION \([0-9.]*\).*/\1/p' "$ROOT/CMakeLists.txt")
OUT="$ROOT/build-appimage-$ARCH"
APPDIR="$OUT/AppDir"
DEPS="$OUT/deps"
mkdir -p "$OUT"

# ---- Dahlia ---------------------------------------------------------------------------------------
"$DAHLIA/packaging/appimage/build-dahlia.sh" --arch "$ARCH" --build "$OUT/dahlia-build" --prefix "$OUT/dahlia"

# ---- Libxc, libcint (once) ------------------------------------------------------------------------
# Also rebuilt when libcint is from an earlier SCESS, built without the F12 integrals
CINT_LIB="$(find "$DEPS/libcint" -name libcint.a 2>/dev/null | head -n 1)"
if [ ! -d "$DEPS/libxc" ] || [ -z "$CINT_LIB" ] || ! grep -qa int2e_stg_sph "$CINT_LIB"; then
    "$ROOT/Scripts/Install-Dependencies.sh" --arch "$ARCH" --prefix "$DEPS" ${JOBS:+--jobs "$JOBS"}
fi

# ---- SCESS ----------------------------------------------------------------------------------------
# No C++ modules: without this the container's CMake (3.28) scans for them with clang-scan-deps,
# which Ubuntu 24.04's clang package lacks. SCESS_NATIVE_ARCH is given because a build folder from an
# earlier run keeps its old value.
DAHLIA_INSTALL_DIR="$OUT/dahlia" "$ROOT/cmake.sh" --arch "$ARCH" -S "$ROOT" -B "$OUT/build" -G Ninja \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/usr -DCMAKE_CXX_SCAN_FOR_MODULES=OFF \
    -DSCESS_NATIVE_ARCH=OFF \
    "-DSCESS_DAHLIA_INSTALL_DIR=$OUT/dahlia" \
    "-DSCESS_LIBCINT_ROOT=$DEPS/libcint" \
    "-DSCESS_LIBXC_ROOT=$DEPS/libxc"
"$ROOT/cmake.sh" --build "$OUT/build" ${JOBS:+-j "$JOBS"}

rm -rf "$APPDIR"
DESTDIR="$APPDIR" cmake --install "$OUT/build" --strip
"$DAHLIA/packaging/appimage/install-dahlia-runtime.sh" "$OUT/dahlia-build" "$APPDIR"
"$DAHLIA/packaging/appimage/prepare-appdir.sh" "$APPDIR" scess scess io.github.kingfishera.SCESS

# ---- AppImage -------------------------------------------------------------------------------------
TOOLS="$OUT/tools"
"$DAHLIA/packaging/appimage/fetch-tools.sh" --arch "$ARCH" "$TOOLS"
if [ "$ARCH" != "$HOST_ARCH" ]; then
    # The GTK plugin asks pkg-config where GTK's modules are: the amd64 packages'
    export PKG_CONFIG_LIBDIR="/usr/lib/$TRIPLET/pkgconfig:/usr/share/pkgconfig"
    # and dpkg-architecture for the multiarch library folder: the target's, not the container's
    export DEB_HOST_MULTIARCH="$TRIPLET"
fi
cd "$OUT"
# The binaries were stripped by cmake --install --strip (LLVM's strip, which reads x64 binaries);
# linuxdeploy's strip is the host's. The Vulkan loader must be the host's, which matches its drivers.
env PATH="$TOOLS:$PATH" NO_STRIP=1 DEPLOY_GTK_VERSION=3 ARCH="$APPIMAGE_ARCH" \
    LD_LIBRARY_PATH="$APPDIR/usr/lib:$APPDIR/usr/lib/scess" \
    LDAI_OUTPUT="SCESS-$VERSION-$APPIMAGE_ARCH.AppImage" \
    "$TOOLS/linuxdeploy-$APPIMAGE_ARCH.AppImage" --appdir "$APPDIR" \
        --executable "$APPDIR/usr/bin/ViewerSCESS" \
        --executable "$APPDIR/usr/bin/SCESS" \
        --desktop-file "$APPDIR/usr/share/applications/io.github.kingfishera.SCESS.desktop" \
        --icon-file "$APPDIR/usr/share/icons/hicolor/512x512/apps/io.github.kingfishera.SCESS.png" \
        --custom-apprun "$ROOT/packaging/appimage/AppRun" \
        --exclude-library 'libvulkan.so*' \
        --plugin gtk --output appimage
echo "Made $OUT/SCESS-$VERSION-$APPIMAGE_ARCH.AppImage"
