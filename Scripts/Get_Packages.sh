#!/bin/sh
# Installs the SCESS (and Dahlia) build dependencies on Debian/Ubuntu (tested on Ubuntu 26.04). Run with sudo.
#
#   sudo Scripts/Get_Packages.sh           # this machine's architecture
#   sudo Scripts/Get_Packages.sh --x64     # also the amd64 libraries, for ./cmake.sh --arch x64 on an ARM64 machine
#
# libint2, Libxc and libcint are not installed here: Scripts/Install-Dependencies.sh builds them from source into
# ~/opt (the distribution's libint2 lacks the F12 integrals and its Libxc is older than macOS's and Windows's).
# libgmp-dev is for libint2's generator.
set -e
apt install cmake ninja-build clang lld pkg-config glslc \
    libboost-dev libboost-filesystem-dev libfmt-dev libopenblas-dev liblapacke-dev libgmp-dev \
    libglfw3-dev libglew-dev libglm-dev libfreetype-dev libgtk-3-dev \
    libvulkan-dev mesa-vulkan-drivers

if [ "${1:-}" = --x64 ]; then
    # Multiarch: the amd64 libraries next to the native ones (the x64 build cross-compiles with clang), LLVM's
    # strip and nm (they read x64 binaries), and qemu to run the x64 programs. --force-overwrite: some amd64 -dev
    # packages (libxtst-dev, through GTK) ship a man page that differs from the native package's of the same
    # version, which dpkg otherwise refuses to share.
    dpkg --add-architecture amd64
    apt update
    apt -o Dpkg::Options::=--force-overwrite install llvm qemu-user-binfmt \
        libc6-dev:amd64 libstdc++-15-dev:amd64 libgcc-15-dev:amd64 \
        libboost-dev:amd64 libboost-filesystem-dev:amd64 libfmt-dev:amd64 libopenblas-dev:amd64 \
        liblapacke-dev:amd64 libglfw3-dev:amd64 libfreetype-dev:amd64 libgtk-3-dev:amd64 \
        libvulkan-dev:amd64 mesa-vulkan-drivers:amd64 libgl1-mesa-dri:amd64
fi
