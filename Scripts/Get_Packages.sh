#!/bin/sh
# Installs the SCESS (and Dahlia) build dependencies on Debian/Ubuntu (tested on Ubuntu 26.04). Run with sudo.
#
# libint2, Libxc and libcint are not installed here: Scripts/Install-Dependencies.sh builds them from source into
# ~/opt (the distribution's libint2 lacks the F12 integrals and its Libxc is older than macOS's and Windows's).
# libgmp-dev is for libint2's generator.
apt install cmake ninja-build clang lld pkg-config glslc \
    libboost-dev libboost-filesystem-dev libfmt-dev libopenblas-dev liblapacke-dev libgmp-dev \
    libglfw3-dev libglew-dev libglm-dev libfreetype-dev libgtk-3-dev \
    libvulkan-dev mesa-vulkan-drivers
