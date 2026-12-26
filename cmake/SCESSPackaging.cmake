# Install rules, and the packages made from them: a Debian package on Linux (CPack, below) and
# installers on Windows (Inno Setup, cmake/SCESSInstaller.cmake). Included from the top level
# CMakeLists.txt on Linux and Windows.
#
# Linux:
#
#   ./cmake.sh -B build                              # Release by default
#   cmake --build build --target package             # or: cd build && cpack
#
# makes build/scess_<version>_<arch>.deb:
#
#   /usr/bin/SCESS, /usr/bin/ViewerSCESS
#   /usr/lib/scess/libQuantumSCESS.so                 private library, found through RUNPATH
#   /usr/share/scess/Assets                           basis sets, fonts, molecules... (found by
#                                                     Resources/AssetFolder.cpp from the executable's
#                                                     location, so any prefix works)
#   /usr/share/applications/scess.desktop, the icon and the AppStream metadata
#
# Libxc and libcint are linked statically, so the package doesn't need them. It depends on
# Dahlia's libdahlia package (Dahlia's cmake/DahliaPackaging.cmake); the other library
# dependencies (OpenBLAS, LAPACKE, GTK, Boost...) are worked out from the binaries by
# dpkg-shlibdeps. Package from a Release build, against a Release install of Dahlia, with
# SCESS_NATIVE_ARCH off (the default): with it on, the package target only reports an error.
#
# Windows: bin\SCESS.exe and ViewerSCESS.exe with QuantumSCESS.dll and Dahlia.dll beside them
# (Windows has no rpath), and share\scess\Assets; cmake/SCESSInstaller.cmake makes the installers.

include(GNUInstallDirs)

if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
  message(STATUS "Packages: this is a ${CMAKE_BUILD_TYPE} build; package from a Release build")
endif()

# ---- Install rules --------------------------------------------------------------------------------
install(TARGETS SCESS ViewerSCESS RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
if(WIN32)
  # QuantumSCESS.dll and Dahlia.dll next to the executables. Only their own runtime DLLs are
  # installed, never Mesa's (SCESS_USE_MESA copies those into the build folder only), so the
  # installed viewer renders with the machine's own GPU driver.
  install(FILES $<TARGET_RUNTIME_DLLS:ViewerSCESS> DESTINATION ${CMAKE_INSTALL_BINDIR})
else()
  set(SCESS_INSTALL_PRIVATE_LIBDIR ${CMAKE_INSTALL_LIBDIR}/scess)
  set_target_properties(SCESS ViewerSCESS PROPERTIES
    INSTALL_RPATH "$ORIGIN/../${SCESS_INSTALL_PRIVATE_LIBDIR}")
  install(TARGETS QuantumSCESS LIBRARY DESTINATION ${SCESS_INSTALL_PRIVATE_LIBDIR})
endif()
# The macOS and Windows icons are not needed
install(DIRECTORY ${SCESS_ASSETS_DIR}/
  DESTINATION ${CMAKE_INSTALL_DATADIR}/scess/Assets
  PATTERN "*.icns" EXCLUDE
  PATTERN "*.ico" EXCLUDE
  # Folder metadata macOS and Windows Explorer leave behind
  PATTERN ".DS_Store" EXCLUDE
  PATTERN "._*" EXCLUDE
  PATTERN "Thumbs.db" EXCLUDE
  PATTERN "desktop.ini" EXCLUDE)

if(WIN32)
  include(SCESSInstaller)
  return()
endif()

install(FILES ${SCESS_SRC_DIR}/Viewer/Platform/Linux/scess.desktop
  DESTINATION ${CMAKE_INSTALL_DATADIR}/applications)
# AppStream metadata (software centres, and the Flatpak and AppImage packages in packaging/)
install(FILES ${PROJECT_SOURCE_DIR}/packaging/io.github.kingfishera.SCESS.metainfo.xml
  DESTINATION ${CMAKE_INSTALL_DATADIR}/metainfo)
install(FILES "${SCESS_ASSETS_DIR}/Icon/SCESS Icon.png"
  DESTINATION ${CMAKE_INSTALL_DATADIR}/icons/hicolor/512x512/apps RENAME scess.png)
install(FILES "${SCESS_ASSETS_DIR}/Icon/SCESS Icon.svg"
  DESTINATION ${CMAKE_INSTALL_DATADIR}/icons/hicolor/scalable/apps RENAME scess.svg)

# ---- Package --------------------------------------------------------------------------------------
if(SCESS_NATIVE_ARCH)
  set(SCESS_DEB_PROBLEM "SCESS_NATIVE_ARCH is on, so the quantum chemistry code may only run on CPUs like this one. Configure with -DSCESS_NATIVE_ARCH=OFF.")
  message(STATUS "Debian package (package target): unavailable: ${SCESS_DEB_PROBLEM}")
  # From an earlier configure with it off: cpack would still use it
  file(REMOVE ${PROJECT_BINARY_DIR}/CPackConfig.cmake)
  add_custom_target(package
    COMMAND ${CMAKE_COMMAND} -E echo "Cannot make the Debian package: ${SCESS_DEB_PROBLEM}"
    COMMAND ${CMAKE_COMMAND} -E false
    VERBATIM)
  return()
endif()

set(SCESS_PACKAGE_MAINTAINER "Kingfishera" CACHE STRING
  "Maintainer field of the Debian package, e.g. \"Name <email>\"")

set(CPACK_GENERATOR DEB)
set(CPACK_PACKAGE_NAME scess)
set(CPACK_PACKAGE_VENDOR Kingfishera)
set(CPACK_PACKAGE_VERSION ${PROJECT_VERSION})
set(CPACK_PACKAGE_CONTACT "${SCESS_PACKAGE_MAINTAINER}")
set(CPACK_PACKAGING_INSTALL_PREFIX /usr)
set(CPACK_STRIP_FILES ON)
set(CPACK_PACKAGE_DIRECTORY ${PROJECT_BINARY_DIR})
set(CPACK_INSTALL_DEFAULT_DIRECTORY_PERMISSIONS
  OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)

set(CPACK_DEBIAN_FILE_NAME DEB-DEFAULT)
# The architecture built for, not the building machine's (dpkg --print-architecture, CPack's default):
# they differ when cross-compiling (cmake.sh --arch x64 on an ARM64 machine)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
  set(CPACK_DEBIAN_PACKAGE_ARCHITECTURE amd64)
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64|ARM64)$")
  set(CPACK_DEBIAN_PACKAGE_ARCHITECTURE arm64)
endif()
set(CPACK_DEBIAN_PACKAGE_RELEASE 1)
set(CPACK_DEBIAN_PACKAGE_MAINTAINER "${SCESS_PACKAGE_MAINTAINER}")
set(CPACK_DEBIAN_PACKAGE_SECTION science)
set(CPACK_DEBIAN_PACKAGE_SHLIBDEPS ON)
# libDahlia is not part of this package: let dpkg-shlibdeps find it in the Dahlia install. It
# belongs to no installed package there, so the libdahlia dependency is given below.
set(CPACK_DEBIAN_PACKAGE_SHLIBDEPS_PRIVATE_DIRS "${SCESS_DAHLIA_INSTALL_DIR}/${CMAKE_INSTALL_LIBDIR}")

# libDahlia's SONAME changes with the minor version (0.x minors may break compatibility)
string(REGEX MATCH "^([0-9]+)\\.([0-9]+)" _ "${Dahlia_VERSION}")
math(EXPR SCESS_DAHLIA_NEXT_MINOR "${CMAKE_MATCH_2} + 1")
set(CPACK_DEBIAN_PACKAGE_DEPENDS
  "libdahlia (>= ${Dahlia_VERSION}), libdahlia (<< ${CMAKE_MATCH_1}.${SCESS_DAHLIA_NEXT_MINOR}~)")

set(CPACK_DEBIAN_PACKAGE_DESCRIPTION "Quantum chemistry program and molecular viewer\nSCESS runs Hartree-Fock, DFT, correlated and relativistic (Dirac-Hartree-Fock)\ncalculations: SCESS from the command line, ViewerSCESS with a molecular viewer\nrendered with OpenGL or Vulkan by the Dahlia graphics engine.")

include(CPack)
