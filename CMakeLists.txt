# Build script for SCESS (Schrödinger's Cat's Electronic System Solver)
#
#   ./cmake.sh -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release    # macOS (./cmake.ps1 on Windows)
#   ./cmake.sh --build build
#   ./cmake.sh --arch x64 -S . -B build-x64 -G Ninja                # Linux x64 (AVX2), see cmake.sh
#
# Outputs, one folder per target:
#   build/QuantumSCESS   libQuantumSCESS, the shared library with the quantum chemistry code
#   build/SCESS          SCESS, the command line driver
#   build/ViewerSCESS    ViewerSCESS, the graphical viewer
#                        (macOS: ViewerSCESS.app via cmake --build build --target ViewerSCESSApp)
#   build/SCESS-<version>-<arch>.dmg   macOS disk image of the viewer (cmake --build build --target package)
#
# SCESS builds against an installed Dahlia graphics engine (cmake --install of Dahlia):
# SCESS_DAHLIA_INSTALL_DIR, from the DAHLIA_INSTALL_DIR environment variable (cmake.sh and cmake.ps1
# set it), or ../Dahlia/install.

# 3.24 for $<LINK_LIBRARY:FRAMEWORK,...> (also Dahlia's minimum)
cmake_minimum_required(VERSION 3.24...4.0)

# ---- Compiler: Clang only -------------------------------------------------------------------------
# SCESS is compiled with Clang on every platform, as Dahlia: AppleClang on macOS, clang-cl on Windows
# (cmake.ps1 selects it) and clang on Linux. On Linux clang is selected here, before project(), unless
# a compiler is given with -DCMAKE_<LANG>_COMPILER; CC and CXX in the environment are ignored. Any
# other compiler is an error (below).
if(CMAKE_HOST_SYSTEM_NAME STREQUAL "Linux" AND NOT CMAKE_TOOLCHAIN_FILE)
  if(NOT DEFINED CMAKE_C_COMPILER)
    find_program(SCESS_CLANG clang REQUIRED)
    set(CMAKE_C_COMPILER ${SCESS_CLANG})
  endif()
  if(NOT DEFINED CMAKE_CXX_COMPILER)
    find_program(SCESS_CLANGXX clang++ REQUIRED)
    set(CMAKE_CXX_COMPILER ${SCESS_CLANGXX})
  endif()
endif()

# Release unless a build type is given. Set before project(), which makes single configuration
# MSVC builds Debug otherwise.
if(NOT DEFINED CMAKE_BUILD_TYPE AND NOT DEFINED ENV{CMAKE_BUILD_TYPE})
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type")
endif()

project(SCESS VERSION 1.0.0 LANGUAGES C CXX)
if(APPLE)
  # nfd's macOS file dialog is Objective-C
  enable_language(OBJC)
endif()

# Clang (Clang, AppleClang or clang-cl) for every language
foreach(LANG C CXX)
  if(NOT CMAKE_${LANG}_COMPILER_ID MATCHES "Clang")
    message(FATAL_ERROR "SCESS must be compiled with Clang, but the ${LANG} compiler is "
                        "${CMAKE_${LANG}_COMPILER_ID} (${CMAKE_${LANG}_COMPILER}). Use ./cmake.sh (macOS, Linux) or "
                        "./cmake.ps1 (Windows), or pass -DCMAKE_C_COMPILER=clang "
                        "-DCMAKE_CXX_COMPILER=clang++. "
                        "If this build directory was configured with another compiler, delete it first.")
  endif()
endforeach()

# ---- Build type -----------------------------------------------------------------------------------
get_property(SCESS_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
set(SCESS_BUILD_TYPES Debug Release)
if(SCESS_MULTI_CONFIG)
  set(CMAKE_CONFIGURATION_TYPES ${SCESS_BUILD_TYPES} CACHE STRING "" FORCE)
else()
  if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  endif()
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS ${SCESS_BUILD_TYPES})
  if(NOT CMAKE_BUILD_TYPE IN_LIST SCESS_BUILD_TYPES)
    message(FATAL_ERROR "CMAKE_BUILD_TYPE must be one of: ${SCESS_BUILD_TYPES} (got '${CMAKE_BUILD_TYPE}')")
  endif()
endif()

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
# SCESS has no C++20 modules: don't scan every source for them, which preprocesses it a second time
# (with libint2's and Eigen's headers, that took more memory than an 8 GB machine has with MSVC)
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

set(SCESS_SRC_DIR ${PROJECT_SOURCE_DIR}/src)
set(SCESS_LIB_DIR ${PROJECT_SOURCE_DIR}/Libraries)
set(SCESS_ASSETS_DIR ${PROJECT_SOURCE_DIR}/Assets)

list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)
include(SCESSHelpers)

# ---- Options --------------------------------------------------------------------------------------
if(WIN32)
  # Software rendering on a machine without a GPU driver (e.g. a VM): Dahlia's
  # Scripts/Install-Mesa.ps1 installs Mesa, and cmake.ps1 sets DH_MESA_DIR to it
  option(SCESS_USE_MESA "Run the viewer's OpenGL backend on Mesa llvmpipe (copies Mesa's opengl32.dll)" OFF)
  set(SCESS_MESA_DIR "$ENV{DH_MESA_DIR}" CACHE PATH "Mesa installation (Dahlia's Scripts/Install-Mesa.ps1)")
  if(SCESS_USE_MESA AND NOT EXISTS ${SCESS_MESA_DIR}/bin/opengl32.dll)
    message(FATAL_ERROR "SCESS_USE_MESA is ON but Mesa was not found in '${SCESS_MESA_DIR}'. "
                        "Run Dahlia's Scripts/Install-Mesa.ps1 or set SCESS_MESA_DIR.")
  endif()
endif()

# ---- Dependencies ---------------------------------------------------------------------------------
find_package(Boost CONFIG REQUIRED COMPONENTS filesystem)
find_package(fmt CONFIG REQUIRED)

if(WIN32)
  # libint2, Libxc, OpenBLAS (LAPACK) and libcint from Scripts/Install-Dependencies.ps1
  include(SCESSWindowsDependencies)
else()
  # Libint2 comes only from SCESS_LIBINT2_ROOT (the static build, lib/libint2.a), never from a system
  # install. Libint2_DIR is cleared first so a stale cached path (e.g. /usr/local) cannot win. On Linux,
  # Scripts/Install-Dependencies.sh builds it (angular momentum 6) into ~/opt/libint2-am6.
  # When cross-compiling (cmake.sh --arch x64 on an ARM64 machine), libint2, libcint and Libxc are
  # looked for in ~/opt/<processor> (~/opt/x86_64: Install-Dependencies.sh --arch x64) instead of ~/opt.
  if(CMAKE_SYSTEM_PROCESSOR STREQUAL CMAKE_HOST_SYSTEM_PROCESSOR)
    set(SCESS_DEPS_DEFAULT_PREFIX "$ENV{HOME}/opt")
  else()
    set(SCESS_DEPS_DEFAULT_PREFIX "$ENV{HOME}/opt/${CMAKE_SYSTEM_PROCESSOR}")
  endif()
  if(APPLE)
    set(SCESS_LIBINT2_DEFAULT_ROOT "${SCESS_DEPS_DEFAULT_PREFIX}/libint2-am7")
  else()
    set(SCESS_LIBINT2_DEFAULT_ROOT "${SCESS_DEPS_DEFAULT_PREFIX}/libint2-am6")
  endif()
  set(SCESS_LIBINT2_ROOT "${SCESS_LIBINT2_DEFAULT_ROOT}" CACHE PATH "Libint2 install prefix")
  unset(Libint2_DIR CACHE)
  find_package(Libint2 CONFIG REQUIRED NO_DEFAULT_PATH PATHS "${SCESS_LIBINT2_ROOT}")
  if(NOT TARGET Libint2::int-static)
    message(FATAL_ERROR "Libint2 in ${SCESS_LIBINT2_ROOT} does not provide the static library (Libint2::int-static)")
  endif()
  # Apple clang searches /usr/local/include before every -isystem directory, so the headers of an older libint2
  # installed there would shadow these ones (and not match this libint2.a: the first integral then crashes). Passing
  # them with -I puts them first.
  set_property(TARGET Libint2::int-static PROPERTY SYSTEM OFF)
  message(STATUS "Using Libint2 ${Libint2_VERSION} from: ${Libint2_DIR}")

  # libcint provides the spinor integrals for Dirac-Hartree-Fock. Like Libint2 it comes only from its static build
  # (Scripts/Build_libcint.sh), never from a system install or the copy bundled with PySCF.
  set(SCESS_LIBCINT_ROOT "${SCESS_DEPS_DEFAULT_PREFIX}/libcint" CACHE PATH "libcint install prefix")
  unset(SCESS_LIBCINT_INCLUDE_DIR CACHE)
  unset(SCESS_LIBCINT_LIBRARY CACHE)
  find_path(SCESS_LIBCINT_INCLUDE_DIR cint.h NO_DEFAULT_PATH PATHS "${SCESS_LIBCINT_ROOT}/include")
  find_library(SCESS_LIBCINT_LIBRARY NAMES libcint.a NO_DEFAULT_PATH
               PATHS "${SCESS_LIBCINT_ROOT}/lib" "${SCESS_LIBCINT_ROOT}/lib64")
  if(NOT SCESS_LIBCINT_INCLUDE_DIR OR NOT SCESS_LIBCINT_LIBRARY)
    message(FATAL_ERROR "libcint was not found in ${SCESS_LIBCINT_ROOT}: build it with Scripts/Build_libcint.sh "
                        "(or set SCESS_LIBCINT_ROOT to its install prefix)")
  endif()
  add_library(libcint::cint STATIC IMPORTED)
  set_target_properties(libcint::cint PROPERTIES
    IMPORTED_LOCATION "${SCESS_LIBCINT_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${SCESS_LIBCINT_INCLUDE_DIR}")
  set_property(TARGET libcint::cint PROPERTY INTERFACE_LINK_LIBRARIES m)
  message(STATUS "Using libcint from: ${SCESS_LIBCINT_LIBRARY}")
  # Libxc: Scripts/Install-Dependencies.sh's build (Linux, ~/opt/libxc) when it is there, otherwise one found on
  # the usual paths (Homebrew's on macOS)
  set(SCESS_LIBXC_ROOT "${SCESS_DEPS_DEFAULT_PREFIX}/libxc" CACHE PATH "Libxc install prefix (searched first)")
  find_package(Libxc CONFIG REQUIRED HINTS "${SCESS_LIBXC_ROOT}")
  message(STATUS "Using Libxc ${Libxc_VERSION} from: ${Libxc_DIR}")
  find_package(LAPACK REQUIRED)
  find_library(LIB_LAPACKE lapacke REQUIRED)
endif()

# Dahlia, installed (cmake --install of Dahlia). This provides the Dahlia::Dahlia,
# Dahlia::DahliaTools and Dahlia::ImGui targets and dahlia_compile_shaders() (which needs glslc).
set(SCESS_DAHLIA_INSTALL_DIR "$ENV{DAHLIA_INSTALL_DIR}" CACHE PATH "Path to the installed Dahlia graphics engine")
if(NOT SCESS_DAHLIA_INSTALL_DIR)
  set(SCESS_DAHLIA_INSTALL_DIR "${PROJECT_SOURCE_DIR}/../Dahlia/install" CACHE PATH
      "Path to the installed Dahlia graphics engine" FORCE)
endif()
get_filename_component(SCESS_DAHLIA_INSTALL_DIR "${SCESS_DAHLIA_INSTALL_DIR}" ABSOLUTE)
find_package(Dahlia CONFIG PATHS "${SCESS_DAHLIA_INSTALL_DIR}" NO_DEFAULT_PATH)
if(NOT Dahlia_FOUND)
  message(FATAL_ERROR "Cannot find an installed Dahlia in \"${SCESS_DAHLIA_INSTALL_DIR}\". Install "
                      "Dahlia (cmake --install of its build, or ./cmake.ps1 --install on Windows), "
                      "and set DAHLIA_INSTALL_DIR or -DSCESS_DAHLIA_INSTALL_DIR=... to where it is.")
endif()
message(STATUS "Using Dahlia ${Dahlia_VERSION} from \"${Dahlia_DIR}\"")

# Git submodules: ImPlot, nfd and the header only libraries
add_subdirectory(Libraries)

# ---- Targets --------------------------------------------------------------------------------------
include(QuantumSCESS)
include(SCESS)
include(ViewerSCESS)

# ---- Packaging ------------------------------------------------------------------------------------
# Install rules, and cmake --build <build> --target package: a Debian package on Linux (CPack), an
# installer on Windows (Inno Setup), a disk image on macOS (dmgbuild)
if((CMAKE_SYSTEM_NAME STREQUAL "Linux" OR WIN32) AND PROJECT_IS_TOP_LEVEL)
  include(SCESSPackaging)
elseif(APPLE AND PROJECT_IS_TOP_LEVEL)
  include(SCESSDmg)
endif()
