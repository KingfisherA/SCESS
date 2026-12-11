# Windows installers, made by Inno Setup 6.7 or later. Included from cmake/SCESSPackaging.cmake on
# Windows, after the install rules.
#
#   ./cmake.ps1 -S . -B build-arm64-package -DSCESS_NATIVE_ARCH=OFF       # ARM64
#   ./cmake.ps1 --build build-arm64-package --target package
#   ./cmake.ps1 -Arch x64 -S . -B build-x64                               # x64 (AVX2)
#   ./cmake.ps1 --build build-x64 --target package
#
# makes SCESS-<version>-<arm64|x64>-Setup.exe in the build folder. The package target installs
# SCESS into <build>/Installer, then compiles src/Viewer/Platform/Windows/Installer/SCESS.iss with
# ISCC. Package from a Release build with SCESS_NATIVE_ARCH off (x64 builds have it off already):
# with it on, the quantum chemistry code only runs on CPUs like the one that built it. The
# installer:
#
#   - installs bin\ViewerSCESS.exe, SCESS.exe, QuantumSCESS.dll and Dahlia.dll, and
#     share\scess\Assets, in Program Files, for all users; optionally adds bin to the PATH
#   - installs the Microsoft Visual C++ Redistributable for the architecture (vc_redist.<arch>.exe
#     from Visual Studio, found when configuring) when the runtime is missing or older than the
#     one SCESS was built with
#   - does not install Mesa: the viewer renders with the machine's own GPU driver (it warns when
#     no Vulkan driver is installed), and the x64 installer warns on a CPU without AVX2
#
# Inno Setup: winget install JRSoftware.InnoSetup, or https://jrsoftware.org/isdl.php. ISCC is
# looked for on PATH and in Inno Setup 6's usual install folders, or set SCESS_ISCC.

set(SCESS_INSTALLER_DIR ${SCESS_SRC_DIR}/Viewer/Platform/Windows/Installer)
string(TOLOWER "${CMAKE_CXX_COMPILER_ARCHITECTURE_ID}" SCESS_INSTALLER_ARCH)

set(_scess_pf86 "ProgramFiles(x86)")
find_program(SCESS_ISCC ISCC
  HINTS
    "$ENV{LOCALAPPDATA}/Programs/Inno Setup 6"
    "$ENV{ProgramFiles}/Inno Setup 6"
    "$ENV{${_scess_pf86}}/Inno Setup 6"
    "[HKEY_CURRENT_USER\\SOFTWARE\\Microsoft\\Windows\\CurrentVersion\\Uninstall\\Inno Setup 6_is1;InstallLocation]"
    "[HKEY_LOCAL_MACHINE\\SOFTWARE\\Microsoft\\Windows\\CurrentVersion\\Uninstall\\Inno Setup 6_is1;InstallLocation]"
    "[HKEY_LOCAL_MACHINE\\SOFTWARE\\WOW6432Node\\Microsoft\\Windows\\CurrentVersion\\Uninstall\\Inno Setup 6_is1;InstallLocation]"
  DOC "Inno Setup's command line compiler (ISCC.exe), for the package target")

# The VC++ Redistributable of the toolset SCESS is built with: VCToolsRedistDir is set by the VS
# developer environment (cmake.ps1), and VS's Redist folder is also searched from the compiler's
# path (clang-cl is in VC/Tools/Llvm/<host>/bin)
get_filename_component(_scess_vc_dir "${CMAKE_CXX_COMPILER}/../../../../.." ABSOLUTE)
file(GLOB _scess_redist_dirs LIST_DIRECTORIES true "${_scess_vc_dir}/Redist/MSVC/14.*")
list(SORT _scess_redist_dirs COMPARE NATURAL ORDER DESCENDING)
find_file(SCESS_VC_REDIST vc_redist.${SCESS_INSTALLER_ARCH}.exe
  HINTS "$ENV{VCToolsRedistDir}" ${_scess_redist_dirs}
  NO_DEFAULT_PATH
  DOC "The Microsoft Visual C++ Redistributable the installer includes")

# What stops the package target, if anything
set(SCESS_INSTALLER_PROBLEM "")
if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
  set(SCESS_INSTALLER_PROBLEM "the installer is made from Release builds, and this is a ${CMAKE_BUILD_TYPE} build. Configure a build folder with -DCMAKE_BUILD_TYPE=Release.")
elseif(SCESS_NATIVE_ARCH)
  set(SCESS_INSTALLER_PROBLEM "SCESS_NATIVE_ARCH is on, so the quantum chemistry code only runs on CPUs like this one. Configure a build folder with -DSCESS_NATIVE_ARCH=OFF.")
elseif(NOT SCESS_INSTALLER_ARCH MATCHES "^(x64|arm64)$")
  set(SCESS_INSTALLER_PROBLEM "installers are made for x64 and ARM64, not '${CMAKE_CXX_COMPILER_ARCHITECTURE_ID}'.")
elseif(NOT SCESS_ISCC)
  set(SCESS_INSTALLER_PROBLEM "Inno Setup 6.7 or later was not found. Install it (winget install JRSoftware.InnoSetup) and configure again, or set SCESS_ISCC to ISCC.exe.")
elseif(NOT SCESS_VC_REDIST)
  set(SCESS_INSTALLER_PROBLEM "vc_redist.${SCESS_INSTALLER_ARCH}.exe was not found in Visual Studio's VC\\Redist\\MSVC folder. Set SCESS_VC_REDIST to it.")
endif()

if(SCESS_INSTALLER_PROBLEM)
  message(STATUS "Windows installer (package target): unavailable: ${SCESS_INSTALLER_PROBLEM}")
  add_custom_target(package
    COMMAND ${CMAKE_COMMAND} -E echo "Cannot make the installer: ${SCESS_INSTALLER_PROBLEM}"
    COMMAND ${CMAKE_COMMAND} -E false
    VERBATIM)
  return()
endif()
message(STATUS "Windows installer (package target): ${SCESS_INSTALLER_ARCH}, Inno Setup ${SCESS_ISCC}, "
               "${SCESS_VC_REDIST}")

set(SCESS_INSTALLER_STAGE ${PROJECT_BINARY_DIR}/Installer)
add_custom_target(package
  COMMAND ${CMAKE_COMMAND} -E rm -rf ${SCESS_INSTALLER_STAGE}
  COMMAND ${CMAKE_COMMAND} --install ${PROJECT_BINARY_DIR} --prefix ${SCESS_INSTALLER_STAGE}
  COMMAND ${SCESS_ISCC} /Q
          /DAppVersion=${PROJECT_VERSION}
          /DArch=${SCESS_INSTALLER_ARCH}
          /DStageDir=${SCESS_INSTALLER_STAGE}
          /DVCRedist=${SCESS_VC_REDIST}
          /DOutputDir=${PROJECT_BINARY_DIR}
          ${SCESS_INSTALLER_DIR}/SCESS.iss
  COMMAND ${CMAKE_COMMAND} -E echo
          "Made ${PROJECT_BINARY_DIR}/SCESS-${PROJECT_VERSION}-${SCESS_INSTALLER_ARCH}-Setup.exe"
  COMMENT "Making the SCESS installer (${SCESS_INSTALLER_ARCH})"
  VERBATIM
)
add_dependencies(package SCESS ViewerSCESS)
