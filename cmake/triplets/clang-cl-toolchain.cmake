# vcpkg chainload toolchain for the arm64-windows-clangcl triplet: Visual Studio's clang-cl (the
# "C++ Clang tools for Windows" component) with vcpkg's usual Windows settings.
# vcpkg runs ports inside the VS developer environment, which sets VCINSTALLDIR.
file(TO_CMAKE_PATH "$ENV{VCINSTALLDIR}" _vc_dir)
find_program(_clang_cl clang-cl.exe HINTS "${_vc_dir}/Tools/Llvm/ARM64/bin" REQUIRED)
set(CMAKE_C_COMPILER "${_clang_cl}")
set(CMAKE_CXX_COMPILER "${_clang_cl}")
# The Windows SDK's resource compiler, without Ninja's dependency scanning of .rc files: that runs
# them through the C compiler with the resource compiler's flags, and clang-cl takes vcpkg's
# code page flag (/c65001) for a file name
find_program(_rc rc.exe REQUIRED)
set(CMAKE_RC_COMPILER "${_rc}")
set(CMAKE_NINJA_CMCLDEPS_RC OFF)

foreach(_root IN ITEMS "${_VCPKG_ROOT_DIR}" "${Z_VCPKG_ROOT_DIR}" "${VCPKG_ROOT_DIR}" "$ENV{VCPKG_ROOT}")
  if(_root AND EXISTS "${_root}/scripts/toolchains/windows.cmake")
    include("${_root}/scripts/toolchains/windows.cmake")
    return()
  endif()
endforeach()
message(FATAL_ERROR "clang-cl-toolchain.cmake: vcpkg's scripts/toolchains/windows.cmake was not found")
