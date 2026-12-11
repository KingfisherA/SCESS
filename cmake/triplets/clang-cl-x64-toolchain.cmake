# vcpkg chainload toolchain for the x64-windows-clangcl triplet: clang-cl-toolchain.cmake's
# clang-cl (the native ARM64 one on an ARM64 machine) told to compile for x64 (--target).
set(CMAKE_C_COMPILER_TARGET x86_64-pc-windows-msvc)
set(CMAKE_CXX_COMPILER_TARGET x86_64-pc-windows-msvc)
set(CMAKE_ASM_COMPILER_TARGET x86_64-pc-windows-msvc)
include("${CMAKE_CURRENT_LIST_DIR}/clang-cl-toolchain.cmake")
