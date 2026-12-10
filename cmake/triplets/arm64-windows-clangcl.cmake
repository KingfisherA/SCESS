# vcpkg triplet: Windows ARM64, static libraries, the shared (DLL) MSVC runtime, compiled with
# clang-cl rather than cl. Used as both the target and the host triplet by cmake.ps1.
set(VCPKG_TARGET_ARCHITECTURE arm64)
set(VCPKG_CRT_LINKAGE dynamic)
set(VCPKG_LIBRARY_LINKAGE static)
# The VS developer environment (MSVC headers and libraries, the Windows SDK, clang-cl), which vcpkg
# otherwise leaves out with a chainloaded toolchain
set(VCPKG_LOAD_VCVARS_ENV ON)
set(VCPKG_CHAINLOAD_TOOLCHAIN_FILE "${CMAKE_CURRENT_LIST_DIR}/clang-cl-toolchain.cmake")
