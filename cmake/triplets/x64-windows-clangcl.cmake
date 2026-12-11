# vcpkg triplet: Windows x64, static libraries, the shared (DLL) MSVC runtime, compiled with
# clang-cl rather than cl, for CPUs with AVX2 (/arch:AVX2: Haswell, Zen and later). Used as the
# target triplet by cmake.ps1 -Arch x64. On an ARM64 machine the host triplet stays
# arm64-windows-clangcl, so build tools run natively, and the native ARM64 clang-cl cross-compiles
# (clang-cl-x64-toolchain.cmake).
set(VCPKG_TARGET_ARCHITECTURE x64)
set(VCPKG_CRT_LINKAGE dynamic)
set(VCPKG_LIBRARY_LINKAGE static)
set(VCPKG_C_FLAGS "/arch:AVX2")
set(VCPKG_CXX_FLAGS "/arch:AVX2")
# The VS developer environment (MSVC headers and libraries, the Windows SDK, clang-cl), which vcpkg
# otherwise leaves out with a chainloaded toolchain
set(VCPKG_LOAD_VCVARS_ENV ON)
set(VCPKG_CHAINLOAD_TOOLCHAIN_FILE "${CMAKE_CURRENT_LIST_DIR}/clang-cl-x64-toolchain.cmake")
