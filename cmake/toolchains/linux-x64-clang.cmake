# CMake toolchain: Linux x64 (x86-64), compiled with clang for CPUs with AVX2 (-march=x86-64-v3:
# AVX2, FMA, BMI2, as Haswell, Zen and later; the same baseline as Windows x64's /arch:AVX2).
# Used by ./cmake.sh --arch x64. Dahlia's cmake/toolchains/linux-x64-clang.cmake, with pkg-config added.
#
# On an ARM64 machine the native clang cross-compiles (--target=x86_64-linux-gnu) and lld links
# (the system ld only links for the host). The x64 libraries are Ubuntu's amd64 packages installed
# through multiarch (dpkg --add-architecture amd64; see README.md), in /usr/lib/x86_64-linux-gnu, so
# no sysroot is needed. Programs (glslc) are the host's own. On an x64 machine this is a native build
# with the AVX2 flags.
set(CMAKE_SYSTEM_NAME Linux)
set(CMAKE_SYSTEM_PROCESSOR x86_64)
set(CMAKE_LIBRARY_ARCHITECTURE x86_64-linux-gnu)

find_program(X64_CLANG clang REQUIRED)
find_program(X64_CLANGXX clang++ REQUIRED)
set(CMAKE_C_COMPILER ${X64_CLANG})
set(CMAKE_CXX_COMPILER ${X64_CLANGXX})
set(CMAKE_C_COMPILER_TARGET x86_64-linux-gnu)
set(CMAKE_CXX_COMPILER_TARGET x86_64-linux-gnu)
set(CMAKE_ASM_COMPILER_TARGET x86_64-linux-gnu)

set(CMAKE_C_FLAGS_INIT "-march=x86-64-v3")
set(CMAKE_CXX_FLAGS_INIT "-march=x86-64-v3")
foreach(KIND EXE SHARED MODULE)
  set(CMAKE_${KIND}_LINKER_FLAGS_INIT "-fuse-ld=lld")
endforeach()

# The system strip and objcopy only read the host's binaries (CPack strips the Debian packages'
# binaries); LLVM's read every architecture. The unversioned names come from the llvm package.
find_program(CMAKE_STRIP NAMES llvm-strip llvm-strip-21 llvm-strip-22 llvm-strip-20)
find_program(CMAKE_OBJCOPY NAMES llvm-objcopy llvm-objcopy-21 llvm-objcopy-22 llvm-objcopy-20)

# pkg-config (SCESS: GTK 3 for nfd) reads the amd64 packages' .pc files when cross-compiling, not the
# host's. pkg_check_modules runs during the configure, which reads this file.
if(NOT CMAKE_HOST_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
  set(ENV{PKG_CONFIG_LIBDIR} "/usr/lib/x86_64-linux-gnu/pkgconfig:/usr/share/pkgconfig")
endif()
