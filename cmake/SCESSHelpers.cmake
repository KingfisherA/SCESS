# Settings shared by the SCESS targets.
#
#   scess_target_defaults(<target>)
#
# C++20 without extensions, the shared MSVC runtime, the CONFIG_* / OS_* defines used by the code,
# and an output directory of build/<target> (e.g. build/ViewerSCESS/ViewerSCESS). Optimisation and
# debug-info flags come from CMake's per-configuration defaults (Debug: -g, Release: -O3 -DNDEBUG).
# The MSVC settings are those Dahlia builds with (its dahlia_target_defaults, which the installed
# package does not provide).
function(scess_target_defaults TARGET)
  set_target_properties(${TARGET} PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
    # The same C++ runtime as Dahlia.dll
    MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL"
    ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${TARGET}
    LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${TARGET}
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${TARGET}
  )
  target_compile_definitions(${TARGET} PRIVATE
    $<$<PLATFORM_ID:Linux>:OS_LINUX>
    $<$<PLATFORM_ID:Windows>:OS_WINDOWS>
    $<$<CONFIG:Debug>:CONFIG_DEBUG _DEBUG>
    $<$<CONFIG:Release>:CONFIG_RELEASE>
  )
  if(MSVC)
    # UTF-8 sources, a correct __cplusplus and the standard conforming preprocessor (clang-cl's
    # always is). /bigobj: the Eigen tensor contractions have more sections than an object file
    # holds by default.
    target_compile_options(${TARGET} PRIVATE
      $<$<COMPILE_LANGUAGE:C,CXX>:/utf-8>
      "$<$<COMPILE_LANGUAGE:CXX>:/Zc:__cplusplus;/permissive-;/bigobj>"
      $<$<CXX_COMPILER_ID:MSVC>:/Zc:preprocessor>
      # C4251/C4275: Dahlia's exported classes have STL members and bases. SCESS and Dahlia use the
      # same compiler and runtime, so this is safe.
      "$<$<COMPILE_LANGUAGE:CXX>:/wd4251;/wd4275>"
    )
    target_compile_definitions(${TARGET} PRIVATE
      NOMINMAX
      WIN32_LEAN_AND_MEAN
      _CRT_SECURE_NO_WARNINGS
      # M_PI and friends from <cmath>
      _USE_MATH_DEFINES
    )
  endif()
endfunction()

#   scess_copy_runtime_dlls(<target> [MESA])
#
#   Windows has no rpath: copies <target>'s runtime DLLs (Dahlia.dll and QuantumSCESS.dll; the
#   libraries of Scripts/Install-Dependencies.ps1 are static) next to it. With MESA and SCESS_USE_MESA, Mesa's DLLs are
#   copied too; its opengl32.dll then replaces the system one, so OpenGL runs on llvmpipe. Without
#   SCESS_USE_MESA, a previously copied opengl32.dll is removed.
#
#   This is an always-run target rather than a POST_BUILD step: Ninja doesn't relink the executable
#   when only a DLL changes (e.g. a reinstalled Dahlia), so a POST_BUILD copy would keep the old one.
function(scess_copy_runtime_dlls TARGET)
  if(NOT WIN32)
    return()
  endif()
  cmake_parse_arguments(PARSE_ARGV 1 ARG "MESA" "" "")
  set(MESA_DLLS)
  set(REMOVE_MESA_GL ${CMAKE_COMMAND} -E true)
  if(ARG_MESA)
    if(SCESS_USE_MESA)
      file(GLOB MESA_DLLS ${SCESS_MESA_DIR}/bin/*.dll)
      # Keep the system Vulkan loader; lavapipe is found through VK_ADD_DRIVER_FILES
      list(FILTER MESA_DLLS EXCLUDE REGEX "/vulkan-1\\.dll$")
    else()
      set(REMOVE_MESA_GL ${CMAKE_COMMAND} -E rm -f $<TARGET_FILE_DIR:${TARGET}>/opengl32.dll)
    endif()
  endif()
  add_custom_target(${TARGET}RuntimeDlls ALL
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_RUNTIME_DLLS:${TARGET}> ${MESA_DLLS} $<TARGET_FILE_DIR:${TARGET}>
    COMMAND ${REMOVE_MESA_GL}
    COMMENT "Copying ${TARGET}'s runtime DLLs"
    COMMAND_EXPAND_LISTS
    VERBATIM
  )
  add_dependencies(${TARGET}RuntimeDlls ${TARGET})
endfunction()

# Precompiled header for a target's C++ sources.
#
#   scess_target_pch(<target>)
#
# The standard library, Eigen (dense and Tensor), nlohmann/json and SCESS's Tensor headers are
# parsed once per target rather than once per source. Every source of the target is compiled with the header, whether it includes
# these or not. Each target builds its own: QuantumSCESS and SCESS are compiled with different
# definitions and flags, which a shared one would have to match. A change to a header listed here
# recompiles the whole target.
function(scess_target_pch TARGET)
  target_precompile_headers(${TARGET} PRIVATE
    "$<$<COMPILE_LANGUAGE:CXX>:${SCESS_SRC_DIR}/Quantum/Q_PCH.h>"
    "$<$<COMPILE_LANGUAGE:CXX>:${SCESS_SRC_DIR}/Tensor/TensorEinsum.h>"
    "$<$<COMPILE_LANGUAGE:CXX>:${SCESS_SRC_DIR}/Tensor/TensorSlice.h>"
  )
endfunction()

# ccache (cmake.sh's compiler launcher) refuses to cache a compile that uses a precompiled header
# unless told that the header's definitions and __DATE__/__TIME__ may be ignored. ccache 4.8 and
# later read such settings from its command line, so they go in the launcher rather than the
# user's ccache.conf.
foreach(LANG C CXX)
  if(CMAKE_${LANG}_COMPILER_LAUNCHER MATCHES "ccache$")
    set(CMAKE_${LANG}_COMPILER_LAUNCHER ${CMAKE_${LANG}_COMPILER_LAUNCHER} sloppiness=pch_defines,time_macros)
  endif()
endforeach()

# Optimisation settings for the numerical code (QuantumSCESS), in Release builds only.
#
#   scess_target_optimisations(<target>)
#
# SCESS_NATIVE_ARCH (default OFF) compiles for the CPU doing the build (-mcpu=native on Arm,
# -march=native elsewhere): faster on this machine, but the binaries may not run on others, so
# packages are never made with it on.
# SCESS_LTO (default ON) enables link-time optimisation, which lets the QMC loops inline the
# Hamiltonian element evaluation and excitation generators from the other translation units.
# -fno-math-errno lets the compiler vectorise loops calling sqrt, exp, log, etc. (Apple's toolchain
# already defaults to it). Full -ffast-math is deliberately not used: the energies are converged to
# 1e-10 hartrees and reassociated sums would change them.
option(SCESS_NATIVE_ARCH "Compile the quantum chemistry code for the build machine's CPU (not for packages)" OFF)
option(SCESS_LTO "Use link-time optimisation for the quantum chemistry code" ON)
if(MSVC AND SCESS_LTO)
  # QuantumSCESS.dll exports its symbols with WINDOWS_EXPORT_ALL_SYMBOLS, which reads them from the
  # object files: those of link-time optimisation (MSVC's /GL, clang-cl's -flto) have none to read
  message(STATUS "Link-time optimisation is not used on Windows (QuantumSCESS exports all its symbols)")
  set(SCESS_LTO OFF)
endif()

# The GCC-style options below: as they are, or through /clang: for clang-cl (Windows). MSVC's own
# compiler has no equivalents.
if(NOT MSVC)
  set(SCESS_GCC_FLAG "")
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
  set(SCESS_GCC_FLAG "/clang:")
endif()

include(CheckCXXCompilerFlag)
include(CheckIPOSupported)
# -mcpu/-march=native describe the building machine, which is not the target when cross-compiling
# (cmake.sh --arch x64 on an ARM64 machine): the toolchain's -march=x86-64-v3 (AVX2) is used instead
if(SCESS_NATIVE_ARCH AND NOT CMAKE_SYSTEM_PROCESSOR STREQUAL CMAKE_HOST_SYSTEM_PROCESSOR)
  message(STATUS "SCESS_NATIVE_ARCH is not used when building for ${CMAKE_SYSTEM_PROCESSOR} on "
                 "${CMAKE_HOST_SYSTEM_PROCESSOR}")
  set(SCESS_NATIVE_ARCH OFF)
endif()
if(SCESS_NATIVE_ARCH AND DEFINED SCESS_GCC_FLAG)
  check_cxx_compiler_flag(${SCESS_GCC_FLAG}-mcpu=native SCESS_HAS_MCPU_NATIVE)
  check_cxx_compiler_flag(${SCESS_GCC_FLAG}-march=native SCESS_HAS_MARCH_NATIVE)
endif()
if(SCESS_LTO)
  check_ipo_supported(RESULT SCESS_HAS_IPO OUTPUT SCESS_IPO_OUTPUT LANGUAGES CXX)
  if(NOT SCESS_HAS_IPO)
    message(STATUS "Link-time optimisation is not supported: ${SCESS_IPO_OUTPUT}")
  endif()
endif()

function(scess_target_optimisations TARGET)
  if(SCESS_NATIVE_ARCH AND DEFINED SCESS_GCC_FLAG)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64|ARM64" AND SCESS_HAS_MCPU_NATIVE)
      target_compile_options(${TARGET} PRIVATE $<$<CONFIG:Release>:${SCESS_GCC_FLAG}-mcpu=native>)
    elseif(SCESS_HAS_MARCH_NATIVE)
      target_compile_options(${TARGET} PRIVATE $<$<CONFIG:Release>:${SCESS_GCC_FLAG}-march=native>)
    endif()
  endif()
  if(DEFINED SCESS_GCC_FLAG)
    target_compile_options(${TARGET} PRIVATE $<$<CONFIG:Release>:${SCESS_GCC_FLAG}-fno-math-errno>)
  endif()
  if(SCESS_LTO AND SCESS_HAS_IPO)
    set_target_properties(${TARGET} PROPERTIES INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
  endif()
endfunction()
