# Settings shared by the SCESS targets.
#
#   scess_target_defaults(<target>)
#
# C++20 without extensions, the shared MSVC runtime, the CONFIG_* / OS_* defines used by the code,
# and an output directory of build/<target> (e.g. build/ViewerSCESS/ViewerSCESS). Optimisation and
# debug-info flags come from CMake's per-configuration defaults (Debug: -g, Release: -O3 -DNDEBUG).
function(scess_target_defaults TARGET)
  set_target_properties(${TARGET} PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
    MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL"
    ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${TARGET}
    LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${TARGET}
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${TARGET}
  )
  target_compile_definitions(${TARGET} PRIVATE
    LIBINT2_CPLUSPLUS_STD=2020
    $<$<PLATFORM_ID:Linux>:OS_LINUX>
    $<$<PLATFORM_ID:Windows>:OS_WINDOWS>
    $<$<CONFIG:Debug>:CONFIG_DEBUG _DEBUG>
    $<$<CONFIG:Release>:CONFIG_RELEASE>
  )
endfunction()

# Optimisation settings for the numerical code (QuantumSCESS), in Release builds only.
#
#   scess_target_optimisations(<target>)
#
# SCESS_NATIVE_ARCH (default ON) compiles for the CPU doing the build (-mcpu=native on Arm,
# -march=native elsewhere); turn it off for binaries that must run on other machines.
# SCESS_LTO (default ON) enables link-time optimisation, which lets the QMC loops inline the
# Hamiltonian element evaluation and excitation generators from the other translation units.
# -fno-math-errno lets the compiler vectorise loops calling sqrt, exp, log, etc. (Apple's toolchain
# already defaults to it). Full -ffast-math is deliberately not used: the energies are converged to
# 1e-10 hartrees and reassociated sums would change them.
option(SCESS_NATIVE_ARCH "Compile the quantum chemistry code for the build machine's CPU" ON)
option(SCESS_LTO "Use link-time optimisation for the quantum chemistry code" ON)

include(CheckCXXCompilerFlag)
include(CheckIPOSupported)
if(SCESS_NATIVE_ARCH AND NOT MSVC)
  check_cxx_compiler_flag(-mcpu=native SCESS_HAS_MCPU_NATIVE)
  check_cxx_compiler_flag(-march=native SCESS_HAS_MARCH_NATIVE)
endif()
if(SCESS_LTO)
  check_ipo_supported(RESULT SCESS_HAS_IPO OUTPUT SCESS_IPO_OUTPUT LANGUAGES CXX)
  if(NOT SCESS_HAS_IPO)
    message(STATUS "Link-time optimisation is not supported: ${SCESS_IPO_OUTPUT}")
  endif()
endif()

function(scess_target_optimisations TARGET)
  if(SCESS_NATIVE_ARCH AND NOT MSVC)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64|ARM64" AND SCESS_HAS_MCPU_NATIVE)
      target_compile_options(${TARGET} PRIVATE $<$<CONFIG:Release>:-mcpu=native>)
    elseif(SCESS_HAS_MARCH_NATIVE)
      target_compile_options(${TARGET} PRIVATE $<$<CONFIG:Release>:-march=native>)
    endif()
  endif()
  if(NOT MSVC)
    target_compile_options(${TARGET} PRIVATE $<$<CONFIG:Release>:-fno-math-errno>)
  endif()
  if(SCESS_LTO AND SCESS_HAS_IPO)
    set_target_properties(${TARGET} PROPERTIES INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
  endif()
endfunction()
