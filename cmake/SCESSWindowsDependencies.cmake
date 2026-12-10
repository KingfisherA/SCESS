# Windows: libint2, Libxc, OpenBLAS and libcint, installed in SCESS_DEPS_DIR by
# Scripts/Install-Dependencies.ps1 (cmake.ps1 passes -DSCESS_DEPS_DIR).
#
# All four are static libraries the script builds from source with clang-cl, without a default C
# runtime (/Zl), so Debug and Release builds of SCESS can both link them. This defines the targets
# the rest of the build uses on other platforms too:
#
#   Libint2::cxx      libint2's C++ interface (header only) and its library
#   Libxc::xc         Libxc
#   libcint::cint     libcint
#   OpenBLAS          BLAS, LAPACK and LAPACKE, also as LAPACK_LIBRARIES and LIB_LAPACKE

set(SCESS_DEPS_DIR "$ENV{SCESS_DEPS_DIR}" CACHE PATH "SCESS's Windows dependencies (Scripts/Install-Dependencies.ps1)")
if(NOT EXISTS "${SCESS_DEPS_DIR}/lib/int2.lib")
  message(FATAL_ERROR "SCESS's Windows dependencies were not found in '${SCESS_DEPS_DIR}'. Install them with "
                      "Scripts/Install-Dependencies.ps1 and configure with ./cmake.ps1, or set SCESS_DEPS_DIR.")
endif()
file(STRINGS "${SCESS_DEPS_DIR}/packages.txt" SCESS_DEPS_PACKAGES)
list(JOIN SCESS_DEPS_PACKAGES "\n     " SCESS_DEPS_PACKAGES)
message(STATUS "Using dependencies from ${SCESS_DEPS_DIR}:\n     ${SCESS_DEPS_PACKAGES}")

#   scess_import_static(<target> <library> [include directories...])
function(scess_import_static TARGET LIBRARY)
  if(NOT EXISTS "${SCESS_DEPS_DIR}/lib/${LIBRARY}")
    message(FATAL_ERROR "${SCESS_DEPS_DIR}/lib/${LIBRARY} is missing: run Scripts/Install-Dependencies.ps1 again")
  endif()
  add_library(${TARGET} STATIC IMPORTED GLOBAL)
  list(TRANSFORM ARGN PREPEND "${SCESS_DEPS_DIR}/")
  set_target_properties(${TARGET} PROPERTIES
    IMPORTED_LOCATION "${SCESS_DEPS_DIR}/lib/${LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${ARGN}"
  )
endfunction()

# ---- libint2 --------------------------------------------------------------------------------------
# The C++ interface is header only and compiled here. It needs Eigen (Libraries/Eigen, on
# QuantumSCESS's include path) and Boost.Preprocessor (a header of the vcpkg Boost).
scess_import_static(Libint2::int-static int2.lib include)
file(STRINGS "${SCESS_DEPS_DIR}/include/libint2/config.h" SCESS_LIBINT_MAX_AM REGEX "#define LIBINT_MAX_AM ")
string(REGEX REPLACE ".* ([0-9]+).*" "\\1" SCESS_LIBINT_MAX_AM "${SCESS_LIBINT_MAX_AM}")
add_library(Libint2::cxx INTERFACE IMPORTED GLOBAL)
set_target_properties(Libint2::cxx PROPERTIES
  INTERFACE_LINK_LIBRARIES "Libint2::int-static;Boost::headers"
  # As libint2's own CMake package does for MSVC
  INTERFACE_COMPILE_DEFINITIONS "_USE_MATH_DEFINES;_CRT_NONSTDC_NO_DEPRECATE;_CRT_NONSTDC_NO_WARNINGS"
)
message(STATUS "Using Libint2 (maximum angular momentum ${SCESS_LIBINT_MAX_AM})")

# ---- Libxc ----------------------------------------------------------------------------------------
scess_import_static(Libxc::xc xc.lib include/libxc)

# ---- OpenBLAS (BLAS, LAPACK and LAPACKE) ----------------------------------------------------------
# Eigen (EIGEN_USE_BLAS, EIGEN_USE_LAPACKE) and Tensor/TensorBLAS.cpp declare the functions
# themselves, so OpenBLAS's headers are not on the include path.
scess_import_static(OpenBLAS openblas.lib)
set(LAPACK_LIBRARIES OpenBLAS)
set(LIB_LAPACKE OpenBLAS)

# ---- libcint --------------------------------------------------------------------------------------
scess_import_static(libcint::cint cint.lib include)