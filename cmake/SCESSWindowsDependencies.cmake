# Windows: libcint, Libxc and OpenBLAS, installed in SCESS_DEPS_DIR by
# Scripts/Install-Dependencies.ps1 (cmake.ps1 passes -DSCESS_DEPS_DIR).
#
# All three are static libraries the script builds from source with clang-cl, without a default C
# runtime (/Zl), so Debug and Release builds of SCESS can both link them. This defines the targets
# the rest of the build uses on other platforms too:
#
#   Libxc::xc         Libxc
#   libcint::cint     libcint
#   OpenBLAS          BLAS, LAPACK and LAPACKE, also as LAPACK_LIBRARIES and LIB_LAPACKE

set(SCESS_DEPS_DIR "$ENV{SCESS_DEPS_DIR}" CACHE PATH "SCESS's Windows dependencies (Scripts/Install-Dependencies.ps1)")
if(NOT EXISTS "${SCESS_DEPS_DIR}/lib/cint.lib")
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
# Dependencies installed for an earlier SCESS have libint2 and a libcint without the F12 integrals
file(STRINGS "${SCESS_DEPS_DIR}/lib/cint.lib" SCESS_LIBCINT_F12 LIMIT_COUNT 1 REGEX "int2e_stg_sph")
if(NOT SCESS_LIBCINT_F12)
  message(FATAL_ERROR "${SCESS_DEPS_DIR}/lib/cint.lib was built without the F12 integrals: run "
                      "Scripts/Install-Dependencies.ps1 again")
endif()