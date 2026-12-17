# SCESS: command line driver for the quantum chemistry methods, built into build/SCESS

add_executable(SCESS
  ${SCESS_SRC_DIR}/SCESS/Application.cpp
  ${SCESS_SRC_DIR}/SCESS/Driver.cpp
  ${SCESS_SRC_DIR}/SCESS/Driver.h
  ${SCESS_SRC_DIR}/SCESS/DriverExcited.cpp
  ${SCESS_SRC_DIR}/SCESS/DriverProperties.cpp
  ${SCESS_SRC_DIR}/SCESS/TestEinsum.cpp
  ${SCESS_SRC_DIR}/SCESS/Tests.cpp
  ${SCESS_SRC_DIR}/SCESS/Tests.h
  ${SCESS_SRC_DIR}/SCESS/TestsDensity.cpp
  ${SCESS_SRC_DIR}/SCESS/TestsExcited.cpp
  ${SCESS_SRC_DIR}/SCESS/TestsSolvers.cpp
  ${SCESS_SRC_DIR}/SCESS/TestsStructure.cpp
)
scess_target_defaults(SCESS)
scess_target_pch(SCESS)

target_link_libraries(SCESS PRIVATE
  QuantumSCESS
  Dahlia::DahliaTools
)
scess_copy_runtime_dlls(SCESS)
