# macOS disk image, made by dmgbuild. Included from the top level CMakeLists.txt on macOS.
#
#   Scripts/Build.sh Release --target package
#
# makes build/SCESS-<version>-<arch>.dmg. The package target builds ViewerSCESS.app
# (ViewerSCESSApp), copies it into build/Dmg as SCESS.app, and runs cmake/MakeDmg.cmake. The image
# opens on a window showing SCESS.app and a link to /Applications to drag it onto, on the
# background in src/Viewer/Platform/macOS/DMG (Scripts/Generate_DmgBackground.sh), and has the
# SCESS icon. The command line driver is not in it.
#
# dmgbuild (https://github.com/dmgbuild/dmgbuild) writes the window's layout without Finder, so the
# target also works without a logged-in session. A dmgbuild on PATH is used, or set SCESS_DMGBUILD;
# otherwise the package target installs it, the first time, into a Python virtual environment in
# build/dmgbuild-venv, which needs Python 3.11 or later (brew install python) and the network.
#
# The app is signed ad hoc, not with a Developer ID, and is not notarized: macOS asks the first
# time it is opened, and it must be allowed in System Settings > Privacy & Security. With
# SCESS_NATIVE_ARCH on (the default), the quantum chemistry code is compiled for this Mac's CPU, and
# may not run on older Macs: configure with -DSCESS_NATIVE_ARCH=OFF for an image to give away.

set(SCESS_DMG_DIR ${PROJECT_SOURCE_DIR}/src/Viewer/Platform/macOS/DMG)
set(SCESS_DMGBUILD_VERSION 2.0.0)

if(CMAKE_OSX_ARCHITECTURES)
  string(REPLACE ";" "-" SCESS_DMG_ARCH "${CMAKE_OSX_ARCHITECTURES}")
else()
  set(SCESS_DMG_ARCH ${CMAKE_SYSTEM_PROCESSOR})
endif()
set(SCESS_DMG ${PROJECT_BINARY_DIR}/SCESS-${PROJECT_VERSION}-${SCESS_DMG_ARCH}.dmg)

find_program(SCESS_DMGBUILD dmgbuild DOC "dmgbuild, for the package target (installed into the build folder if not found)")
set(SCESS_DMGBUILD_DEPENDS "")
if(SCESS_DMGBUILD)
  set(SCESS_DMGBUILD_COMMAND ${SCESS_DMGBUILD})
else()
  find_package(Python3 3.11 COMPONENTS Interpreter)
  set(SCESS_DMGBUILD_VENV ${PROJECT_BINARY_DIR}/dmgbuild-venv)
  set(SCESS_DMGBUILD_COMMAND ${SCESS_DMGBUILD_VENV}/bin/dmgbuild)
  if(Python3_Interpreter_FOUND)
    add_custom_command(OUTPUT ${SCESS_DMGBUILD_COMMAND}
      COMMAND ${CMAKE_COMMAND} -E rm -rf ${SCESS_DMGBUILD_VENV}
      COMMAND ${Python3_EXECUTABLE} -m venv ${SCESS_DMGBUILD_VENV}
      COMMAND ${SCESS_DMGBUILD_VENV}/bin/python -m pip install --quiet --disable-pip-version-check
              dmgbuild==${SCESS_DMGBUILD_VERSION}
      COMMENT "Installing dmgbuild ${SCESS_DMGBUILD_VERSION} into ${SCESS_DMGBUILD_VENV}"
      VERBATIM)
    set(SCESS_DMGBUILD_DEPENDS ${SCESS_DMGBUILD_COMMAND})
  endif()
endif()

# What stops the package target, if anything
set(SCESS_DMG_PROBLEM "")
if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
  set(SCESS_DMG_PROBLEM "the disk image is made from Release builds, and this is a ${CMAKE_BUILD_TYPE} build. Configure with -DCMAKE_BUILD_TYPE=Release (Scripts/Build.sh Release).")
elseif(NOT SCESS_DMGBUILD AND NOT Python3_Interpreter_FOUND)
  set(SCESS_DMG_PROBLEM "dmgbuild needs Python 3.11 or later, which was not found. Install it (brew install python) and configure again, or install dmgbuild and set SCESS_DMGBUILD to it.")
endif()

if(SCESS_DMG_PROBLEM)
  message(STATUS "macOS disk image (package target): unavailable: ${SCESS_DMG_PROBLEM}")
  add_custom_target(package
    COMMAND ${CMAKE_COMMAND} -E echo "Cannot make the disk image: ${SCESS_DMG_PROBLEM}"
    COMMAND ${CMAKE_COMMAND} -E false
    VERBATIM)
  return()
endif()

set(SCESS_DMG_NOTE_COMMAND "")
if(SCESS_NATIVE_ARCH)
  set(SCESS_DMG_NOTE "SCESS_NATIVE_ARCH is on, so the app in the disk image may run only on Macs with this Mac's CPU or newer. Configure with -DSCESS_NATIVE_ARCH=OFF for an image to give away.")
  message(STATUS "macOS disk image (package target): ${SCESS_DMG} (${SCESS_DMG_NOTE})")
  set(SCESS_DMG_NOTE_COMMAND COMMAND ${CMAKE_COMMAND} -E echo "Note: ${SCESS_DMG_NOTE}")
else()
  message(STATUS "macOS disk image (package target): ${SCESS_DMG}")
endif()

add_custom_target(package
  COMMAND ${CMAKE_COMMAND}
          -DAPP=$<TARGET_BUNDLE_DIR:ViewerSCESSApp>
          -DAPP_NAME=SCESS.app
          -DSTAGE=${PROJECT_BINARY_DIR}/Dmg
          -DDMG=${SCESS_DMG}
          -DVOLUME_NAME=SCESS
          -DDMGBUILD=${SCESS_DMGBUILD_COMMAND}
          -DSETTINGS=${SCESS_DMG_DIR}/dmg_settings.py
          -DBACKGROUND=${SCESS_DMG_DIR}/Background.tiff
          "-DICON=${SCESS_ASSETS_DIR}/Icon/SCESS Icon.icns"
          -P ${PROJECT_SOURCE_DIR}/cmake/MakeDmg.cmake
  ${SCESS_DMG_NOTE_COMMAND}
  DEPENDS ${SCESS_DMGBUILD_DEPENDS}
  COMMENT "Making the SCESS disk image (${SCESS_DMG_ARCH})"
  VERBATIM
)
add_dependencies(package ViewerSCESSApp)
