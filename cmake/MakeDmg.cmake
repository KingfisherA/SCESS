# Makes the SCESS disk image: the package target on macOS (cmake/SCESSDmg.cmake) runs it after
# building ViewerSCESS.app.
#
#   cmake -DAPP=<ViewerSCESS.app> -DAPP_NAME=<name in the image, e.g. SCESS.app> -DSTAGE=<folder>
#         -DDMG=<output .dmg> -DVOLUME_NAME=<name> -DDMGBUILD=<dmgbuild>
#         -DSETTINGS=<dmg_settings.py> -DBACKGROUND=<.tiff> -DICON=<.icns> -P MakeDmg.cmake
#
# Copies the app into STAGE under APP_NAME (the signature does not cover the bundle folder's name,
# and the viewer finds its Assets from its executable), makes the image with dmgbuild, and checks
# the app in the image is still validly signed.

foreach(VAR IN ITEMS APP APP_NAME STAGE DMG VOLUME_NAME DMGBUILD SETTINGS BACKGROUND ICON)
  if(NOT DEFINED ${VAR} OR "${${VAR}}" STREQUAL "")
    message(FATAL_ERROR "MakeDmg: ${VAR} is not set")
  endif()
endforeach()

function(run)
  execute_process(COMMAND ${ARGN} RESULT_VARIABLE RESULT OUTPUT_VARIABLE OUTPUT ERROR_VARIABLE OUTPUT)
  if(NOT RESULT EQUAL 0)
    string(REPLACE ";" " " COMMAND "${ARGN}")
    message(FATAL_ERROR "MakeDmg: '${COMMAND}' failed:\n${OUTPUT}")
  endif()
endfunction()

set(STAGED_APP "${STAGE}/${APP_NAME}")

# ditto keeps the bundle's signatures, symlinks and extended attributes
file(REMOVE_RECURSE "${STAGE}")
file(MAKE_DIRECTORY "${STAGE}")
run(ditto "${APP}" "${STAGED_APP}")
run(codesign --verify --deep --strict "${STAGED_APP}")

message(STATUS "Making ${DMG}")
file(REMOVE "${DMG}")
run("${DMGBUILD}" -s "${SETTINGS}"
    -D "app=${STAGED_APP}" -D "background=${BACKGROUND}" -D "icon=${ICON}"
    "${VOLUME_NAME}" "${DMG}")
run(hdiutil verify -quiet "${DMG}")

# The app as it will be installed: still validly signed, and with the link to drag it onto
set(MOUNT "${STAGE}/Mount")
file(MAKE_DIRECTORY "${MOUNT}")
run(hdiutil attach -quiet -readonly -nobrowse -noautoopen -mountpoint "${MOUNT}" "${DMG}")
execute_process(COMMAND codesign --verify --deep --strict "${MOUNT}/${APP_NAME}"
  RESULT_VARIABLE SIGNED ERROR_VARIABLE SIGNATURE_ERROR)
if(IS_SYMLINK "${MOUNT}/Applications")
  file(READ_SYMLINK "${MOUNT}/Applications" APPLICATIONS_LINK)
endif()
run(hdiutil detach -quiet "${MOUNT}")
if(NOT SIGNED EQUAL 0)
  message(FATAL_ERROR "MakeDmg: ${APP_NAME} in ${DMG} is not validly signed:\n${SIGNATURE_ERROR}")
endif()
if(NOT APPLICATIONS_LINK STREQUAL "/Applications")
  message(FATAL_ERROR "MakeDmg: ${DMG} has no Applications link")
endif()
message(STATUS "Made ${DMG}")
