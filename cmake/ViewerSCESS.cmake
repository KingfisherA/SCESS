# ViewerSCESS: the graphical viewer, built into build/ViewerSCESS
#
add_library(ViewerSCESSObjects OBJECT
  ${SCESS_SRC_DIR}/Resources/ShaderSources.cpp
  ${SCESS_SRC_DIR}/Resources/ShaderSources.h
  ${SCESS_SRC_DIR}/Utilities/Assets.h
  ${SCESS_SRC_DIR}/Utilities/Intrinsics.h
  ${SCESS_SRC_DIR}/Utilities/Utilities.cpp
  ${SCESS_SRC_DIR}/Utilities/Utilities.h
  ${SCESS_SRC_DIR}/Viewer/Application/Application.cpp
  ${SCESS_SRC_DIR}/Viewer/Application/Application.h
  ${SCESS_SRC_DIR}/Viewer/GUI/AtomDraw.cpp
  ${SCESS_SRC_DIR}/Viewer/GUI/AtomDraw.h
  ${SCESS_SRC_DIR}/Viewer/GUI/CalculationLayer.cpp
  ${SCESS_SRC_DIR}/Viewer/GUI/CalculationLayer.h
  ${SCESS_SRC_DIR}/Viewer/GUI/ImSpinner.h
  ${SCESS_SRC_DIR}/Viewer/Isosurfaces/IsosurfaceConstants.cpp
  ${SCESS_SRC_DIR}/Viewer/Isosurfaces/Isosurfaces.cpp
  ${SCESS_SRC_DIR}/Viewer/Isosurfaces/Isosurfaces.h
)
scess_target_defaults(ViewerSCESSObjects)
target_link_libraries(ViewerSCESSObjects PUBLIC
  QuantumSCESS
  Dahlia
  DahliaTools
  ImPlot
  nfd
)

# Vulkan-style GLSL compiled to SPIR-V and embedded as .inc files (needs glslc)
dahlia_compile_shaders(ViewerSCESSObjects
  ${SCESS_SRC_DIR}/Resources/Shaders/MoleculeDiffuse.vert
  ${SCESS_SRC_DIR}/Resources/Shaders/MoleculeDiffuse.frag
  ${SCESS_SRC_DIR}/Resources/Shaders/IsosurfaceDiffuse.vert
  ${SCESS_SRC_DIR}/Resources/Shaders/IsosurfaceDiffuse.frag
  ${SCESS_SRC_DIR}/Resources/Shaders/SolidColour.vert
  ${SCESS_SRC_DIR}/Resources/Shaders/SolidColour.frag
)

# ---- ViewerSCESS ----------------------------------------------------------------------------------
add_executable(ViewerSCESS)
scess_target_defaults(ViewerSCESS)
target_link_libraries(ViewerSCESS PRIVATE ViewerSCESSObjects)

if(WIN32)
  # Windows has no rpath: put the runtime DLLs next to the executable
  add_custom_command(TARGET ViewerSCESS POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_RUNTIME_DLLS:ViewerSCESS> $<TARGET_FILE_DIR:ViewerSCESS>
    COMMAND_EXPAND_LISTS
  )
endif()

