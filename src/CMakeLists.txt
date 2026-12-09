# Layers, from the bottom up. Each layer may only use the ones below it.
#
#   geometry  Mesh and point-cloud algorithms: custom VTK filters, GEL remeshing,
#             polygonisation, measures. Depends on VTK and GEL. No Qt.
#   core      The scene: surfaces, rendering state, operations on objects, settings.
#             Depends on geometry, VTK rendering and Qt Core. No widgets.
#   app       The Qt GUI: main window, 3D view widget and dialogs.

add_subdirectory(geometry)
add_subdirectory(core)
add_subdirectory(app)
