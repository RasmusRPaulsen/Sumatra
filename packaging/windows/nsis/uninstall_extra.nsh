; Added to the uninstaller by cmake/SumatraPackaging.cmake.
; Removes what install_extra.nsh registered.

DeleteRegKey SHCTX "Software\Classes\Sumatra.Surface"
DeleteRegKey SHCTX "Software\Classes\Applications\Sumatra.exe"

DeleteRegValue SHCTX "Software\Classes\.vtk\OpenWithProgids" "Sumatra.Surface"
DeleteRegValue SHCTX "Software\Classes\.vtp\OpenWithProgids" "Sumatra.Surface"
DeleteRegValue SHCTX "Software\Classes\.stl\OpenWithProgids" "Sumatra.Surface"
DeleteRegValue SHCTX "Software\Classes\.ply\OpenWithProgids" "Sumatra.Surface"
DeleteRegValue SHCTX "Software\Classes\.obj\OpenWithProgids" "Sumatra.Surface"

System::Call 'shell32::SHChangeNotify(i 0x08000000, i 0, p 0, p 0)'
