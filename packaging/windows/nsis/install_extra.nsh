; Added to the installer by cmake/SumatraPackaging.cmake.
; Registers Sumatra under "Open with" for surface files. It does not take over
; the default program: Windows asks the user the first time, with an
; "Always use this app" option.

WriteRegStr SHCTX "Software\Classes\Sumatra.Surface" "" "Surface file"
WriteRegStr SHCTX "Software\Classes\Sumatra.Surface\DefaultIcon" "" "$INSTDIR\bin\Sumatra.exe,0"
WriteRegStr SHCTX "Software\Classes\Sumatra.Surface\shell\open\command" "" '"$INSTDIR\bin\Sumatra.exe" "%1"'

WriteRegStr SHCTX "Software\Classes\Applications\Sumatra.exe\shell\open\command" "" '"$INSTDIR\bin\Sumatra.exe" "%1"'
WriteRegStr SHCTX "Software\Classes\Applications\Sumatra.exe" "FriendlyAppName" "Sumatra"

WriteRegStr SHCTX "Software\Classes\.vtk\OpenWithProgids" "Sumatra.Surface" ""
WriteRegStr SHCTX "Software\Classes\.vtp\OpenWithProgids" "Sumatra.Surface" ""
WriteRegStr SHCTX "Software\Classes\.stl\OpenWithProgids" "Sumatra.Surface" ""
WriteRegStr SHCTX "Software\Classes\.ply\OpenWithProgids" "Sumatra.Surface" ""
WriteRegStr SHCTX "Software\Classes\.obj\OpenWithProgids" "Sumatra.Surface" ""

; Tell Explorer that file associations changed
System::Call 'shell32::SHChangeNotify(i 0x08000000, i 0, p 0, p 0)'
