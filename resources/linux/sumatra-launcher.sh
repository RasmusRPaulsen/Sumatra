#!/bin/sh
# Starts Sumatra on Linux. Used as /usr/bin/sumatra in the .deb package and as
# the start script (AppRun) of the AppImage; the packaging fills in the path of
# the Sumatra executable on the SUMATRA= line.
#
# In remote ThinLinc sessions Sumatra is started with VirtualGL (vglrun), when it
# is installed, so it renders on the GPU instead of with slow software OpenGL.
# Help > About shows which is used. Override with the environment variable
#   SUMATRA_VGLRUN=1   always start with vglrun
#   SUMATRA_VGLRUN=0   never start with vglrun

SUMATRA="@SUMATRA_EXE@"

case "${SUMATRA_VGLRUN:-auto}" in
    1) exec vglrun "$SUMATRA" "$@" ;;
    0) exec "$SUMATRA" "$@" ;;
esac

# ThinLinc sets TLSESSIONDATA in its sessions
if [ -n "${TLSESSIONDATA:-}" ] && command -v vglrun >/dev/null 2>&1; then
    exec vglrun "$SUMATRA" "$@"
fi

exec "$SUMATRA" "$@"
