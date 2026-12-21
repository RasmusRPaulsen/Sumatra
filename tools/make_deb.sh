#!/usr/bin/env bash
# Build a Debian/Ubuntu package (.deb) of Sumatra for all users.
#
# Usage: tools/make_deb.sh <AppDir> <version> <output directory>
#
# <AppDir> is the folder linuxdeploy prepared for the AppImage: Sumatra with
# all its libraries, including Qt. The package is called sumatra-surface:
# Ubuntu's archive has an unrelated package "sumatra" (DNA sequence
# comparison) with a higher version, which apt would otherwise "upgrade" to.
# Our package conflicts with it and replaces it, which also removes our own
# packages from before 0.3.1, which were called sumatra.
# The package installs Sumatra in /opt/sumatra,
# with a `sumatra` command in /usr/bin and a system-wide menu entry and icon.
# Dependencies on system libraries are found with ldd and dpkg, so the package
# targets the Ubuntu version it is built on (and newer).
set -euo pipefail

APPDIR=$(realpath "$1")
VERSION="$2"
OUTDIR=$(realpath -m "$3")
ARCH=$(dpkg --print-architecture)

PKG=$(mktemp -d)
trap 'rm -rf "$PKG"' EXIT

# --- Files ------------------------------------------------------------------
mkdir -p "$PKG/opt/sumatra" "$PKG/usr/bin" "$PKG/usr/share/applications" \
         "$PKG/usr/share/icons/hicolor/256x256/apps" "$PKG/usr/share/doc/sumatra-surface"
cp -a "$APPDIR/usr/." "$PKG/opt/sumatra/"

# Start command: starts Sumatra with vglrun in ThinLinc sessions (see the script)
SRCDIR=$(dirname "$(realpath "$0")")/..
sed 's|@SUMATRA_EXE@|/opt/sumatra/bin/Sumatra|' "$SRCDIR/resources/linux/sumatra-launcher.sh" \
    > "$PKG/usr/bin/sumatra"
chmod 755 "$PKG/usr/bin/sumatra"

sed 's/^Exec=.*/Exec=sumatra %F/' "$APPDIR/usr/share/applications/sumatra.desktop" \
    > "$PKG/usr/share/applications/sumatra.desktop"
cp "$APPDIR/usr/share/icons/hicolor/256x256/apps/sumatra.png" "$PKG/usr/share/icons/hicolor/256x256/apps/"
# The copies under /opt are not needed (and would be a second menu entry for some desktops)
rm -rf "$PKG/opt/sumatra/share/applications" "$PKG/opt/sumatra/share/icons"
cp -r "$APPDIR/usr/share/doc/sumatra/." "$PKG/usr/share/doc/sumatra-surface/" 2>/dev/null || true

# --- Dependencies -----------------------------------------------------------
# System libraries used by Sumatra and its bundled libraries and Qt plugins,
# mapped to the packages that provide them.
deps=$(
    find "$PKG/opt/sumatra" -type f \( -name '*.so*' -o -perm -u+x \) -print0 |
    xargs -0 file | grep -E 'ELF .* (executable|shared object)' | cut -d: -f1 |
    while read -r f; do
        LD_LIBRARY_PATH="$PKG/opt/sumatra/lib" ldd "$f" 2>/dev/null || true
    done |
    awk '$2 == "=>" && $3 ~ /^\// { print $3 }' | grep -v "^$PKG" | sort -u |
    while read -r lib; do
        dpkg -S "$(realpath "$lib")" 2>/dev/null || dpkg -S "$lib" 2>/dev/null || true
    done |
    cut -d: -f1 | sort -u | paste -sd, - | sed 's/,/, /g'
)
if [ -z "$deps" ]; then
    echo "error: no dependencies found" >&2
    exit 1
fi

# --- Control file -------------------------------------------------------------
mkdir -p "$PKG/DEBIAN"
SIZE=$(du -sk "$PKG/opt" "$PKG/usr" | awk '{ s += $1 } END { print s }')
cat > "$PKG/DEBIAN/control" <<EOF
Package: sumatra-surface
Version: $VERSION
Section: graphics
Priority: optional
Architecture: $ARCH
Maintainer: DTU Compute
Installed-Size: $SIZE
Depends: $deps
Conflicts: sumatra
Replaces: sumatra
Homepage: https://github.com/RasmusRPaulsen/Sumatra
Description: Surface Manipulation and Transformation Toolkit
 Fast viewer and toolkit for 3D surfaces and point clouds
 (VTK, STL, PLY, OBJ and more).
EOF

mkdir -p "$OUTDIR"
DEB="$OUTDIR/Sumatra-$VERSION-$ARCH.deb"
dpkg-deb --root-owner-group --build "$PKG" "$DEB"
echo "Built $DEB"
echo "Depends: $deps"
