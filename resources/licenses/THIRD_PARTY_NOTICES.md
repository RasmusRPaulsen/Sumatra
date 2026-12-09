# Third-party software in Sumatra

Sumatra itself is released under the MIT License (see `LICENSE`).
It is distributed together with the following libraries.

## Qt

Qt is used under the GNU Lesser General Public License version 3 (LGPL v3),
see `LGPL-3.0.txt` and `GPL-3.0.txt`. Sumatra links to Qt dynamically: the Qt
libraries are the separate `Qt6*.dll` / `libQt6*.so` files shipped with Sumatra
and can be replaced with other compatible builds of Qt.

The Qt source code is available from <https://download.qt.io/official_releases/qt/>
and <https://code.qt.io>. Copyright (C) The Qt Company Ltd. and other contributors.

## VTK (The Visualization Toolkit)

BSD 3-Clause License. Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen.
VTK bundles further third-party libraries (zlib, libpng, FreeType, expat, ...).
Their licenses are included in the `VTK` folder next to this file.
Source: <https://vtk.org>.

## GEL (Geometry and Linear algebra library)

MIT License, see `GEL-LICENSE.md`. Copyright (c) Andreas Bærentzen.
Source: <https://github.com/janba/GEL>.

## Microsoft Visual C++ runtime (Windows only)

The Visual C++ runtime libraries (`msvcp140.dll`, `vcruntime140.dll`, ...) are
redistributed under the Microsoft Visual Studio license terms for distributable code.
