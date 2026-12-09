# Sumatra

[![Build](https://github.com/RasmusRPaulsen/Sumatra/actions/workflows/build.yml/badge.svg)](https://github.com/RasmusRPaulsen/Sumatra/actions/workflows/build.yml)

Surface Manipulation and Transformation Toolkit: a fast and versatile viewer and
processing tool for triangle meshes and point clouds, for Windows and Linux.

Sumatra opens VTK (`.vtk`, `.vtp`), STL, PLY and OBJ files, and lets you inspect
and process them: normals, decimation, subdivision, smoothing, connectivity,
feature edges, cutting with planes, annotation and more.

This is the cross-platform Qt version. It replaces the original Windows-only MFC
Sumatra, and not all of the original features have been ported yet.

## Installing

Download the installer for your platform from the
[releases page](https://github.com/RasmusRPaulsen/Sumatra/releases).

## Using

- Open files with **File > Open**, by dragging them onto the window, or on the command
  line: `Sumatra mesh1.stl mesh2.vtp`
- `Sumatra --help` lists the command line options; **Help > About** shows the version.
- Colours, point size and line width defaults are set in `SumatraSettings.json`,
  next to the program.

## Building from source

See [docs/BUILDING.md](docs/BUILDING.md). In short, with Qt installed and `QTDIR` set:

```
cd deps && cmake --preset release && cmake --build --preset release && cd ..
cmake --preset release
cmake --build --preset release
```

## Project layout

| Folder       | Contents                                                            |
|--------------|---------------------------------------------------------------------|
| `src/geometry` | Mesh and point cloud algorithms (custom VTK filters, GEL remeshing). No Qt. |
| `src/core`   | The scene: surfaces, rendering state and operations on them.         |
| `src/app`    | The Qt user interface: main window, 3D view and dialogs.            |
| `resources`  | Icons, default settings, Windows resource file.                     |
| `deps`       | Builds VTK with the modules Sumatra needs.                          |
| `cmake`      | CMake helper modules (version, dependencies, compiler options).     |
| `packaging`  | Installer configuration.                                            |
| `docs`       | Build and release documentation.                                    |

## Versions and changes

See [CHANGELOG.md](CHANGELOG.md) for what changed in each version, and
[docs/RELEASING.md](docs/RELEASING.md) for how versions and releases work.

## License

MIT, see [LICENSE](LICENSE). Sumatra uses [Qt](https://www.qt.io) (LGPL v3),
[VTK](https://vtk.org) (BSD) and [GEL](https://github.com/janba/GEL) (MIT).
