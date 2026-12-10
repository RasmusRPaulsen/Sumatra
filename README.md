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

Download a package from the
[releases page](https://github.com/RasmusRPaulsen/Sumatra/releases):

- **Windows:** the installer (`.exe`), or the portable `.zip`.
- **Ubuntu (24.04 and newer), for all users:**
  `sudo apt install ./Sumatra-x.y.z-amd64.deb`, then start Sumatra from the
  applications menu or with `sumatra`.
- **Linux, without installing:** the `.AppImage`; make it executable and run it. To add it to your applications menu, run it once with `--install-desktop`.

In remote ThinLinc sessions on Linux, Sumatra starts itself with VirtualGL
(`vglrun`) when it is installed, so it renders on the GPU. **Help > About** shows the
graphics card in use. Set `SUMATRA_VGLRUN=0` (never) or `SUMATRA_VGLRUN=1` (always)
to override.

## Using

- Open files with **File > Open**, by dragging them onto the window, or on the command
  line: `Sumatra mesh1.stl mesh2.vtp`
- `Sumatra --help` lists the command line options; **Help > About** shows the version.
- Colours, point size, line width, background and the colour map are set in your
  own `SumatraSettings.json`: **Options > Open settings folder** opens its folder
  (`~/.config/Sumatra` on Linux, `%LOCALAPPDATA%\Sumatra` on Windows). It is created
  from the defaults on first start; changes apply after a restart.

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
