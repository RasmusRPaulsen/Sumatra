<h1 align="center">Sumatra</h1>

<p align="center">
  <b>Surface Manipulation and Transformation Toolkit</b><br>
  A fast viewer and processing tool for triangle meshes and point clouds, for Windows and Linux.
</p>

<p align="center">
  <a href="https://github.com/RasmusRPaulsen/Sumatra/releases/latest"><img alt="Latest release" src="https://img.shields.io/github/v/release/RasmusRPaulsen/Sumatra?include_prereleases&label=download"></a>
  <a href="https://github.com/RasmusRPaulsen/Sumatra/actions/workflows/build.yml"><img alt="Build" src="https://github.com/RasmusRPaulsen/Sumatra/actions/workflows/build.yml/badge.svg"></a>
  <img alt="Windows and Linux" src="https://img.shields.io/badge/platform-Windows%20%7C%20Linux-blue">
  <a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/license-MIT-green"></a>
</p>

<p align="center">
  <img src="docs/images/sumatra-main.png" alt="Sumatra showing an ear canal surface coloured by its distance to another ear canal" width="85%"><br>
  <sub>Two ear canals aligned with ICP and compared: the colours show the signed distance in mm.</sub>
</p>

Sumatra opens meshes and point clouds in a second and lets you look at them, measure
them and process them without writing code: compare two surfaces, align scans, clean
and remesh meshes, estimate normals, and make images and animations for papers and
talks.

## Highlights

|  |  |
|---|---|
| **View** | VTK, STL, PLY, OBJ (with textures) and VRML meshes, and point clouds from text files. Surfaces, wireframes, points; scalars shown with seven colour maps. |
| **Compare** | Distances from one surface to another, shown as colours, with statistics (mean, median, RMS, fractiles) in the *Surface values* window. |
| **Align** | Iterative closest point (ICP) alignment, closest points, projection of one surface onto another. |
| **Process** | Smoothing, decimation, subdivision, remeshing to a target edge length, hole closing, connectivity, feature edges. |
| **Point clouds** | PCA normals with consistent orientation, random resampling of surfaces, subsampling, merging. |
| **Edit** | Cut with a plane, mark regions with a sphere and threshold them away, mirror objects. |
| **Present** | Saved camera views, continuous rotation, animation of shape modes with export to image frames, screenshots. |

## Download

Get the latest version from the [releases page](https://github.com/RasmusRPaulsen/Sumatra/releases):

| System | Package |
|---|---|
| **Windows 10/11** | The installer (`Sumatra-x.y.z-win64.exe`), or the portable `.zip` |
| **Ubuntu 24.04 and newer**, for all users | `sudo apt install ./Sumatra-x.y.z-amd64.deb`, then start Sumatra from the applications menu or with `sumatra`. The package is called `sumatra-surface` (remove it with `sudo apt remove sumatra-surface`). |
| **Other Linux**, no installation | The `.AppImage`: make it executable and run it. `--install-desktop` adds it to your own applications menu. |

> **Windows warning:** the Windows packages are not code-signed, so Microsoft Defender
> SmartScreen may show *"Windows protected your PC"* the first time you run them.
> Click **More info**, then **Run anyway**. Your browser may also say the download is
> uncommon; choose **Keep**.

> **Remote Linux desktops (ThinLinc):** Sumatra starts itself with VirtualGL (`vglrun`)
> when it is installed, so it renders on the server's GPU. **Help > About** shows the
> graphics card in use. Set `SUMATRA_VGLRUN=0` (never) or `SUMATRA_VGLRUN=1` (always)
> to override.

## Quick start

1. **Open** one or more files: **File > Open**, drag them onto the window, or
   `Sumatra scan1.ply scan2.stl` on the command line.
2. **Look around** with the mouse: left button rotates, middle button (or Shift + left)
   pans, right button or the wheel zooms. **R** shows everything again.
3. **Inspect** an object in **Object properties** (Ctrl+P): colour, opacity,
   wireframe, scalars. **Surface values** shows its size and scalar statistics.
4. **Process** it from the **Process** menu, or **compare** two objects from the
   **Compare** menu. Results are added as new objects, so the originals are kept.
5. **Save** results with **File > Save** (Ctrl+S) and the view with
   **File > Save screenshot** (Ctrl+Shift+S).

The toolbar switches the **mouse mode** between moving the camera and moving
objects (keys **C** and **A**). **Help > Mouse and keyboard** (F1) lists all keys.

<p align="center">
  <img src="docs/images/sumatra-smoothing.png" alt="A stair-stepped aorta surface next to the same surface after smoothing and remeshing" width="85%"><br>
  <sub>An aorta surface from a CT segmentation (left), and the same surface smoothed and remeshed (right).</sub>
</p>

The [**user guide**](docs/USER_GUIDE.md) describes every menu and dialog.

## Settings

Default colours, point size, line width, background and colour map are set in your
own `SumatraSettings.json`. **Help > Open settings folder** opens its folder
(`~/.config/Sumatra` on Linux, `%LOCALAPPDATA%\Sumatra` on Windows).

## For developers

Sumatra is written in C++20 with [Qt 6](https://www.qt.io), [VTK 9](https://vtk.org)
and [GEL](https://github.com/janba/GEL), built with CMake.
[docs/BUILDING.md](docs/BUILDING.md) explains the build. In short, with Qt installed
and `QTDIR` set:

```
cd deps && cmake --preset release && cmake --build --preset release && cd ..
cmake --preset release
cmake --build --preset release
ctest --preset release
```

| Folder | Contents |
|---|---|
| `src/geometry` | Mesh and point cloud algorithms (VTK filters, GEL remeshing); no Qt |
| `src/core` | The scene: objects, rendering state and the operations on them |
| `src/app` | The Qt user interface: main window, 3D view and dialogs |
| `tests` | Automated tests of the scene operations |
| `deps` | Builds VTK with the modules Sumatra needs |
| `docs` | User guide, building, releasing, porting notes |

Changes in each version are in [CHANGELOG.md](CHANGELOG.md), and
[docs/RELEASING.md](docs/RELEASING.md) describes how releases are made.

## History

Sumatra was first written around 2008 by Rasmus R. Paulsen at DTU as a Windows MFC
program, and used in research on shape modelling and surface reconstruction. This version is a cross-platform rewrite with Qt; the
[porting notes](docs/MFC_PORTING.md) track which features of the original have
been carried over.

## License

MIT, see [LICENSE](LICENSE). Sumatra uses [Qt](https://www.qt.io) (LGPL v3),
[VTK](https://vtk.org) (BSD) and [GEL](https://github.com/janba/GEL) (MIT).
