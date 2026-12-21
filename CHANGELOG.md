# Changelog

All notable changes to Sumatra are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and Sumatra uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
How to add entries and make a release is described in [docs/RELEASING.md](docs/RELEASING.md).

## [Unreleased]

## [0.3.1] - 2026-12-21

### Fixed
- Linux: `apt upgrade` replaced Sumatra with Ubuntu's unrelated `sumatra` package
  (a DNA sequence tool) with the same name. The Sumatra package is now called
  `sumatra-surface`. Installing it removes the old Sumatra package, and Ubuntu's
  `sumatra` if present, and apt no longer swaps them. The `sumatra` command, the
  menu entry and the file names of the downloads are unchanged.

## [0.3.0] - 2026-12-11

### Added
- Help > About dialog showing the version, exact build, and the Qt and VTK versions.
- Features from the original (MFC) Sumatra:
  - File: save screenshot (PNG, JPEG, BMP, TIFF), close all, exit.
  - View: camera views (front, back, left, right, top, bottom, isometric),
    saving and loading the camera (as JSON),
    and continuous camera rotation.
  - Options: move objects with the mouse (also keys A and C), gradient background,
    and seven colour maps for scalars. The default colour map comes from
    `ColorBar` in `SumatraSettings.json`.
  - Cut with plane: flip, save and load the plane.
  - Process: mirror object, close holes, normals from the camera, and merge all
    objects into one point cloud.
  - Process: compare (distance from one object to another), ICP alignment,
    find closest points, and merge the points of two objects.
  - Create: trapezoid.
  - View: surface values window with scalar statistics (opens after compare and ICP),
    and a toolbar; the toolbar and status bar can be hidden.
  - Process: scalar threshold, scalar filtering, random point resampling,
    point cloud subsampling, and remeshing.
  - View: animate an object along a displacement object (for example a shape
    mode), optionally saving one cycle as PNG frames.
  - Process: PCA normals for point clouds (now with VTK's normal estimation,
    oriented consistently), and projecting one surface onto another.
- New menu layout: **View** (display and camera), **Object** (object properties,
  surface values, mouse mode, create, mirror, cut with plane, annotate),
  **Process** (normals, mesh, point clouds, scalars) and **Compare** (operations on
  two or more objects). Labels use sentence case, and "..." marks items that open
  a dialog.
- A simpler toolbar: open, save, object properties, surface values and the mouse
  mode (move camera or move objects), which is also shown in the status bar.
- File > Recent files; the open dialog starts in the folder of the last file.
- Camera > Reset view (key R).
- Help > Mouse and keyboard (F1) lists the mouse buttons, keys and shortcuts.
- A user guide ([docs/USER_GUIDE.md](docs/USER_GUIDE.md)) and a new README with
  screenshots.
- Keyboard shortcuts for open, save, save screenshot (Ctrl+Shift+S), object
  properties (Ctrl+P), undo cut, close all (Ctrl+W) and exit.
- Each user has their own editable settings file (`~/.config/Sumatra` on Linux,
  `%LOCALAPPDATA%\Sumatra` on Windows), created from the defaults on first start.
  **Help > Open settings folder** opens it.
- Ubuntu `.deb` package (24.04 and newer): installs for all users with a menu entry
  and the `sumatra` command.
- Linux AppImage: `--install-desktop` adds Sumatra to your own applications menu
  (no admin rights needed); `--uninstall-desktop` removes it.
- Linux: in ThinLinc sessions Sumatra starts with VirtualGL (`vglrun`) when it is
  installed, for GPU rendering; `SUMATRA_VGLRUN=0/1` overrides.
- **Help > About** shows the graphics card and OpenGL version in use (to check
  for slow software rendering) and the settings file.
- `--help` and `--version` command line options.
- Version information in the Windows file properties of `Sumatra.exe`.
- This changelog and a documented release process.
- Automated Windows and Linux builds on GitHub for every push.
- Windows installer built with CPack/NSIS: Start menu entry, desktop shortcut,
  uninstaller, and *Open with Sumatra* for `.vtk`, `.vtp`, `.stl`, `.ply` and `.obj` files.
- Portable Windows zip and a Linux AppImage.
- License texts of Sumatra and the third-party libraries are included in all packages.
- Automated tests of the main operations (reading, saving, normals, decimation,
  subdivision, smoothing, feature edges, connectivity, remeshing), run on every push.

### Changed
- Source code reorganised into three layers: `src/geometry` (algorithms),
  `src/core` (scene) and `src/app` (Qt user interface).
- The version number is now defined once, in `CMakeLists.txt`, and generated into the code.
- Build uses CMake presets. VTK is built by the project in `deps/`, and GEL is
  downloaded automatically, so no environment variables other than `QTDIR` are needed.
- Upgraded to VTK 9.7 and GEL 0.8. Requires Qt 6.5 or newer, CMake 3.28 or newer
  and a C++20 compiler.

### Fixed
- Operations that cannot be carried out (for example on an invalid object, or
  visualising normals of a surface without normals) now show a message instead of
  silently doing nothing.
- A missing or invalid `SumatraSettings.json` is reported with the reason, and the
  default settings are used. Previously the background colour was then undefined.
- Two memory leaks when transforming surfaces.
- Files opened together (on the command line, or dragged in at once) are all in
  view; before, the camera fitted only the first.
- Windowed sinc smoothing normalises the coordinates first, as VTK recommends, so
  the result no longer depends on the size and position of the object.
- A crash in scalar threshold when no points were left.
- A file that is missing or cannot be read is reported in a message box, instead
  of VTK's own error window (VTK messages now go to the console).

### Removed
- Unused dependency on Qt Xml.
- The manual Qt Installer Framework installer (replaced by the CPack installer).

## [0.2.0] - 2022-10-19

First release with a Windows installer. Tagged in git as `0.2.0`.

### Added
- Decimation (DecimatePro, quadric decimation and quadric clustering).
- Subdivision (linear, butterfly and loop).
- Smoothing (Laplacian and windowed sinc).
- Windows installer with Start menu entry and file associations for `.vtp` and `.stl`.
- Export of the full scene.

### Fixed
- Reading multi-object and textured OBJ files.
- Debug builds.

## [0.1.0] - 2022-05-12

First version of the cross-platform Qt rewrite of the original MFC Sumatra. Not released separately.

### Added
- Opening surfaces by menu, drag and drop or command line; saving surfaces.
- Runs on Windows and Linux.
- Object properties: colours, opacity, point size, points rendered as spheres,
  culling, scalar ranges.
- Actor and camera interaction modes, point picking with cell information.
- Cutting with a plane, annotation with a marker sphere, undo of manipulations.
- Show axes and scalar bar, choose background colour.
- Compute and visualise normals, feature edges, connectivity.
- Geometric primitives (sphere, cube, cylinder, ...).
- Settings file (`SumatraSettings.json`).

[Unreleased]: https://github.com/RasmusRPaulsen/Sumatra/compare/v0.3.1...HEAD
[0.3.1]: https://github.com/RasmusRPaulsen/Sumatra/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/RasmusRPaulsen/Sumatra/compare/0.2.0...v0.3.0
[0.2.0]: https://github.com/RasmusRPaulsen/Sumatra/releases/tag/0.2.0
