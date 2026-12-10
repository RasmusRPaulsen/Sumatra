# Building Sumatra

## Requirements

| Tool / library | Version            | Notes                                                      |
|----------------|--------------------|------------------------------------------------------------|
| C++ compiler   | C++20              | Visual Studio 2026 (or 2022 17.10+), GCC 11+, Clang 14+    |
| CMake          | 3.28 or newer      | Recent Visual Studio versions include it                    |
| Ninja          | any                | Included with Visual Studio                                |
| Qt             | 6.5 or newer       | 6.8 LTS recommended. Official installer or `aqtinstall`    |
| VTK            | 9.7                | Built by `deps/`, see below                                |
| GEL            | 0.8.2              | Downloaded automatically at configure time                 |

On Windows, run the commands below from a *Developer PowerShell for VS 2026* (or an
*x64 Native Tools Command Prompt*), so that the compiler and Ninja are on the path.
Opening the folder in Visual Studio itself also works and needs no extra setup.

On Linux (Ubuntu/Debian) you also need the OpenGL and X11 development packages:

```
sudo apt install build-essential ninja-build libgl1-mesa-dev libxkbcommon-dev
```

## 1. Install Qt

Install Qt 6 with the [Qt online installer](https://www.qt.io/download-qt-installer-oss)
(component *MSVC 2022 64-bit* on Windows, which also works with Visual Studio 2026; *Desktop gcc 64-bit* on Linux), or with
[aqtinstall](https://github.com/miurahr/aqtinstall):

```
pip install aqtinstall
aqt install-qt windows desktop 6.8.3 win64_msvc2022_64 -O C:/Qt
```

Then set `QTDIR` to the Qt folder, for example `C:\Qt\6.8.3\msvc2022_64`.
This is the only environment variable the build uses.

## 2. Build VTK (once)

```
cd deps
cmake --preset release
cmake --build --preset release
cd ..
```

This downloads VTK 9.7, builds only the modules Sumatra uses with Qt support, and
installs the result in `build/deps/release/install`. It takes 10-20 minutes and only
needs repeating when the VTK version or the list of VTK modules in `deps/CMakeLists.txt`
changes.

For Debug builds of Sumatra on Windows, also run the `debug` preset in `deps/`:
Visual Studio cannot mix Debug and Release libraries.

## 3. Build Sumatra

```
cmake --preset release
cmake --build --preset release
```

The program is `build/release/src/app/Sumatra.exe` (`Sumatra` on Linux). The build
copies the settings file and, on Windows, the Qt and VTK DLLs next to it, so it can be
run directly.

Run the automated tests with:

```
ctest --preset release
```

They load a test mesh, run the main operations on it without opening a window and
check the results (`tests/test_scene.cpp`). They also run on GitHub for every push.

Visual Studio, VS Code (CMake Tools extension), CLion and Qt Creator all read
`CMakePresets.json`: open the folder and choose the *Release* or *Debug* preset.

## Packages

To build the Windows installer and zip locally (the installer needs
[NSIS](https://nsis.sourceforge.io)):

```
cd build/release
cpack                 # installer and zip, or: cpack -G ZIP
```

The packages are written to `build/release/packages`. The Linux AppImage and `.deb`
are built by the GitHub workflow (`.github/workflows/build.yml`), which shows the
steps; the `.deb` is made from the AppImage folder by `tools/make_deb.sh`.

## Options

| CMake variable                 | Default  | Meaning                                         |
|--------------------------------|----------|-------------------------------------------------|
| `SUMATRA_WARNINGS_AS_ERRORS`   | `OFF`    | Treat compiler warnings as errors               |
| `SUMATRA_BUILD_TESTS`          | `ON`     | Build the automated tests                       |
| `SUMATRA_GEL_VERSION`          | `v0.8.2` | GEL git tag to download                         |
| `FETCHCONTENT_SOURCE_DIR_GEL`  |          | Use a local GEL checkout instead of downloading |

Personal settings (for example a different Qt or VTK location) go in a
`CMakeUserPresets.json`, which git ignores.

## Further reading

- Qt: [deploying on Windows](https://doc.qt.io/qt-6/windows-deployment.html),
  [Linux](https://doc.qt.io/qt-6/linux.html),
  [drag and drop](https://doc.qt.io/qt-6/dnd.html),
  [JSON](https://doc.qt.io/qt-6/qtcore-serialization-savegame-example.html)
- VTK: [build documentation](https://gitlab.kitware.com/vtk/vtk/-/blob/master/Documentation/docs/build_instructions/build.md)
- Coding style references: [Google](https://google.github.io/styleguide/cppguide.html#Naming),
  [Qt](https://wiki.qt.io/Qt_Coding_Style)
