# Porting the MFC features to the Qt version

The table lists every feature of the original MFC Sumatra (its menus and dialogs)
and its state in the Qt version. Use it to choose what to port, and in which order.

**How to use it:** fill in the **Priority** column (for example `1` = must have,
`2` = nice to have, `3` = later, `-` = drop), then ask Claude to port the
features with priority 1.

## Status

| Status            | Meaning                                                                            |
|-------------------|------------------------------------------------------------------------------------|
| **Done**          | In the Qt version (menu and dialog).                                               |
| **Logic only**    | The computation is already ported (`C3DScene`); only the menu and dialog are missing. |
| **Stub**          | `C3DScene` has the function but it does nothing. It needs code that was never ported. |
| **Missing**       | Neither the computation nor the user interface is in the Qt version.               |

Effort: **S** = menu entry or simple input box, **M** = new dialog,
**L** = new computation or significant work.

## File

| Feature                     | Status     | Effort | Priority | Notes |
|-----------------------------|------------|--------|----------|-------|
| Open file                   | Done       |        |          | Also drag and drop, and files on the command line |
| Save file                   | Done       |        |          | |
| Export scene                | Done       |        |          | OBJ, RIB, VRML, VTP |
| Save screenshot             | Done       | S      |  1        | PNG, JPEG, BMP, TIFF |
| Close all                   | Done       | S      |   1       | |
| Exit                        | Done       | S      |    1      | |
| Load plane / Save plane     | Done       | S      |     1     | Object > Cut with plane; only while cutting |

## Edit (MFC)

| Feature                     | Status     | Effort | Priority | Notes |
|-----------------------------|------------|--------|----------|-------|
| Undo                        | Done       |        |          | Object > Cut with plane > Undo cut (also Ctrl+Z) |
| Cut / Copy / Paste          | Missing    | -      |      -    | Empty MFC template entries; suggest drop |
| Create cylinder, cube, sphere | Done     |        |          | Object > Create primitive |
| Create trapezoid            | Done       | S      |       1   | In the Create primitive dialog; created at the origin |
| Subdivide, decimate, smooth | Done       |        |          | In the Process menu |
| Surface reconstruction: FastRBF | Missing | L     |        -  | Used the commercial FastRBF library; suggest drop |

## View

| Feature                     | Status     | Effort | Priority | Notes |
|-----------------------------|------------|--------|----------|-------|
| Scalar bar                  | Done       |        |          | |
| Axes                        | Done       |        |          | |
| Toolbar / Status bar toggles | Done      | S      |    2      | Toolbar with open, save, object properties, surface values and the mouse mode; both can be hidden in the View menu |
| Surface values              | Done       | M      |     2     | Object > Surface values: points, cells and scalar statistics (min, max, mean, sdev, median, RMS, 5 % and 95 % fractiles) of an object, as in MFC. Stays open and updates; opens by itself after Compare and ICP; Copy button |
| Rotate camera               | Done       | S      |      1    | Continuous rotation |
| Camera: front, back, left, right, top, bottom, isometric | Done    | S | 2 | Same directions as MFC |
| Camera: save / load         | Done       | S      |      3    | Saved as JSON (the MFC `.suc` format was dropped) |
| Animate modes               | Done       | M      |      3    | View > Animate: amplitude, steps per cycle, six behaviours, hide other objects; "create movie" now saves one cycle as numbered PNG frames (make a video with e.g. `ffmpeg -i frame_%04d.png`) |

## Options

| Feature                     | Status     | Effort | Priority | Notes |
|-----------------------------|------------|--------|----------|-------|
| Object properties           | Done       |        |          | |
| Background colour           | Done       |        |          | |
| Actor trackball mode        | Done       | S      |     1     | Mouse mode "Move camera" / "Move objects" in the toolbar and Object > Mouse mode; keys C/A; shown in the status bar |
| Gradient background         | Done       | S      |     2     | |
| Scalar bar colour map (7 maps) | Done    | S      |     2     | Rainbow, blue-skin, grey-blue, inverse rainbow, dark grey-golden, hot, bone; default from `ColorBar` in the settings file |

## Manipulate

| Feature                     | Status     | Effort | Priority | Notes |
|-----------------------------|------------|--------|----------|-------|
| Cut plane                   | Done       |        |          | Space cuts, M mirrors |
| Flip plane                  | Done       | S      |    3      | |
| Marker sphere               | Done       |        |          | "Annotate with sphere" |
| Marker value                | Done       |        |          | |

## Process

| Feature                     | Status     | Effort | Priority | Notes |
|-----------------------------|------------|--------|----------|-------|
| Normals: calculate          | Done       |        |          | |
| Normals: visualise          | Done       |        |          | MFC dialog had options (e.g. flipped normals); Qt uses defaults |
| Normals: create from camera | Done       | S      |   3       | |
| Normals: PCA normals        | Done       | L      |    3      | Process > Normals > PCA, with VTK's `vtkPCANormalEstimation` instead of the dropped MRF code: neighbours per normal; orientation consistent (pointing outwards), towards the camera, or none; flip; show as lines. Needs VTK's FiltersPoints module |
| Compare (surface distance)  | Done       | M      |     1     | Options: signed, exclude edge points, replace source |
| ICP (align two surfaces)    | Done       | M      |      1    | `DoICPAlignment` |
| Flip object                 | Done       | S      |      2    | Mirror in x; named "Mirror object" |
| Scalars: threshold          | Done       | M      |     2     | Process > Scalars > Threshold; the range defaults to the object's scalar range |
| Scalars: filtering          | Done       | M      |     2     | Process > Scalars > Filtering; sphere radius defaults to twice the average edge length |
| Calculate feature edges     | Done       |        |          | |
| Connectivity                | Done       |        |          | |
| Close holes                 | Done       | S      |     1     | |
| Find closest points         | Done       | M      |     1     | |
| Merge points (two objects)  | Done       | M      |    1      | `DoMerge` |
| Projecting: surface on surface | Done     | M      |    3      | Compare > Project surface; optional displacement object to use with Animate |
| Surface reconstruction: MRF | Stub       | L      |    -      | Needs porting of the MRF reconstruction code |
| Random point resampling     | Done       | M      |    2      | Process > Point clouds |
| Point cloud subsampling     | Done       | M      |    2      | Process > Point clouds |
| Merge all sets              | Done       | S      |    3      | Merges all objects into one point cloud |
| Remesh (GEL)                | Done       | M      |    2      | Process > Mesh > Remesh; target edge length (defaults to the average) or lengths from scalars |

## Help

| Feature                     | Status     | Effort | Priority | Notes |
|-----------------------------|------------|--------|----------|-------|
| About                       | Done       |        |          | Version, build, Qt and VTK versions |
| Help                        | Missing    | S–M    |    4      | Could link to a user guide in `docs/` or on GitHub |

## New: settings, installation and remote graphics

Not in the MFC version; suggestions for the Qt version.

| Feature                     | Status     | Effort | Priority | Notes |
|-----------------------------|------------|--------|----------|-------|
| Per-user settings file      | Done       | S      |    1      | Copy the bundled `SumatraSettings.json` to `~/.config/Sumatra/` (Linux) or `%LOCALAPPDATA%\Sumatra\` (Windows) on first start and read it from there. Today it is read-only inside the AppImage and in `Program Files` |
| Help > Open settings folder | Done       | S      |    1      | Opens the folder with the user's settings file |
| Linux `.deb` package        | Done       | M      |    1      | For all users: `sudo apt install ./Sumatra-….deb` (package `sumatra-surface`), system-wide menu entry and icon, clean `apt remove`; built by CI next to the AppImage |
| AppImage `--install-desktop` | Done      | S      |     2     | For one user, no admin rights: writes the menu entry and icon to `~/.local/share/` (and `--uninstall-desktop`); tested in CI |
| Start with `vglrun` automatically | Done    | S–M |     2     | Start script in the `.deb` and the AppImage: use `vglrun` when it is installed and the session is remote (ThinLinc); `SUMATRA_VGLRUN=0/1` overrides. ThinLinc is recognised by `TLSESSIONDATA`; script in `resources/linux/sumatra-launcher.sh` |
| Show OpenGL renderer in About | Done     | S      |    1      | E.g. "NVIDIA …" vs "llvmpipe" (software), to see whether `vglrun`/GPU rendering is active |
