# Sumatra user guide

Sumatra shows and processes triangle meshes and point clouds. This guide explains
how to move around, how objects are handled, and what each menu does.

**Contents:**
[The window](#the-window) ·
[Moving around](#moving-around) ·
[Opening and saving](#opening-and-saving) ·
[Objects](#objects) ·
[Cutting and annotating](#cutting-and-annotating) ·
[Processing](#processing) ·
[Comparing and aligning](#comparing-and-aligning) ·
[Camera, animation and images](#camera-animation-and-images) ·
[Settings](#settings)

## The window

- **Menus:**
  - **File:** open, save, export, screenshots.
  - **View:** how the scene is shown; nothing in it changes your objects.
  - **Object:** inspect and edit single objects.
  - **Process:** change one object.
  - **Compare:** work with two or more objects.
- **Toolbar:** the two object windows (properties and surface values) and the
  **mouse mode**.
- **Status bar:** messages, picked point values and, on the right, the mouse mode.

The toolbar and status bar can be hidden in the **View** menu.

## Moving around

The **mouse mode** decides what the mouse moves. Switch it in the toolbar, in
**Object > Mouse mode**, or with the keys **C** and **A**.

| Mouse                                | Move camera (C)         | Move objects (A)                  |
|--------------------------------------|-------------------------|-----------------------------------|
| Left button                          | Rotate the view         | Rotate the object under the mouse |
| Middle button, or Shift + left       | Pan                     | Move the object                   |
| Right button, or the wheel           | Zoom                    | Scale the object                  |
| Ctrl + left button                   | Spin around the viewing direction | Spin the object         |

An object moved with the mouse keeps its own transformation.
**Object properties > Reset transform** undoes it.
Operations such as Compare and Save with transformation use the moved position.

| Key            | Action                                                                     |
|----------------|----------------------------------------------------------------------------|
| **R**          | Reset view: show all objects                                               |
| **Space**      | Show the point under the mouse in the status bar (position, scalar value); cuts or marks while cutting or annotating |
| **+ / -**      | Larger or smaller annotation sphere                                        |
| **F1**         | Mouse and keyboard help                                                    |

**View > Camera** has fixed views (front, back, left, right, top, bottom,
isometric). It can also save the camera to a JSON file and load it again, to
show several data sets from exactly the same viewpoint.

## Opening and saving

Open files with **File > Open** (Ctrl+O), by dragging them onto the window, or on
the command line: `Sumatra mesh1.stl mesh2.vtp`. **File > Recent files** lists the
last ten files.

| Reads                                    | Writes                              |
|------------------------------------------|-------------------------------------|
| VTK (`.vtk`, `.vtp`), STL, PLY, OBJ (with textures), VRML (`.wrl`) | VTK (`.vtk`, `.vtp`), STL, PLY |
| Points as text: `.txt`, `.pts`, `.dat`, `.csv`, `.bnd` (x y z, optionally normals, scalars or colours) | |
| MeshLab landmarks (`.pp`)                | |

**File > Save** (Ctrl+S) saves one object. You choose whether to apply the
object's transformation, whether to write normals and scalars, and binary or
text files.

**File > Export scene** saves the whole scene as OBJ, RenderMan RIB, VRML or VTP.

## Objects

Every file or result becomes an *object* in the scene.

**Object > Object properties** (Ctrl+P) is the main object window:
- How it is drawn: surface, wireframe, points, hidden; point size, line width,
  opacity, lighting, colour.
- Its scalars: shown or not, and the range of the colour map.
- Removing normals or scalars, resetting the transformation, deleting the object.

**Object > Surface values** shows numbers for an object: points and cells, and
statistics of its scalars (min, max, mean, standard deviation, median, RMS, 5 % and
95 % fractiles). The window can stay open while you work, and it opens by itself
after Compare and ICP. **Copy** puts the values on the clipboard.

**Object > Create primitive** makes a sphere, cube, cylinder or trapezoid.

**Object > Mirror** mirrors an object in the x direction.

Most operations ask which object to use, and whether to **replace the source with
the result** or to add the result as a new object (the default).

## Cutting and annotating

**Object > Cut with plane > Cut** shows a plane on the chosen object. Drag its
handles to place it, then press **Space** to remove the part on the side the
plane's normal points to.
- **Flip plane** makes Space remove the other side instead.
- **Undo cut** (Ctrl+Z) undoes the last cut.
- **Save plane** and **Load plane** store the plane in a file, to cut several
  objects the same way.

**Object > Annotate with sphere** shows a sphere you can move over the object.
- **Space** gives every point inside the sphere the *marker value* (1 by default,
  set it with **Set marker sphere value**).
- **+** and **-** change the size of the sphere.

Together with **Process > Scalars > Threshold** this cuts out regions by hand.
For example, mark a region with 1 on an object whose scalars are 0, then keep
the range -0.5 to 0.5 to remove the region.

## Processing

All in the **Process** menu.

**Normals**

| Item          | What it does |
|---------------|--------------|
| Compute       | Surface normals of a mesh; optionally flipped, or split at sharp edges (with a chosen angle) |
| PCA           | Normals for a point cloud, from a plane fitted to the nearest neighbours of each point. Choose the number of neighbours and the orientation: *consistent* (all pointing outwards), *towards the camera*, or not oriented. |
| From camera   | Sets all normals to point towards the camera; a quick way to orient scanned point clouds |
| Show as lines | Draws the normals as short lines (a new object) |

**Mesh**

| Item        | What it does |
|-------------|--------------|
| Smooth      | Smooths the surface (Laplacian or windowed sinc), optionally keeping boundaries and sharp edges. For stair-stepped surfaces from image segmentations, windowed sinc with about 100 iterations and a pass band of 0.001 works well. |
| Decimate    | Reduces the number of triangles by a percentage (quadric decimation, DecimatePro or quadric clustering) |
| Subdivide   | Splits triangles into smaller ones (linear, loop or butterfly) |
| Remesh      | Makes a new mesh with (nearly) equal edge lengths, using [GEL](https://github.com/janba/GEL). The target length defaults to the average edge length. The object's scalars can also be used as local target lengths. |
| Close holes | Fills holes in the surface |

**Point clouds**

| Item                     | What it does |
|--------------------------|--------------|
| Random point resampling  | Places a chosen number of random points on a surface, optionally with its normals. Useful for testing reconstruction and registration methods. |
| Subsampling              | Keeps a random subset of the points (with their normals and scalars) |

**Scalars**

| Item      | What it does |
|-----------|--------------|
| Threshold | Keeps the points whose scalar value is inside a range |
| Filtering | Smooths the scalars: each value becomes the average within a sphere around the point |

**Feature edges** shows boundary, sharp, manifold and non-manifold edges as a new
object. **Connectivity** finds the connected parts of an object: all parts as
separate objects, the largest, the outermost, the part closest to a point
(the last picked point by default), or parts connected through a scalar range.

## Comparing and aligning

All in the **Compare** menu. They work on a *source* and a *target* object.

| Item | What it does |
|------|--------------|
| Compare | For each point of the source, the distance to the closest point on the target is stored as scalars and shown with the colour map. It can be *signed* (inside or outside, from the target normals). Points that land on the target's boundary can be left out, which is needed when the surfaces only partly overlap. |
| ICP alignment | Rigidly aligns the source to the target with the iterative closest point algorithm. The transform can be applied to the source, a copy of it, or another object (for example a mesh that belongs to an aligned point cloud). Options: start by matching centroids, number of landmarks and iterations, stop error, leaving out edge points. The remaining distances can be stored as scalars. |
| Find closest points | For each point of the target, the closest source point within a maximum distance |
| Project surface | Moves each source point onto the target surface. It can also create a *displacement object* to use with Animate. |
| Merge points | Combines the points of two objects into one point cloud |
| Merge all into point cloud | Combines every object |

## Camera, animation and images

- **View > Rotate camera** turns the camera around the scene continuously.
- **View > Animate** moves an object along a displacement object with the same
  number of points, for example a shape mode from a statistical model, or the
  result of Project surface.
  - Choose the amplitude, the number of steps per cycle and the behaviour (linear,
    triangle, sine, or their positive versions).
  - It can hide the other objects, and it can save one cycle as numbered PNG
    images. Turn those into a video with, for example,
    `ffmpeg -i frame_%04d.png -pix_fmt yuv420p animation.mp4`.
- **File > Save screenshot** (Ctrl+Shift+S) saves the view as PNG, JPEG, BMP or
  TIFF.
- **View > Colour map** chooses one of seven colour maps for scalars.
- **View > Background** sets the background colour, plain or gradient.

## Settings

Default colours, point size, line width, background and colour map are set in your
own `SumatraSettings.json`. **Help > Open settings folder** opens its folder
(`~/.config/Sumatra` on Linux, `%LOCALAPPDATA%\Sumatra` on Windows). The file is
created from the defaults the first time Sumatra starts. Changes apply after a
restart.

**Help > About** shows the version, and the graphics card and OpenGL version in
use. If it names a software renderer such as *llvmpipe*, rendering will be slow. On
Linux remote desktops, see the note on VirtualGL in the [README](../README.md).
