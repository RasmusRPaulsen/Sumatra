# Versions, changelog and releases

## Version numbers

Sumatra uses [semantic versioning](https://semver.org): `MAJOR.MINOR.PATCH`.

| Change                                        | Example         |
|-----------------------------------------------|-----------------|
| Bug fixes only                                | 0.3.0 -> 0.3.1  |
| New features, old files and settings still work | 0.3.1 -> 0.4.0  |
| Incompatible change (after 1.0)               | 1.4.2 -> 2.0.0  |

While the major version is 0, the minor version marks feature releases.
Version 1.0.0 is planned for when the Qt version covers the features of the old MFC Sumatra.

The version is defined in exactly one place: the `project(... VERSION x.y.z)` line in
the top-level `CMakeLists.txt`. The window title, the About box, `--version`, the
Windows file properties and the installers are all generated from it. Do not write
the version number anywhere else.

Builds between releases identify themselves with `git describe`, for example
`v0.3.0-12-g4f2a9c1-dirty`: 12 commits after v0.3.0, at commit 4f2a9c1, with
uncommitted changes. That string is shown in the About box, so a bug report
always says exactly which build it came from.

## Changelog

`CHANGELOG.md` follows [Keep a Changelog](https://keepachangelog.com).
When you change something a user would notice, add a line under `## [Unreleased]`
in the same commit, in one of these sections:

- **Added** for new features
- **Changed** for changes in existing behaviour
- **Deprecated** for features that will be removed
- **Removed** for removed features
- **Fixed** for bug fixes

Write for users, not developers: "Smoothing no longer moves boundary points" rather
than "fix flag in vtkWindowedSincPolyDataFilter call".

## Making a release

1. Make sure `main` builds and works. Every push builds installers: on the
   repository's *Actions* tab, open the latest run and download the packages under
   *Artifacts* to try them before releasing.
2. Decide the new version number from the changelog entries (see the table above).
3. In `CMakeLists.txt`, set `project(Sumatra VERSION x.y.z ...)`.
4. In `CHANGELOG.md`:
   - rename `## [Unreleased]` to `## [x.y.z] - YYYY-MM-DD` and add a new empty
     `## [Unreleased]` above it;
   - update the comparison links at the bottom.
5. Check the release notes come out right: `python tools/release_notes.py vx.y.z`
6. Commit: `git commit -am "Release x.y.z"`
7. Tag and push: `git tag -a vx.y.z -m "Sumatra x.y.z"` and `git push origin main vx.y.z`

Pushing the tag starts the build on GitHub. When it finishes (a few minutes, or
longer if VTK has to be rebuilt) there is a **draft** release on the repository's
*Releases* page with:

- `Sumatra-x.y.z-win64.exe`: Windows installer
- `Sumatra-x.y.z-win64.zip`: Windows, portable (unzip and run `bin/Sumatra.exe`)
- `Sumatra-x.y.z-amd64.deb`: Ubuntu 24.04 and newer, for all users
  (`sudo apt install ./Sumatra-x.y.z-amd64.deb`). The package is called
  `sumatra-surface`, because Ubuntu has an unrelated package called `sumatra`.
- `Sumatra-x.y.z-x86_64.AppImage`: Linux (make executable and run)

and the changelog section as release notes. Check it, then press **Publish release**.

The build refuses to make a release if the tag, the version in `CMakeLists.txt` and
the changelog don't agree.

Tags always start with `v` (`v0.3.0`). The tag `0.2.0` predates this convention.

## What the packages contain

- Sumatra, the VTK libraries, Qt with its plugins and, on Windows, the Visual C++
  runtime, so nothing else needs to be installed.
- The default `SumatraSettings.json` next to the program. On first start it is copied
  to the user's settings folder, where it can be edited.
- Licenses of Sumatra and the third-party libraries, in `share/doc/sumatra`.

The Windows installer adds a Start menu entry, a desktop shortcut and an uninstaller,
and adds Sumatra to *Open with* for `.vtk`, `.vtp`, `.stl`, `.ply` and `.obj` files
without changing the default program for them. Installing a new version replaces the
old one.
