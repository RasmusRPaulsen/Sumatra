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

1. Make sure `main` builds and works.
2. Decide the new version number from the changelog entries (see the table above).
3. In `CMakeLists.txt`, set `project(Sumatra VERSION x.y.z ...)`.
4. In `CHANGELOG.md`:
   - rename `## [Unreleased]` to `## [x.y.z] - YYYY-MM-DD` and add a new empty
     `## [Unreleased]` above it;
   - update the comparison links at the bottom.
5. Commit: `git commit -am "Release x.y.z"`
6. Tag and push: `git tag -a vx.y.z -m "Sumatra x.y.z"` and `git push origin main vx.y.z`

Tags always start with `v` (`v0.3.0`). The tag `0.2.0` predates this convention.

Once continuous integration is set up, pushing the tag builds the Windows installer
and the Linux AppImage and publishes them as a GitHub release, with the changelog
section as release notes.
