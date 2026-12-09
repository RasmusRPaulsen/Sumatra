#!/usr/bin/env python3
"""Print the release notes for a version, taken from CHANGELOG.md.

    python tools/release_notes.py v0.3.0

Also checks that the version matches project(... VERSION x.y.z) in
CMakeLists.txt, so a release tag can't disagree with the version the program
reports. Exits with an error message if anything doesn't match.
Used by the release job in .github/workflows/build.yml.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def project_version() -> str:
    text = (ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
    match = re.search(r"project\s*\(\s*Sumatra\b.*?\bVERSION\s+([0-9]+\.[0-9]+\.[0-9]+)", text, re.S)
    if not match:
        sys.exit("Could not find project(Sumatra VERSION x.y.z) in CMakeLists.txt")
    return match.group(1)


def changelog_section(version: str) -> str:
    text = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    pattern = rf"^## \[{re.escape(version)}\][^\n]*\n(.*?)(?=^## \[|^\[[^\]]+\]: |\Z)"
    match = re.search(pattern, text, re.S | re.M)
    if not match or not match.group(1).strip():
        sys.exit(f"CHANGELOG.md has no section '## [{version}] - YYYY-MM-DD' with entries")
    return match.group(1).strip()


def main() -> None:
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    tag = sys.argv[1]
    version = tag[1:] if tag.startswith("v") else tag

    cmake_version = project_version()
    if version != cmake_version:
        sys.exit(f"Tag {tag} does not match the version in CMakeLists.txt ({cmake_version})")

    sys.stdout.write(changelog_section(version) + "\n")


if __name__ == "__main__":
    main()
