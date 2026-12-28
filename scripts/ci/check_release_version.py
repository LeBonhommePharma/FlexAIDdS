#!/usr/bin/env python3
"""Fail a release before it builds when the tag and the package version differ.

Why this exists
---------------
`pypi-release.yml` builds from whatever commit the release tag points at and
publishes the artifacts that commit produces. Nothing compares the tag to the
version inside the package, so a release tagged `vA` can publish a
distribution labelled `B`. That is reproducible today: building the tag
`v2.2.0` source tree with this repository's own publish steps emits
`flexaidds-2.0.3.tar.gz` and `flexaidds-2.0.3-py3-none-any.whl`, and the
installed package reports `2.0.3`. An index records the metadata version, not
the tag, so the published release would be unreachable under the name it was
announced with.

The existing version gate in `pypi-release.yml` and `packaging.yml` compares
`python/pyproject.toml` with the installed `flexaidds.__version__` -- the two
in-tree sources agree with each other and both disagree with the tag, so that
gate passes.

What it checks
--------------
1. `python/pyproject.toml` `[project] version` and
   `python/flexaidds/__version__.py` agree with each other.
2. When a release tag is supplied, its numeric part equals that version.

No version literal appears here: both values are read from the tree and the
tag comes from the workflow context, so this file needs no edit at any release.

Usage:
  python3 scripts/ci/check_release_version.py                 # sources agree
  python3 scripts/ci/check_release_version.py --tag v2.3.0    # and match tag
  python3 scripts/ci/check_release_version.py --selftest
"""
from __future__ import annotations

import argparse
import re
import sys
import tomllib
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent

PYPROJECT = Path("python/pyproject.toml")
VERSION_PY = Path("python/flexaidds/__version__.py")


class VersionMismatch(Exception):
    """Raised when the tag and the packaged version cannot both be right."""


def project_version(root: Path) -> str:
    """The static PEP 621 version, read the way a build backend reads it.

    Parsed as TOML rather than scanned line by line: `version = "2.3.0"  # bump`
    and `[project]  # the published package` are both valid declarations, and
    reading them by hand reports the comment as part of the version or misses
    the table altogether, so the gate would reject a release that is correct.
    """
    with (root / PYPROJECT).open("rb") as handle:
        data = tomllib.load(handle)
    version = (data.get("project") or {}).get("version")
    if not isinstance(version, str):
        raise VersionMismatch(f"no static version in [project] of {PYPROJECT}")
    return version


def module_version(root: Path) -> str:
    """`__version__` as the package reports it at runtime."""
    text = (root / VERSION_PY).read_text(encoding="utf-8")
    match = re.search(r'^__version__\s*=\s*"([^"]+)"', text, re.M)
    if not match:
        raise VersionMismatch(f"no __version__ assignment in {VERSION_PY}")
    return match.group(1)


def tag_version(tag: str) -> str:
    """The version a tag announces. `v2.3.0` -> `2.3.0`."""
    return tag[1:] if tag.startswith(("v", "V")) else tag


def check(root: Path, tag: str | None) -> str:
    packaged = project_version(root)
    runtime = module_version(root)
    if packaged != runtime:
        raise VersionMismatch(
            f"{PYPROJECT} says {packaged} and {VERSION_PY} says {runtime}.\n"
            "A build would label the distribution with the pyproject value and "
            "the installed package would report the other."
        )
    if tag:
        announced = tag_version(tag)
        if announced != packaged:
            raise VersionMismatch(
                f"release tag {tag} announces {announced}, but this commit "
                f"packages {packaged}.\n"
                f"Publishing would upload flexaidds-{packaged} under a release "
                f"called {tag}, and the index would serve {packaged}.\n"
                "Either tag the release to match the packaged version, or bump "
                f"{PYPROJECT} and {VERSION_PY} (and the files that read them) "
                "to the version being released, then re-tag."
            )
    return packaged


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tag", default="", help="release tag, e.g. v2.3.0")
    parser.add_argument("--root", default=str(REPO_ROOT))
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args(argv)

    if args.selftest:
        return _selftest()

    try:
        version = check(Path(args.root), args.tag or None)
    except VersionMismatch as exc:
        print(f"release version preflight FAILED\n{exc}", file=sys.stderr)
        return 1
    if args.tag:
        print(f"release version preflight ok: tag {args.tag} packages {version}")
    else:
        print(
            "release version preflight ok: in-tree sources agree on "
            f"{version} (no release tag supplied, so nothing was compared "
            "against a tag)"
        )
    return 0


def _selftest() -> int:
    """Prove the gate fires on the case that shipped, with no repo edits."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "python" / "flexaidds").mkdir(parents=True)
        (root / PYPROJECT).write_text(
            '[build-system]\nrequires = ["setuptools"]\n\n'
            '[project]\nname = "flexaidds"\nversion = "2.0.3"\n',
            encoding="utf-8",
        )
        (root / VERSION_PY).write_text(
            '__version__ = "2.0.3"\n', encoding="utf-8"
        )

        assert check(root, "v2.0.3") == "2.0.3"
        assert check(root, None) == "2.0.3"

        # A comment on the table header or the assignment is still a valid
        # static version, and the gate must not reject the release over it.
        (root / PYPROJECT).write_text(
            '[build-system]\nrequires = ["setuptools"]\n\n'
            '[project]  # the published package\nname = "flexaidds"\n'
            'version = "2.0.3"  # bump here and in __version__.py\n',
            encoding="utf-8",
        )
        assert check(root, "v2.0.3") == "2.0.3"

        for tag in ("v2.2.0", "v2.1.0", "2.2.0"):
            try:
                check(root, tag)
            except VersionMismatch:
                pass
            else:  # pragma: no cover
                raise SystemExit(f"selftest: {tag} vs 2.0.3 should have failed")

        (root / VERSION_PY).write_text(
            '__version__ = "2.2.0"\n', encoding="utf-8"
        )
        try:
            check(root, "v2.2.0")
        except VersionMismatch:
            pass
        else:  # pragma: no cover
            raise SystemExit("selftest: disagreeing in-tree sources should fail")

    print("selftest ok: matching tag passes, released-tag drift fails")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
