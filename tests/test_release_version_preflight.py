"""The release tag and the packaged version must agree before anything builds.

Building the `v2.2.0` tag with this repository's own publish steps produces
`flexaidds-2.0.3.*`, so a release can be announced under one version and served
under another. These tests pin the preflight that catches it and the wiring
that makes `pypi-release.yml` run it before its build and publish jobs.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts" / "ci"))

import check_release_version as rv  # noqa: E402

WORKFLOW = REPO_ROOT / ".github/workflows/pypi-release.yml"


def _tree(tmp_path: Path, pyproject_version: str, module_version: str) -> Path:
    (tmp_path / "python" / "flexaidds").mkdir(parents=True)
    (tmp_path / "python" / "pyproject.toml").write_text(
        '[build-system]\nrequires = ["setuptools"]\n\n'
        f'[project]\nname = "flexaidds"\nversion = "{pyproject_version}"\n',
        encoding="utf-8",
    )
    (tmp_path / "python" / "flexaidds" / "__version__.py").write_text(
        f'__version__ = "{module_version}"\n', encoding="utf-8"
    )
    return tmp_path


def test_this_tree_is_internally_consistent():
    """Both in-tree sources agree, which is why the old gate passed."""
    assert rv.project_version(REPO_ROOT) == rv.module_version(REPO_ROOT)


def test_matching_tag_passes(tmp_path: Path):
    root = _tree(tmp_path, "2.3.0", "2.3.0")
    assert rv.check(root, "v2.3.0") == "2.3.0"


def test_the_release_that_shipped_is_rejected(tmp_path: Path):
    """v2.2.0 over a 2.0.3 tree: the case this gate exists for."""
    root = _tree(tmp_path, "2.0.3", "2.0.3")
    with pytest.raises(rv.VersionMismatch) as exc:
        rv.check(root, "v2.2.0")
    message = str(exc.value)
    assert "v2.2.0" in message and "2.0.3" in message


def test_disagreeing_in_tree_sources_are_rejected(tmp_path: Path):
    root = _tree(tmp_path, "2.3.0", "2.0.3")
    with pytest.raises(rv.VersionMismatch):
        rv.check(root, "v2.3.0")


def test_no_tag_still_checks_the_two_sources(tmp_path: Path):
    root = _tree(tmp_path, "2.3.0", "2.0.3")
    with pytest.raises(rv.VersionMismatch):
        rv.check(root, None)


def test_cli_selftest_passes():
    proc = subprocess.run(
        [sys.executable, "scripts/ci/check_release_version.py", "--selftest"],
        cwd=REPO_ROOT, capture_output=True, text=True, timeout=60, check=False,
    )
    assert proc.returncode == 0, proc.stderr


def test_publish_jobs_cannot_run_before_the_preflight():
    """A later edit must not be able to publish around the gate."""
    data = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))
    jobs = data["jobs"]
    assert "preflight" in jobs, "pypi-release.yml must keep a preflight job"

    def depends_on_preflight(job_id: str, seen: frozenset[str] = frozenset()) -> bool:
        needs = jobs[job_id].get("needs") or []
        if isinstance(needs, str):
            needs = [needs]
        if "preflight" in needs:
            return True
        return any(
            dep in jobs and dep not in seen
            and depends_on_preflight(dep, seen | {job_id})
            for dep in needs
        )

    for job_id in jobs:
        if job_id == "preflight":
            continue
        assert depends_on_preflight(job_id), (
            f"job {job_id!r} can run without the release version preflight"
        )


def test_preflight_receives_the_release_tag():
    text = WORKFLOW.read_text(encoding="utf-8")
    assert "scripts/ci/check_release_version.py" in text
    assert "github.event.release.tag_name" in text
