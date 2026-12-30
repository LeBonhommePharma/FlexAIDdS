"""The reviewer's outage note must carry the real reason, not a fixed guess.

claude-code-review.yml is green whether or not a review happened, so this note
is the only thing that tells a reader the diff went unreviewed.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "scripts" / "ci"))

import check_github_workflows as gw  # noqa: E402
import claude_review_outcome as outcome  # noqa: E402

SCRIPT = REPO_ROOT / "scripts/ci/claude_review_outcome.py"
WORKFLOW = REPO_ROOT / ".github/workflows/claude-code-review.yml"


def _execution_file(tmp_path: Path, **result) -> str:
    message = {
        "type": "result",
        "subtype": "success",
        "is_error": True,
        "num_turns": 1,
        "total_cost_usd": 0,
        **result,
    }
    path = tmp_path / "claude-execution-output.json"
    path.write_text(
        json.dumps([{"type": "system", "subtype": "init"}, message]), encoding="utf-8"
    )
    return str(path)


@pytest.mark.parametrize(
    "said",
    [
        "OAuth token has expired. Please run /login",
        "You have reached your weekly limit",
    ],
)
def test_each_refusal_is_reported_in_its_own_words(tmp_path: Path, said: str):
    assert said in outcome.describe(_execution_file(tmp_path, result=said))


def test_action_that_never_started_is_not_called_an_auth_failure(tmp_path: Path):
    for missing in ("", None, str(tmp_path / "absent.json")):
        reason = outcome.describe(missing)
        assert "before Claude started" in reason
        assert "token" not in reason and "quota" not in reason


def test_text_of_a_run_that_cost_something_stays_out_of_the_public_log(tmp_path: Path):
    for cost in (0.12, None):
        reason = outcome.describe(
            _execution_file(tmp_path, result="line 40 of the diff", total_cost_usd=cost)
        )
        assert "line 40" not in reason
        assert "withheld" in reason


def test_reason_cannot_forge_a_workflow_command_or_leak_a_credential(tmp_path: Path):
    reason = outcome.describe(
        _execution_file(
            tmp_path,
            result="denied\n::error::forged sk-ant-oat01-AAAAAAAAAAAAAAAA 100%",
        )
    )
    assert "\n" not in reason and "::" not in reason
    assert "sk-ant" not in reason and "[redacted]" in reason
    assert "100%25" in reason


@pytest.mark.parametrize("content", ["not json", "{}", "[]", "[1, null]"])
def test_unreadable_execution_file_still_reports(tmp_path: Path, content: str):
    path = tmp_path / "broken.json"
    path.write_text(content, encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--execution-file", str(path)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.startswith("::warning ")
    assert "nothing was reviewed" in proc.stdout


def test_workflow_hands_the_execution_file_to_the_note():
    steps = gw.load_unique(WORKFLOW.read_text(encoding="utf-8"))["jobs"][
        "claude-review"
    ]["steps"]
    review = next(s for s in steps if s.get("id") == "claude-review")
    note = next(s for s in steps if "claude_review_outcome.py" in s.get("run", ""))
    assert "claude-code-action" in review["uses"]
    assert steps.index(note) > steps.index(review)
    assert note["if"] == "steps.claude-review.outcome == 'failure'"
    assert (
        note["env"]["EXECUTION_FILE"]
        == "${{ steps.claude-review.outputs.execution_file }}"
    )
