#!/usr/bin/env python3
"""Say why the Claude reviewer did not review, instead of guessing.

``claude-code-review.yml`` runs the reviewer with ``continue-on-error``, so its
job is green whether or not a review happened. The step that was meant to flag
an outage printed one fixed sentence for every failure ("auth/quota"), and the
action hides its own output, so the log never said which it was. No run on this
repository reviewed a diff between 2026-08-17 and 2026-12-30.

There are two distinct failures and they need different people to act:

* the action refuses to start (for example a Dependabot pull request, which is
  not on ``allowed_bots``): no execution file is written;
* Claude starts and the API turns it away (expired or revoked token, usage
  limit): the execution file holds a ``result`` message with ``is_error`` and a
  sentence naming the reason.

The sentence is printed only when the run cost nothing. A run that cost
something has read the pull request, and this repository's logs are public, so
its text stays in the runner.

Usage:
  python3 scripts/ci/claude_review_outcome.py --execution-file PATH

Always exits 0: this reports on the reviewer, it is not a merge gate.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

MAX_REASON = 300

# GitHub masks registered secrets in logs. This covers a credential that is
# echoed in a form GitHub does not know about.
_CREDENTIAL = re.compile(r"\b(?:sk-ant|ghp|gho|ghs|ghu|github_pat)[-_][A-Za-z0-9_\-]{8,}")


def _clean(text: str) -> str:
    """One log line: no newlines, no workflow commands, no credentials."""
    flat = " ".join(str(text).split())
    flat = _CREDENTIAL.sub("[redacted]", flat)
    flat = flat.replace("%", "%25").replace("::", ": :")
    return flat if len(flat) <= MAX_REASON else flat[: MAX_REASON - 1] + "…"


def describe(execution_file: str | None) -> str:
    """The reason no review was produced, as one sentence."""
    if not execution_file or not Path(execution_file).is_file():
        return (
            "the action stopped before Claude started; its own error is in the "
            "step above"
        )
    try:
        messages = json.loads(Path(execution_file).read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return f"the execution file could not be read ({type(exc).__name__})"

    results = [
        m
        for m in (messages if isinstance(messages, list) else [])
        if isinstance(m, dict) and m.get("type") == "result"
    ]
    if not results:
        return "Claude started but returned no result message"

    last = results[-1]
    if not last.get("is_error"):
        return "Claude returned a result, but the step failed after it"

    # Missing cost is unknown cost, so it is treated as non-zero.
    if last.get("total_cost_usd") != 0:
        return (
            "Claude stopped partway through the review "
            f"(subtype {_clean(last.get('subtype', 'unknown'))}); its text is "
            "withheld because this log is public"
        )

    said = last.get("result") or "; ".join(map(str, last.get("errors") or []))
    if not said:
        return "Claude was turned away before reading the diff, with no reason given"
    return f"Claude was turned away before reading the diff: {_clean(said)}"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--execution-file", default="")
    args = parser.parse_args(argv)
    print(
        "::warning title=No Claude review on this pull request::"
        f"This check is green but nothing was reviewed. Reason: {describe(args.execution_file)}."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
