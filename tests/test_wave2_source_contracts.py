"""Wave 2 source contracts: live register_result, quoted PoseBusters cache path."""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATASET_RUNNER = ROOT / "LIB" / "DatasetRunner.cpp"


def _fetch_posebusters_body(text: str) -> str:
    start = text.find("DatasetRunner::fetch_posebusters")
    end = text.find("DatasetRunner::fetch_bindingdb_itc")
    assert start != -1 and end != -1 and end > start
    return text[start:end]


def test_register_result_uses_only_published_ensemble_evidence():
    """A zero observed log partition is valid. A CF-derived substitute is not."""
    text = DATASET_RUNNER.read_text(encoding="utf-8")
    live = re.sub(r"/\*.*?\*/|//[^\n]*", "", text, flags=re.S)
    calls = list(re.finditer(r"\b(\w+)->second->register_result\((\w+)\);", live))
    assert len(calls) == 1, "one post-publication registration path is required"
    call = calls[0]
    server, session = call.groups()
    drain = live.rindex("io_pipeline.stop();", 0, call.start())
    before = live[drain:call.start()]
    assert f"{server} = target_servers_.find(entries[i].receptor_path)" in before
    assert "result.evidence_write_failed" in before
    assert "!result.docking_completed" in before
    assert "!result.has_ensemble_log_Z" in before
    assert f"{session}.log_Z = result.ensemble_log_Z;" in before
    assert f"{session}.conc_M = entries[i].conc_M;" in before
    assert "predicted_dG" not in before


def test_fetch_posebusters_quotes_cache_path_for_execve():
    body = _fetch_posebusters_body(DATASET_RUNNER.read_text(encoding="utf-8"))
    assert "shell_quote(repo_dir)" in body
    assert "+ repo_dir +" not in body
