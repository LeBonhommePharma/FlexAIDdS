#!/usr/bin/env python3
"""Wave 4: receipt-gated blind Astex-85 protocol (no 85-target dock)."""

from __future__ import annotations

import csv
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "blind_astex85_receipt_protocol.py"
REPRO = ROOT / "scripts" / "reproduce_astex85.sh"
PIN = "9dc93717dfed0698006d88dd6a9627bc"


def _load():
    spec = importlib.util.spec_from_file_location("blind_astex85_receipt_protocol", SCRIPT)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _run(args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        cwd=str(ROOT),
    )


def test_help_and_validate_defaults():
    help_p = _run(["--help"])
    assert help_p.returncode == 0
    assert "blind" in help_p.stdout.lower()
    val = _run(["validate-defaults"])
    assert val.returncode == 0
    assert "seed_elitism=0" in val.stdout
    assert PIN in val.stdout
    assert "%" not in val.stdout


def test_default_receipt_is_blind_not_oracle():
    mod = _load()
    rec = mod.default_blind_receipt(git_commit="abc", binary_path="/bin/FlexAIDdS")
    assert rec["n_targets"] == 85
    assert rec["native_pose_seeded"] == 0
    assert rec["seed_echo"] == 0
    assert rec["seed_elitism"] == 0
    assert rec["native_seed_frac"] == 0
    assert rec["matrix_md5"] == PIN
    assert mod.validate_blind_receipt(rec) == []
    try:
        mod.refuse_oracle_defaults("1", "0.90")
        raise AssertionError("oracle defaults must be refused")
    except mod.ProtocolError:
        pass


def test_claim_refuses_without_receipt(tmp_path: Path):
    proc = _run(["claim", "--dir", str(tmp_path)])
    assert proc.returncode != 0
    combined = proc.stdout + proc.stderr
    assert "REFUSE" in combined
    assert "11.8%" not in combined
    assert "24.1%" not in combined
    assert "48.8%" not in combined


def test_claim_refuses_percent_without_csv(tmp_path: Path):
    proc = _run(
        [
            "emit",
            "--out",
            str(tmp_path),
            "--dry-run",
            "--git-commit",
            "deadbeef",
            "--binary-path",
            "/bin/FlexAIDdS",
        ]
    )
    assert proc.returncode == 0
    assert (tmp_path / "LAUNCH_RECEIPT.json").is_file()
    assert not (tmp_path / "RUN_RECEIPT.json").exists()
    assert "not launching an 85-target dock" in proc.stdout
    claim = _run(["claim", "--dir", str(tmp_path)])
    assert claim.returncode != 0
    combined = claim.stdout + claim.stderr
    assert "11.8%" not in combined
    assert "24.1%" not in combined
    assert "48.8%" not in combined
    assert "Not printing a success %" in combined


def _fixture(directory: Path):
    mod = _load()
    codes, _ = mod.load_target_manifest()
    receipt = mod.emit_receipt(directory, git_commit="deadbeef", binary_sha256="a" * 64)
    engine = {
        "schema_version": 2, "mode": "defined-cleft-redock", "dataset": "astex_crossdock_85",
        "matrix_md5": PIN, "git_commit": "deadbeef", "binary_sha256": "a" * 64,
        "seed_elitism": 0, "executed_codes": codes, "executed_codes_count": len(codes),
    }
    rows = [{
        "pdb_id": code, "rmsd_hungarian": "1.0" if i < 10 else "5.0",
        "native_pose_seeded": "0", "seed_echo": "0", "docking_completed": "1",
        "docking_exit_code": "0", "protocol_claim_eligible": "1",
        "evidence_write_failed": "0", "matrix_md5": PIN,
    } for i, code in enumerate(codes)]
    return receipt, engine, rows


def _write_rows(directory: Path, rows):
    with (directory / "result.csv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def test_claim_prints_s1_only_with_receipt_and_csv(tmp_path: Path):
    _, engine, rows = _fixture(tmp_path)
    _write_rows(tmp_path, rows)
    assert _run(["claim", "--dir", str(tmp_path)]).returncode != 0
    (tmp_path / "RUN_RECEIPT.json").write_text(json.dumps(engine))
    claim = _run(["claim", "--dir", str(tmp_path)])
    assert claim.returncode == 0, claim.stderr
    assert "Diagnostic S1" in claim.stdout
    assert "10/85" in claim.stdout
    assert "11.8%" in claim.stdout


def test_legacy_receipt_remains_readable_but_cannot_be_relabelled(tmp_path: Path):
    launch, _, rows = _fixture(tmp_path)
    old = tmp_path / "RUN_RECEIPT.json"
    launch.rename(old)
    original = old.read_bytes()
    _write_rows(tmp_path, [{"pdb_id": r["pdb_id"], "rmsd_hungarian": r["rmsd_hungarian"]}
                          for r in rows])
    assert _run(["claim", "--dir", str(tmp_path)]).returncode == 0
    assert _run(["emit", "--out", str(tmp_path), "--dry-run"]).returncode != 0
    assert old.read_bytes() == original and not launch.exists()
    old.rename(tmp_path / "provenance.json")
    assert _run(["claim", "--dir", str(tmp_path)]).returncode != 0


@pytest.mark.parametrize("key,value", [
    ("mode", "oracle-ceiling"), ("git_commit", "abcd"), ("seed_elitism", 1),
    ("matrix_md5", "0"*32), ("binary_sha256", "b"*64),
    ("executed_codes", ["1G9V"]*85), ("executed_codes_count", 84),
])
def test_mismatched_runner_is_refused(tmp_path, key, value):
    _, engine, rows = _fixture(tmp_path)
    _write_rows(tmp_path, rows)
    engine[key] = value
    (tmp_path / "RUN_RECEIPT.json").write_text(json.dumps(engine))
    code, msg = _load().claim_from_dir(tmp_path)
    assert code != 0 and "REFUSE" in msg and "11.8%" not in msg


@pytest.mark.parametrize("key,value", [
    ("pdb_id", "1G9V"), ("seed_echo", "1"), ("native_pose_seeded", "1"),
    ("protocol_claim_eligible", "0"), ("matrix_md5", "b"*32), ("docking_completed", ""),
    ("docking_exit_code", "3"), ("evidence_write_failed", "1"),
])
def test_bad_rows_are_refused(tmp_path, key, value):
    _, engine, rows = _fixture(tmp_path)
    (tmp_path / "RUN_RECEIPT.json").write_text(json.dumps(engine))
    rows[-1][key] = value
    _write_rows(tmp_path, rows)
    code, msg = _load().claim_from_dir(tmp_path)
    assert code != 0 and "REFUSE" in msg and "11.8%" not in msg


def test_sentinel_and_nonfinite_are_never_hits(tmp_path):
    _, engine, rows = _fixture(tmp_path)
    (tmp_path / "RUN_RECEIPT.json").write_text(json.dumps(engine))
    for row, sentinel in zip(rows, ("-1", "-inf", "nan", "bad", "")):
        row["rmsd_hungarian"] = sentinel
    _write_rows(tmp_path, rows)
    code, msg = _load().claim_from_dir(tmp_path)
    assert code == 0 and "5/85" in msg


@pytest.mark.parametrize("key,value", [("dry_run", True), ("seed_elitism", 0.1),
                                       ("native_seed_frac", "0.2"), ("seed_echo", -1)])
def test_no_dry_or_seeded_launch_authorizes_a_blind_report(tmp_path, key, value):
    launch, engine, rows = _fixture(tmp_path)
    (tmp_path / "RUN_RECEIPT.json").write_text(json.dumps(engine))
    _write_rows(tmp_path, rows)
    rec = json.loads(launch.read_text())
    rec[key] = value
    launch.write_text(json.dumps(rec))
    assert _load().claim_from_dir(tmp_path)[0] != 0


def test_oracle_emit_is_not_claimable(tmp_path: Path):
    emit = _run(
        [
            "emit",
            "--out",
            str(tmp_path),
            "--oracle-ceiling",
            "--git-commit",
            "deadbeef",
            "--binary-path",
            "/bin/FlexAIDdS",
        ]
    )
    assert emit.returncode == 0
    assert "ORACLE CEILING" in emit.stderr
    rec = json.loads((tmp_path / "LAUNCH_RECEIPT.json").read_text(encoding="utf-8"))
    assert rec["seed_elitism"] == 1
    claim = _run(["claim", "--dir", str(tmp_path)])
    assert claim.returncode != 0
    combined = claim.stdout + claim.stderr
    assert "11.8%" not in combined
    assert "24.1%" not in combined
    assert "48.8%" not in combined


def test_reproduce_script_has_dry_run_and_stays_blind():
    text = REPRO.read_text(encoding="utf-8")
    assert "--dry-run" in text
    assert "SEED_ELITISM=0" in text
    assert "blind_astex85_receipt_protocol.py" in text
    assert "\nSEED_ELITISM=0\n" in text
    assert "\nSEED_ELITISM=1\n" not in text

def _sandbox(tmp_path: Path):
    # No host receipts, campaign queue, credentials, iCloud or live engine.
    return {
        "PATH": os.environ["PATH"], "HOME": str(tmp_path), "PYTHONDONTWRITEBYTECODE": "1",
        "TMPDIR": str(tmp_path), "FLEXAIDDS_LOCAL_ROOT": str(tmp_path / "local"),
        "FLEXAIDDS_ICLOUD": str(tmp_path / "mirror"),
        "FLEXAIDDS_QUEUE_ROOT": str(tmp_path / "queue"),
        "C0_CLAIM_LOCAL_OUT": str(tmp_path / "test campaign"),
        "C0_CLAIM_ICLOUD_OUT": str(tmp_path / "mirror" / "test campaign"),
        "FLEXAIDDS_DRYRUN_OUT": str(tmp_path / "dry run"),
    }


def test_reproducer_dry_run_cannot_create_runner_identity(tmp_path):
    env = _sandbox(tmp_path)
    out = Path(env["FLEXAIDDS_DRYRUN_OUT"])
    args = ["bash", str(REPRO), "--dry-run"]
    dry = subprocess.run(args, cwd=tmp_path, env=env, capture_output=True, text=True)
    assert dry.returncode == 0, dry.stderr
    launch = out / "LAUNCH_RECEIPT.json"
    first = launch.read_bytes()
    assert json.loads(first)["dry_run"] is True
    assert not (out / "RUN_RECEIPT.json").exists() and not (out / "provenance.json").exists()
    conflict = subprocess.run([*args, "--oracle-ceiling"], cwd=tmp_path, env=env,
                              capture_output=True, text=True)
    assert conflict.returncode != 0 and launch.read_bytes() == first


def test_c0_preflight_preserves_engine_identity_and_rejects_changes(tmp_path):
    env = _sandbox(tmp_path)
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    for name in ("claim_local_staging_paths.sh", "ensure_local_first_layout.sh",
                 "blind_astex85_receipt_protocol.py", "aggregate_claim_metrics.py", "icloud_safe_io.py"):
        shutil.copyfile(ROOT / "scripts" / name, scripts / name)
    # Run only preflight, with a synthetic coordinator. The copied script ends
    # before nohup, caffeinate, scheduler, background sync or worker execution.
    source = (ROOT / "scripts/run_C0_claim_clean.sh").read_text()
    stop = source.index("nohup caffeinate")
    c0 = scripts / "run_C0_claim_clean.sh"
    c0.write_text(source[:stop] + "exit 0\n")
    (scripts / "benchmark_coord.py").write_text("""
import json, shutil, sys
from pathlib import Path
if sys.argv[1] == "release":
    assert sys.argv[2:] == ["--token", "synthetic"]
    Path("released").touch()
else:
    assert sys.argv[1] == "preflight" and "" not in sys.argv
    out = Path(sys.argv[sys.argv.index("--out")+1])
    stamp = out / "bin/FlexAIDdS.stamped"
    if "--no-stamp" not in sys.argv:
        assert not stamp.exists()
        stamp.parent.mkdir()
        shutil.copy2(sys.argv[sys.argv.index("--binary")+1], stamp)
    print(json.dumps({"stamped_binary": str(stamp), "lock_token": "synthetic"}))
""")
    for name in ("C0_CLAIM_BINARY", "C0_CLAIM_RUNNER", "C0_CLAIM_MANIFEST"):
        fake = tmp_path / name
        fake.write_text("#!/bin/sh\nexit 27\n")
        fake.chmod(0o700)
        env[name] = str(fake)
    env["C0_CLAIM_DATA_DIR"] = str(tmp_path)
    (tmp_path / "MC_st0r5.2_6.dat").write_text("synthetic matrix")

    def preflight(*args):
        return subprocess.run(["bash", str(c0), *args], cwd=tmp_path, env=env,
                              text=True, capture_output=True, timeout=15)

    out = Path(env["C0_CLAIM_LOCAL_OUT"])
    launch = out / "LAUNCH_RECEIPT.json"
    run = out / "RUN_RECEIPT.json"
    prov = out / "provenance.json"
    dry = preflight("--dry-run")
    assert dry.returncode == 0 and not launch.exists(), dry.stderr
    fresh = preflight()
    assert fresh.returncode == 0, fresh.stderr
    assert launch.exists() and not run.exists() and not prov.exists()
    assert json.loads(launch.read_text())["run_id"] == "C0_full85_claim_g2000_popmod_20260715"
    run.write_text("synthetic runner receipt")
    prov.write_text("synthetic runner provenance")
    files = (run, prov, launch, out / "bin/FlexAIDdS.stamped")

    def snapshot():
        return [(file.read_bytes(), file.stat().st_mtime_ns) for file in files]

    first = snapshot()
    resume = preflight()
    assert resume.returncode == 0, resume.stderr
    assert snapshot() == first
    Path(env["C0_CLAIM_BINARY"]).write_text("changed engine")
    assert preflight().returncode == 94
    assert snapshot() == first and (tmp_path / "released").exists()


def test_thin_sync_dry_run_includes_both_receipts_without_copying(tmp_path):
    env = _sandbox(tmp_path)
    out = Path(env["C0_CLAIM_LOCAL_OUT"])
    (out / "1G9V").mkdir(parents=True)
    expected = ["RUN_RECEIPT.json", "provenance.json", "LAUNCH_RECEIPT.json",
                "launch_provenance.json", "executed_codes.txt", "observation_manifest.txt",
                "1G9V/result.csv", "1G9V/attempts.csv", "1G9V/completed.sha256"]
    for name in [*expected, "1G9V/candidate.pdb", "1G9V/dock.log"]:
        (out / name).touch()
    sync = subprocess.run(["bash", str(ROOT / "scripts/sync_claim_local_to_icloud.sh"), "--dry-run"],
                          env=env, cwd=tmp_path, capture_output=True, text=True, timeout=15)
    assert sync.returncode == 0, sync.stderr
    assert all(str(out / name) in sync.stdout for name in expected)
    assert "candidate.pdb" not in sync.stdout and "dock.log" not in sync.stdout
    assert not Path(env["FLEXAIDDS_ICLOUD"]).exists()
