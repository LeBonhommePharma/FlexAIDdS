#!/usr/bin/env python3
"""Receipt-gated blind Astex-85 republish protocol (Wave 4).

The launcher owns LAUNCH_RECEIPT.json. Only the runner writes RUN_RECEIPT.json.
The rank-0 diagnostic requires both records and a matching frozen roster.
Legacy blind receipts are still readable.

Pins (METHODOLOGY.md §0 / §3; Wave 4 handoff):
  - N = 85
  - native_pose_seeded = 0
  - seed_echo = 0
  - matrix MD5 = 9dc93717dfed0698006d88dd6a9627bc (MC_st0r5.2_6.dat; 9dc9)
  - default SEED_ELITISM = 0, NATIVE_SEED_FRAC = 0
  - diagnostic only = rank-0 in-place RMSD <= 2.0 Å

Do not launch docking from this script. Use --dry-run / emit / claim only.

Copyright 2026 Le Bonhomme Pharma. Licensed under Apache-2.0.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Optional

try:
    from scripts.aggregate_claim_metrics import load_rows_from_csv, load_target_manifest
    from scripts.icloud_safe_io import safe_read_bytes
except ModuleNotFoundError:  # Direct invocation from the scripts directory
    from aggregate_claim_metrics import load_rows_from_csv, load_target_manifest
    from icloud_safe_io import safe_read_bytes

N_TARGETS = 85
MATRIX_MD5_PIN = "9dc93717dfed0698006d88dd6a9627bc"
MATRIX_NAME = "MC_st0r5.2_6.dat"
CLAIM_CUTOFF_A = 2.0
SCHEMA_VERSION = 1

# Tokens that must never appear as a published docking-power default.
ORACLE_SEED_ELITISM = "1"
ORACLE_NATIVE_SEED_FRAC = "0.90"


class ProtocolError(RuntimeError):
    pass


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def default_blind_receipt(**overrides: Any) -> dict[str, Any]:
    rec: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "protocol": "blind_astex85_receipt",
        "methodology": "METHODOLOGY.md §0 / §3",
        "dataset": "astex_diverse",
        "n_targets": N_TARGETS,
        "native_pose_seeded": 0,
        "seed_echo": 0,
        "seed_elitism": 0,
        "native_seed_frac": 0,
        "matrix_name": MATRIX_NAME,
        "matrix_md5": MATRIX_MD5_PIN,
        "arm": "blind",
        "claim_validity": "blind",
        "rmsd_instrument": "rank-0 in-place RMSD <= 2.0 Å",
        "dry_run": False,
        "started_utc": utc_now(),
        "git_commit": "",
        "binary_sha256": "",
        "binary_path": "",
    }
    rec.update(overrides)
    rec["inert_note"] = (
        "Launch metadata alone is insufficient for the rank-0 diagnostic. "
        "A matching runner receipt and the frozen target roster are required."
    )
    return rec


def _read_object(path: Path) -> dict[str, Any]:
    raw = safe_read_bytes(path)
    if raw is None:
        raise OSError(f"missing or unreadable {path.name}")
    record = json.loads(raw)
    if not isinstance(record, dict):
        raise ProtocolError(f"{path.name} must contain a JSON object")
    return record


def publish_launch(path: Path, record: Mapping[str, Any]) -> bool:
    """Publish complete launch metadata once. A compatible retry retains the original."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.name == "LAUNCH_RECEIPT.json" and not path.exists():
        if any((path.parent / name).exists() for name in ("RUN_RECEIPT.json", "provenance.json")):
            raise ProtocolError("Existing run has no launch receipt. Use a fresh output directory.")
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False, mode="w", encoding="utf-8") as tmp:
        tmp_path = Path(tmp.name)
        try:
            json.dump(record, tmp, indent=2, allow_nan=False)
            tmp.write("\n")
            tmp.flush()
            os.fsync(tmp.fileno())
            try:
                os.link(tmp_path, path)
            except FileExistsError:
                if path.is_symlink():
                    raise ProtocolError(f"refusing symlink {path}")
                original = _read_object(path)
                current = dict(record)
                for data in (original, current):
                    data.pop("started_utc", None)
                if original != current:
                    raise ProtocolError(f"conflicting launch metadata in {path}. Use a fresh output directory.")
                return False
            return True
        finally:
            tmp_path.unlink()


def _is_zero(value: Any) -> bool:
    return str(value).strip() in {"0", "0.0"}


def validate_blind_receipt(
    data: Mapping[str, Any],
    *,
    allow_oracle: bool = False,
) -> list[str]:
    # --allow-oracle is retained for old invocations. No oracle may pass a blind gate.
    errs: list[str] = []
    if data.get("protocol") != "blind_astex85_receipt" or data.get("dataset") != "astex_diverse":
        errs.append("wrong_protocol_or_dataset")
    if data.get("dry_run") is not False:
        errs.append("dry_run_or_missing_status")
    if data.get("arm") != "blind" or data.get("claim_validity") != "blind":
        errs.append("non_blind_arm")
    if data.get("n_targets") != N_TARGETS:
        errs.append(f"n_targets_not_85:got={data.get('n_targets')}")
    if not _is_zero(data.get("native_pose_seeded")):
        errs.append("native_pose_seeded_not_0")
    if not _is_zero(data.get("seed_echo")):
        errs.append("seed_echo_not_0")
    md = str(data.get("matrix_md5", "")).strip().lower()
    if md != MATRIX_MD5_PIN:
        errs.append(f"matrix_md5_not_pin:got={md or 'empty'}")
    if not _is_zero(data.get("seed_elitism")) or not _is_zero(data.get("native_seed_frac")):
        errs.append("nonzero_or_missing_seed_controls")
    if str(data.get("git_commit") or "").strip().lower() in {"", "unknown"}:
        errs.append("missing_or_empty:git_commit")
    binary_path = str(data.get("binary_path") or "").strip()
    if not data.get("binary_sha256") and binary_path in {"", "unspecified", "unspecified-dry-run"}:
        errs.append("missing_or_empty:binary_sha256_or_binary_path")
    return errs


def load_receipt(path: Path) -> dict[str, Any]:
    if path.is_file():
        return _read_object(path)
    run = _read_object(path / "RUN_RECEIPT.json")
    launch_path = path / "LAUNCH_RECEIPT.json"
    if run.get("protocol") == "blind_astex85_receipt" and not launch_path.exists():
        return run  # Legacy single-file metadata. Never use provenance.json alone.
    launch = _read_object(launch_path)
    if (run.get("schema_version") != 2 or run.get("mode") != "defined-cleft-redock"
            or run.get("dataset") != "astex_crossdock_85" or not _is_zero(run.get("seed_elitism"))):
        raise ProtocolError("incompatible runner protocol")
    if not re.fullmatch(r"[0-9a-f]{64}", str(run.get("binary_sha256", ""))):
        raise ProtocolError("missing runner binary SHA256")
    for key in ("git_commit", "binary_sha256", "matrix_md5"):
        if run.get(key) != launch.get(key):
            raise ProtocolError(f"launch/runner mismatch for {key}")
    codes = run.get("executed_codes")
    if (not isinstance(codes, list) or not all(isinstance(code, str) for code in codes)
            or run.get("executed_codes_count") != N_TARGETS or sorted(codes) != load_target_manifest()[0]):
        raise ProtocolError("runner target roster mismatch")
    return launch


def find_results_csv(campaign_dir: Path) -> Optional[Path]:
    for name in (
        "astex_crossdock_85_results.csv",
        "result.csv",
        "astex_crossdock_85_summary.csv",
    ):
        cand = campaign_dir / name
        if cand.is_file():
            return cand
    return None


def pick_rank0_rmsd(row: Mapping[str, str]) -> tuple[float, str]:
    for key in ("rmsd_hungarian", "rmsd_top1", "rmsd_to_crystal"):
        raw = (row.get(key) or "").strip()
        if raw:
            try:
                value = float(raw)
            except ValueError:
                continue
            if math.isfinite(value) and value >= 0.0:
                return value, key
    return 9999.0, "missing"


def s1_from_csv(csv_path: Path, *, require_runtime: bool = False) -> dict[str, Any]:
    rows = load_rows_from_csv(csv_path)
    codes = sorted((r.get("pdb_id") or r.get("pdb") or r.get("target") or "").strip().upper()
                   for r in rows)
    if len(codes) != N_TARGETS or codes != load_target_manifest()[0]:
        raise ProtocolError("CSV must contain exactly one row per frozen Astex-85 target")
    expected = {
        "native_pose_seeded": "0", "seed_echo": "0", "protocol_claim_eligible": "1",
        "docking_completed": "1", "docking_exit_code": "0", "evidence_write_failed": "0",
        "matrix_md5": MATRIX_MD5_PIN,
    }
    for row in rows:
        for key, value in expected.items():
            if (require_runtime or key in row) and row.get(key) != value:
                raise ProtocolError(f"missing or contradictory row evidence for {key}")
    picked = [pick_rank0_rmsd(r) for r in rows]
    n_ok = sum(1 for value, name in picked if name != "missing" and value <= CLAIM_CUTOFF_A)
    return {
        "n_rows": len(rows),
        "n_ok": n_ok,
        "n_denominator": N_TARGETS,
        "s1_percent": 100.0 * n_ok / N_TARGETS,
        "instrument": ",".join(sorted({name for _, name in picked})),
    }


def emit_receipt(out_dir: Path, **overrides: Any) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    rec = default_blind_receipt(**overrides)
    path = out_dir / "LAUNCH_RECEIPT.json"
    publish_launch(path, rec)
    return path


def format_s1_line(stats: Mapping[str, Any]) -> str:
    return (
        f"Diagnostic S1 (rank-0 in-place RMSD <= {CLAIM_CUTOFF_A:.1f} Å) = "
        f"{stats['n_ok']}/{stats['n_denominator']} "
        f"({stats['s1_percent']:.1f}%)  instrument={stats['instrument']}"
    )


def claim_from_dir(
    campaign_dir: Path,
    *,
    allow_oracle: bool = False,
) -> tuple[int, str]:
    """Return (exit_code, message). Never prints a % when refusing."""
    try:
        receipt = load_receipt(campaign_dir)
    except (OSError, ValueError, ProtocolError) as exc:
        return 1, f"REFUSE: missing or invalid RUN_RECEIPT ({exc}). Not printing a success %."

    errs = validate_blind_receipt(receipt, allow_oracle=allow_oracle)
    if errs:
        return 1, "REFUSE: receipt failed blind Astex-85 gates: " + ", ".join(errs)

    csv_path = find_results_csv(campaign_dir)
    if csv_path is None:
        return 2, (
            "Receipt OK for a blind Astex-85 protocol, but no result.csv. "
            "Not printing a success %."
        )
    try:
        stats = s1_from_csv(csv_path, require_runtime=(campaign_dir / "LAUNCH_RECEIPT.json").exists())
    except (OSError, ValueError, csv.Error, ProtocolError) as exc:
        return 1, f"REFUSE: invalid campaign rows ({exc})"
    return 0, format_s1_line(stats)


def refuse_oracle_defaults(seed_elitism: Any, native_seed_frac: Any) -> None:
    if str(seed_elitism).strip() == ORACLE_SEED_ELITISM and str(native_seed_frac).strip() == ORACLE_NATIVE_SEED_FRAC:
        raise ProtocolError(
            "REFUSE: SEED_ELITISM=1 / NATIVE_SEED_FRAC=0.90 is the oracle ceiling, "
            "not the blind default. Pass --oracle-ceiling explicitly; do not cite as S1."
        )


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    emit = sub.add_parser("emit", help="Write LAUNCH_RECEIPT.json (no docking)")
    emit.add_argument("--out", type=Path, required=True)
    emit.add_argument("--git-commit", default="unknown")
    emit.add_argument("--binary-path", default="unspecified")
    emit.add_argument("--binary-sha256", default="")
    emit.add_argument("--dry-run", action="store_true")
    emit.add_argument("--oracle-ceiling", action="store_true")

    claim = sub.add_parser("claim", help="Print S1 only if receipt+CSV pass")
    claim.add_argument("--dir", type=Path, required=True)
    claim.add_argument("--allow-oracle", action="store_true")

    sub.add_parser("validate-defaults", help="Assert the blind default is not oracle")
    return ap


def main(argv: Optional[list[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    if args.cmd == "validate-defaults":
        rec = default_blind_receipt()
        refuse_oracle_defaults(rec["seed_elitism"], rec["native_seed_frac"])
        errs = validate_blind_receipt(
            {**rec, "git_commit": "deadbeef", "binary_path": "/bin/FlexAIDdS"}
        )
        if errs:
            print("REFUSE: " + ", ".join(errs), file=sys.stderr)
            return 1
        print(
            "OK: blind default n=85 seed_elitism=0 native_seed_frac=0 "
            f"native_pose_seeded=0 seed_echo=0 matrix_md5={MATRIX_MD5_PIN}"
        )
        return 0

    if args.cmd == "emit":
        overrides: dict[str, Any] = {
            "git_commit": args.git_commit,
            "binary_path": args.binary_path,
            "binary_sha256": args.binary_sha256,
            "dry_run": bool(args.dry_run),
        }
        if args.oracle_ceiling:
            overrides.update(
                {
                    "seed_elitism": 1,
                    "native_seed_frac": 0.90,
                    "arm": "oracle_ceiling",
                    "claim_validity": "oracle_ceiling_not_docking_power",
                    "native_pose_seeded": 1,
                }
            )
            print("ORACLE CEILING — not docking power", file=sys.stderr)
        else:
            refuse_oracle_defaults(0, 0)
        try:
            path = emit_receipt(args.out.expanduser(), **overrides)
        except (OSError, ValueError, ProtocolError) as exc:
            print(f"REFUSE: {exc}", file=sys.stderr)
            return 1
        print(f"launch receipt: {path}")
        if args.dry_run:
            print("dry-run: receipt only; not launching an 85-target dock")
        return 0

    if args.cmd == "claim":
        code, msg = claim_from_dir(args.dir.expanduser(), allow_oracle=args.allow_oracle)
        stream = sys.stdout if code == 0 else sys.stderr
        print(msg, file=stream)
        return 0 if code == 0 else 1

    return 2


if __name__ == "__main__":
    raise SystemExit(main())
