# SPDX-License-Identifier: Apache-2.0
"""Validate the donor, receptor and structural state of every Astex v2 pair."""

from __future__ import annotations

import csv
import hashlib
import io
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .engine_protocol import ProtocolError


V2_SLUG = "astex_nonnative_v2"


@dataclass(frozen=True)
class PairRoster:
    path: Path
    sha256: str
    rejected_path: Optional[Path]
    rejected_sha256: str
    expected_pairs: Optional[int]
    expected_states: dict[str, int]

    @classmethod
    def from_manifest(cls, raw: dict, manifest: Path) -> "PairRoster":
        def resolve(key: str) -> Optional[Path]:
            if not raw.get(key):
                return None
            relative = Path(raw[key])
            # Shipped YAML paths are repo-relative. An external manifest may
            # instead keep its own CSV beside it.
            base = manifest.resolve().parent
            if relative.parts[:1] == ("benchmarks",) and base.parent.name == "benchmarks":
                base = base.parent.parent
            return (base / relative).resolve()

        path = resolve("roster_csv")
        if path is None:
            raise ProtocolError(f"{V2_SLUG} requires a pinned roster_csv")
        verification = raw.get("verification") or {}
        return cls(path, str(raw.get("roster_csv_sha256", "")), resolve("rejected_csv"),
                   str(raw.get("rejected_csv_sha256", "")), verification.get("pairs_accepted"),
                   verification.get("receptor_state_counts") or {})

    @staticmethod
    def _verified_bytes(path: Path, expected: str) -> bytes:
        if not re.fullmatch(r"[0-9a-fA-F]{64}", expected):
            raise ProtocolError(f"{V2_SLUG} missing or invalid SHA-256 for {path}")
        try:
            data = path.read_bytes()
        except OSError as exc:
            raise ProtocolError(f"{V2_SLUG} cannot read pinned roster {path}: {exc}") from exc
        digest = hashlib.sha256(data).hexdigest()
        if digest != expected.lower():
            raise ProtocolError(f"{V2_SLUG} SHA-256 mismatch for {path}: expected {expected}, got {digest}")
        return data

    def work_items(
        self, donors: list[str], selected: list[str], states: list[str],
    ) -> list[tuple[str, str]]:
        # Hash and parse the exact same bytes, including original line endings.
        data = self._verified_bytes(self.path, self.sha256)
        if self.rejected_path:
            self._verified_bytes(self.rejected_path, self.rejected_sha256)
        elif self.rejected_sha256:
            raise ProtocolError(f"{V2_SLUG} missing rejected_csv")
        reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""))
        columns = reader.fieldnames or []
        required = {"ligand_pdb", "target_pdb", "receptor_state"}
        if len(columns) != len(set(columns)) or not required.issubset(columns):
            raise ProtocolError(f"{V2_SLUG} invalid pair roster columns")
        selected_donors = {name.upper() for name in selected}
        seen_donors, pairs = set(), set()
        counts = Counter()
        items = []
        for row in reader:
            donor = (row["ligand_pdb"] or "").strip().upper()
            receptor = (row["target_pdb"] or "").strip().upper()
            state = (row["receptor_state"] or "").strip()
            if (None in row or not re.fullmatch(r"[0-9][A-Z0-9]{3}", donor)
                    or not re.fullmatch(r"[0-9][A-Z0-9]{3}", receptor)
                    or donor == receptor or state not in ("apo", "non-apo")):
                raise ProtocolError(f"{V2_SLUG} invalid donor, receptor or state at row {reader.line_num}")
            pair = f"{donor}_{receptor}"
            if pair in pairs:
                raise ProtocolError(f"{V2_SLUG} duplicate cross-dock pair {pair}")
            pairs.add(pair)
            seen_donors.add(donor)
            counts[state] += 1
            if donor in selected_donors and state in states:
                items.append((pair, state))
        if not pairs or seen_donors != {name.upper() for name in donors} or len(donors) != len(seen_donors):
            raise ProtocolError(f"{V2_SLUG} declared donor identities disagree with roster")
        if self.expected_pairs is not None and len(pairs) != self.expected_pairs:
            raise ProtocolError(f"{V2_SLUG} declared pair count disagrees with roster")
        if self.expected_states and counts != self.expected_states:
            raise ProtocolError(f"{V2_SLUG} receptor state counts disagree with roster")
        if not set(states).issubset(counts):
            raise ProtocolError(f"{V2_SLUG} unknown receptor state")
        return items
