# SPDX-License-Identifier: Apache-2.0
"""Dose and identity of the competitors sharing a single empty-site state."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from typing import Any, Optional, Sequence

from ..grand_canonical import compute_grand_partition
from .engine_protocol import ProtocolError, engine_temperature
from .metrics import PoseScore


def concentration(value: Any) -> float:
    """Shared validity domain with GrandPartitionFunction, in molar."""
    dose = float(value)
    if isinstance(value, bool) or not math.isfinite(dose) or not 0 < dose <= 1000:
        raise ProtocolError(f"Invalid concentration in M: {value!r}")
    return dose


def _identifier(value: Any) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value):
        raise ProtocolError(f"Invalid competition identifier: {value!r}")
    return value


def ligand_concentrations(raw: dict) -> dict[str, float]:
    """Dataset-wide overrides only. Set-specific doses are never flattened."""
    result = {_identifier(key): concentration(value)
              for key, value in (raw.get("ligand_concs") or {}).items()}
    for item in raw.get("ligands") or []:
        if isinstance(item, dict) and "conc_M" in item:
            ligand = _identifier(item.get("ligand_id") or item.get("name"))
            if ligand in result:
                raise ProtocolError(f"Duplicate concentration for ligand {ligand}")
            result[ligand] = concentration(item["conc_M"])
    return result


@dataclass(frozen=True)
class CompetitionSet:
    receptor: str
    name: str
    doses: dict[str, Optional[float]]
    temperature_K: Optional[int] = None
    site_id: str = ""
    replicate: str = ""

    @classmethod
    def parse(cls, entries: list[dict]) -> dict[str, "CompetitionSet"]:
        """Each receptor and dose set gets a distinct work item and checkpoint."""
        sets = {}
        for number, entry in enumerate(entries, 1):
            receptor = _identifier(entry.get("receptor_id"))
            name = _identifier(entry.get("set_id") or entry.get("name") or f"set-{number}")
            observation = f"{receptor}__{name}"
            site = _identifier(entry["site_id"]) if "site_id" in entry else ""
            replicate = _identifier(str(entry["replicate"])) if "replicate" in entry else ""
            if site:
                observation += f"__site-{site}"
            if replicate:
                observation += f"__rep-{replicate}"
            if observation in sets:
                raise ProtocolError(f"Duplicate competition set {observation}")
            doses = {}
            for item in entry.get("ligands") or []:
                ligand = _identifier(item.get("ligand_id") or item.get("name"))
                if ligand in doses:
                    raise ProtocolError(f"Duplicate ligand {ligand} in {observation}")
                doses[ligand] = concentration(item["conc_M"]) if "conc_M" in item else None
            if not doses:
                raise ProtocolError(f"Competition set {observation} has no competitors")
            temp = engine_temperature(entry["temperature_K"]) if "temperature_K" in entry else None
            sets[observation] = cls(receptor, name, doses, temp, site, replicate)
        return sets


def grand_summary(
    target_id: str,
    state: str,
    poses: Sequence[PoseScore],
    doses: dict[str, float],
    temperature: float,
    condition: Optional[CompetitionSet],
    required: bool,
) -> dict[str, dict[str, Any]]:
    """One log Z per ligand, one common denominator per receptor/state/set."""
    if not required and all(p.ensemble_log_Z is None for p in poses):
        return {}
    partitions: dict[str, float] = {}
    set_name = condition.name if condition else ""
    for pose in poses:
        if (pose.target_id, pose.structural_state, pose.competition_set) != (target_id, state, set_name):
            raise ProtocolError("Pose belongs to another competition, receptor or state")
        if pose.temperature != temperature:
            raise ProtocolError("Pose and competition temperatures differ")
        log_z = pose.ensemble_log_Z
        if log_z is None or not math.isfinite(log_z):
            raise ProtocolError(f"Missing or invalid ensemble log_Z for {pose.ligand_id}")
        if partitions.setdefault(pose.ligand_id, log_z) != log_z:
            raise ProtocolError(f"Inconsistent ensemble log_Z for {pose.ligand_id}")
    if not partitions or partitions.keys() != doses.keys():
        raise ProtocolError("Incomplete competition. Every requested ligand needs an ensemble.")
    names = sorted(partitions)
    gpf = compute_grand_partition(
        [(name, partitions[name], doses[name]) for name in names],
        temperature_K=temperature,
    )
    # Use a deterministic reference. Any pair's log selectivity follows by
    # subtracting the two reported log ratios, without an N x N output.
    reference = names[-1]
    result = {}
    for name in names:
        p = gpf.binding_probability(name)
        result[f"{target_id}/{state}/{name}"] = {
            "observation_id": target_id,
            "receptor_id": condition.receptor if condition else target_id,
            "structural_state": state, "competition_set": set_name, "ligand": name,
            "site_id": condition.site_id if condition else "",
            "replicate": condition.replicate if condition else "",
            "temperature_K": temperature, "log_Z": partitions[name], "conc_M": doses[name],
            "log_Xi": gpf.log_Xi(), "p_bind": p, "p_bind_like": p,
            "p_empty": gpf.empty_probability(), "mean_occupancy": gpf.mean_occupancy(),
            "reference_ligand": reference,
            "log_selectivity": gpf.log_selectivity(name, reference),
            "log_intrinsic_selectivity": gpf.log_intrinsic_selectivity(name, reference),
            "claim_validity": "proxy_only",
        }
    return result
