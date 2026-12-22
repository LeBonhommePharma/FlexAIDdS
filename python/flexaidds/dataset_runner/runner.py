"""DatasetRunner — distributed benchmarking orchestrator for FlexAIDdS.

Discovers dataset configs, distributes work across MPI nodes or local
processes, runs FlexAIDdS docking, computes all metrics, and produces
structured JSON + Markdown reports.

THERMO/ITC MODE (bulletproof, always active for itc187/bindingdb_itc/scorpio):
- Temperature is auto-forced to 298.0 K.
- Metrics are restricted to scoring_power_* + entropy_rescue_rate only
  (docking_power_* deliberately excluded).
- Full provenance is ALWAYS emitted: git_sha, binary, host, temperature,
  full_command (even in dry-run, for any dataset/method/sequence).
- Works for --dry-run, real runs, --all, comma sequences, custom YAMLs.

Typical usage
-------------
Library::

    from flexaidds.dataset_runner import DatasetRunner

    runner = DatasetRunner(results_dir="results/benchmark_run")
    report = runner.run_all(tier=1)
    json_path, md_path = report.save("results/benchmark_run/report")

CLI::

    python -m flexaidds.dataset_runner --dataset itc187 --tier 1 --temperature 298 --dry-run
    python -m flexaidds.dataset_runner --dataset itc187,bindingdb_itc --tier 1 --dry-run

MPI distributed run::

    mpirun -n 8 python -m flexaidds.dataset_runner --all --distributed
"""

from __future__ import annotations

import datetime
import hashlib
import json
import csv
import logging
import math
import os
import random
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field, fields, asdict, replace
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

try:
    import yaml  # PyYAML
    _HAS_YAML = True
except ImportError:
    _HAS_YAML = False

import numpy as np

from .crossdock import PairRoster, V2_SLUG
from .data_paths import (
    _CF_REMARK_RE,
    record_rmsd,
    resolve_benchmark_paths,
)
from .competition import CompetitionSet, concentration, grand_summary, ligand_concentrations
from .engine_protocol import EngineProtocol, ProtocolError
from .metrics import (
    PoseScore,
    bootstrap_ci,
    compute_all_metrics,
    entropy_rescue_rate,
    docking_power,
)
from .tier1_contract import (
    DEFAULT_ELECTION_OBJECTIVE,
    VALID_RANKING_STATUS,
    assert_election_objective,
    assert_tier1_roster_lock,
    assert_unregistered_ranking_is_advisory,
    gate_class_for,
    parse_ci_gate_class,
    split_regression_flags,
)

logger = logging.getLogger(__name__)

# Worst per-target docking wall time measured on a 4-core ubuntu-latest runner at
# --omp-threads 1 (Tier-1 CI run 31052481958: 1gpk 1056.7s, 1mq6 1614.0s). Used
# only to size a subset against a CI cap; override per call when the real cost
# history says otherwise.
DEFAULT_TARGET_MINUTES = 1614.0 / 60.0

# Tier-2 full-N datasets use committed entry catalogs (C++ parity).
KNOWN_LARGE_DATASETS: Dict[str, int] = {
    "astex_nonnative": 1113,
    "posex_cd": 1312,
}
_CATALOG_PATH = (
    Path(__file__).resolve().parents[3]
    / "benchmarks"
    / "m3pro"
    / "large_dataset_entry_catalogs.json"
)

# ---------------------------------------------------------------------------
# Thermo/ITC focus (bulletproof per handoff + validation prompt)
# ITC/thermo datasets ALWAYS use 298 K, only scoring_power_* + entropy_rescue_rate
# metrics, and full provenance (git_sha + binary + host + temperature + full_command).
# This applies for dry-run and real runs, sequences, any kernel/method.
# ---------------------------------------------------------------------------

THERMO_DATASETS: set[str] = {"itc187", "bindingdb_itc", "scorpio"}
THERMO_DEFAULT_TEMP: float = 298.0
THERMO_METRICS: set[str] = {
    "scoring_power_pearson_r",
    "scoring_power_spearman_r",
    "scoring_power_rmse",
    "scoring_power_mae",
    "entropy_rescue_rate",
}

# Dry-run uses synthetic poses for pipeline smoke tests only. Never report
# docking_power_* as if it were a real docking success rate.
DRY_RUN_METRICS_NOTE: str = (
    "dry_run=True: poses are synthetic (pipeline smoke test only). "
    "docking_power_* and sampling_power metrics are omitted because they "
    "would not reflect real docking success rates. Any remaining metrics "
    "(scoring_power_*, entropy_rescue_rate, etc.) are also computed on "
    "synthetic data and must not be reported as production results."
)


def _is_docking_power_metric(name: str) -> bool:
    """True for docking_power_* keys (including bootstrap CI suffixes)."""
    return "docking_power_" in name


def _is_real_dock_rate_metric(name: str) -> bool:
    """Rates that require a real engine library, not synthetic dry-run poses."""
    return _is_docking_power_metric(name) or name == "sampling_power"


RANKING_OBJECTIVES = ("cf_minus_ts", "legacy_cf_minus_s")
CHECKPOINT_SCHEMA_VERSION = 3


def _file_sha256(path: Path) -> Optional[str]:
    """Bounded-memory identity for checkpoint inputs and the engine binary."""
    if not path.is_file():
        return None
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _strip_docking_power_metrics(metrics: Dict[str, Any]) -> Dict[str, Any]:
    """Drop real-dock rate entries so synthetic dry-run rates are never sold as real."""
    return {k: v for k, v in metrics.items() if not _is_real_dock_rate_metric(k)}


def _filter_requested_metrics_for_dry_run(
    requested: Optional[List[str]],
) -> Optional[List[str]]:
    """Remove real-dock rates from a requested metric list for dry-run runs."""
    if requested is None:
        return None
    filtered = [m for m in requested if not _is_real_dock_rate_metric(m)]
    return filtered


# ---------------------------------------------------------------------------
# Configuration dataclasses
# ---------------------------------------------------------------------------


@dataclass
class DatasetConfig:
    """Declarative specification for one benchmark dataset.

    Loaded from a YAML file in ``benchmarks/datasets/``.

    Attributes:
        slug:                  Filesystem-safe short identifier (e.g. ``casf2016``).
        name:                  Human-readable dataset name.
        description:           One-paragraph description of the dataset.
        zenodo_doi:            Zenodo DOI for the canonical download (may be empty).
        download_url:          Alternative download URL.
        tier:                  Minimum tier required to run the full dataset (1 or 2).
        tier1_subset_size:     Number of targets to use for tier-1 (PR sanity) runs.
        tier1_selection:       ``fixed`` (first N targets) or ``random`` (seeded
                               sample of N, so coverage rotates across runs).
        tier1_seed:            Explicit seed for ``random`` selection. Overridden by
                               ``FLEXAIDDS_TIER1_SEED``; defaults to the UTC date.
        tier1_wall_time_exclusions:
                               Targets removed from the tier-1 eligible pool for
                               measured WALL-TIME reasons (over the per-entry
                               timeout cap) — never for science reasons.
        benchmark_order:       Stable run/display order; lower values run first.
        targets:               Full list of target identifiers.
        structural_states:     Receptor states available (``holo``, ``apo``, ``af2``).
        docking_mode:          Normative semantics: self_docking | cross_docking |
                               affinity_scoring | virtual_screening | specialized.
        metrics:               Names of metrics to compute (must exist in metrics.py).
        expected_baselines:    ``{metric: value}`` CI / regression gates, not
                               published docking-power rates unless
                               ``expected_baselines_role`` says otherwise.
        expected_baselines_role: ``ci_gate_only`` for Astex 0.70 — never quote as a receipted rate.
        ci_gate_class:         ``{metric: "hard"|"advisory"}``. Missing keys
                               default to ``hard`` so other datasets stay
                               fail-closed. Astex ranking metrics are advisory.
        ci_election_objective: Pinned ranking objective for the CI receipt.
        ci_ranking_status:     ``unregistered`` until an election rule is
                               registered as a hard gate; ``registered`` after.
        tier1_expected_roster: Locked draw for the pinned seed. A mismatch
                               refuses to dock.
        matrix_pin_md5:        CF matrix identity pin (9dc9). Empty = no pin.
        matrix_pin_name:       Filename of the pinned matrix.
        published_baselines:   ``{metric: value}`` published reference values for comparisons.
        published_source:      Human-readable citation for the published baselines.
        baseline_tolerance:    Fractional tolerance for regression detection (default 0.05).
        data_dir:              Local path to dataset files (None = not yet downloaded).
        data_format:           File format: ``"pdb"`` or ``"mol2"``.
        active_label_field:    Field in target metadata that encodes active/decoy status.
    """

    slug: str
    name: str
    description: str
    zenodo_doi: str = ""
    download_url: str = ""
    tier: int = 2
    tier1_subset_size: int = 5
    tier1_selection: str = "fixed"
    tier1_seed: Optional[int] = None
    # WALL-TIME exclusions (not science exclusions): targets measured over the
    # tier-1 per-entry timeout cap. They are removed from the eligible pool
    # before fixed/random selection so a known-slow target cannot sink every
    # PR that draws it. Each entry must carry its measured time + date in a
    # YAML comment, and re-admission requires a clean run under the current cap.
    tier1_wall_time_exclusions: List[str] = field(default_factory=list)
    tier2_subset_size: int = 0  # 0 = every target (historical tier-2 behaviour)
    tier2_selection: str = "fixed"
    tier2_seed: Optional[int] = None
    # Targets pinned into every random draw. They make a fixed core of the run
    # comparable across runs even while the remaining slots rotate.
    anchor_targets: List[str] = field(default_factory=list)
    benchmark_order: int = 1000
    targets: List[str] = field(default_factory=list)
    structural_states: List[str] = field(default_factory=lambda: ["holo"])
    docking_mode: str = "self_docking"
    metrics: List[str] = field(default_factory=list)
    expected_baselines: Dict[str, float] = field(default_factory=dict)
    expected_baselines_role: str = ""
    ci_gate_class: Dict[str, str] = field(default_factory=dict)
    ci_election_objective: str = ""
    ci_ranking_status: str = ""
    tier1_expected_roster: List[str] = field(default_factory=list)
    matrix_pin_md5: str = ""
    matrix_pin_name: str = ""
    published_baselines: Dict[str, float] = field(default_factory=dict)
    published_source: str = ""
    baseline_tolerance: float = 0.05
    data_dir: Optional[Path] = None
    data_format: str = "pdb"
    active_label_field: str = "is_active"
    default_conc_M: Optional[float] = None  # Absent YAML falls back to --conc.
    ligand_concs: Dict[str, float] = field(default_factory=dict)
    competition_sets: Dict[str, CompetitionSet] = field(default_factory=dict)
    pair_roster: Optional[PairRoster] = None

    @classmethod
    def from_yaml(cls, yaml_path: Path) -> "DatasetConfig":
        """Load a DatasetConfig from a YAML file."""
        if not _HAS_YAML:
            raise RuntimeError(
                "PyYAML is required to load dataset configs: pip install pyyaml"
            )
        with open(yaml_path) as fh:
            raw: dict = yaml.safe_load(fh)

        # Fail closed on self vs cross-docking contradictions before scheduling work.
        # parents: runner.py → dataset_runner → flexaidds → python → repo root
        skill_validator = (
            Path(__file__).resolve().parents[3]
            / ".grok"
            / "skills"
            / "flexaidds"
            / "scripts"
            / "validate_dataset_semantics.py"
        )
        if skill_validator.is_file():
            import importlib.util

            spec = importlib.util.spec_from_file_location(
                "validate_dataset_semantics", skill_validator
            )
            if spec and spec.loader:
                mod = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(mod)
                sem_errs = mod.validate_config(dict(raw), path=yaml_path)
                if sem_errs:
                    raise ValueError(
                        "Dataset docking_mode semantics failed:\n  - "
                        + "\n  - ".join(sem_errs)
                    )

        data_dir_raw = raw.pop("data_dir", None)
        # Extra YAML metadata keys are allowed; ignore unknown fields not on DatasetConfig.
        for extra in (
            "canonical_data_root",
            "checksum_manifest",
            "canonical_doc",
            "structure_recovery_policy",
            "claude_reevaluated_baselines",
            "claude_reevaluated_rationale",
            "deck_2017_baselines",
            "deck_2017_source",
        ):
            raw.pop(extra, None)
        docking_mode = str(raw.pop("docking_mode", "self_docking")).strip().lower()
        config = cls(
            slug=raw.pop("slug", yaml_path.stem),
            name=raw.pop("name", yaml_path.stem),
            description=raw.pop("description", ""),
            zenodo_doi=raw.pop("zenodo_doi", ""),
            download_url=raw.pop("download_url", ""),
            tier=int(raw.pop("tier", 2)),
            tier1_subset_size=int(raw.pop("tier1_subset_size", 5)),
            tier1_selection=str(raw.pop("tier1_selection", "fixed")).strip().lower(),
            tier1_seed=(lambda v: None if v is None else int(v))(raw.pop("tier1_seed", None)),
            tier1_wall_time_exclusions=[
                str(t).strip().lower()
                for t in raw.pop("tier1_wall_time_exclusions", [])
                if str(t).strip()
            ],
            anchor_targets=list(raw.pop("anchor_targets", [])),
            tier2_subset_size=int(raw.pop("tier2_subset_size", 0)),
            tier2_selection=str(raw.pop("tier2_selection", "fixed")).strip().lower(),
            tier2_seed=(lambda v: None if v is None else int(v))(raw.pop("tier2_seed", None)),
            benchmark_order=int(raw.pop("benchmark_order", 1000)),
            targets=list(raw.pop("targets", [])),
            structural_states=list(raw.pop("structural_states", ["holo"])),
            docking_mode=docking_mode,
            metrics=list(raw.pop("metrics", [])),
            expected_baselines=dict(raw.pop("expected_baselines", {})),
            expected_baselines_role=str(raw.pop("expected_baselines_role", "")).strip(),
            ci_gate_class=parse_ci_gate_class(raw.pop("ci_gate_class", {})),
            ci_election_objective=str(raw.pop("ci_election_objective", "")).strip(),
            ci_ranking_status=str(raw.pop("ci_ranking_status", "")).strip().lower(),
            tier1_expected_roster=[
                str(t).strip().lower()
                for t in raw.pop("tier1_expected_roster", [])
                if str(t).strip()
            ],
            matrix_pin_md5=str(raw.pop("matrix_pin_md5", "")).strip().lower(),
            matrix_pin_name=str(raw.pop("matrix_pin_name", "")).strip(),
            published_baselines=dict(raw.pop("published_baselines", {})),
            published_source=str(raw.pop("published_source", "")),
            baseline_tolerance=float(raw.pop("baseline_tolerance", 0.05)),
            data_format=str(raw.pop("data_format", "pdb")),
            active_label_field=str(raw.pop("active_label_field", "is_active")),
            default_conc_M=concentration(raw["default_conc_M"]) if "default_conc_M" in raw else None,
            ligand_concs=ligand_concentrations(raw),
            competition_sets=CompetitionSet.parse(raw.get("competition_sets") or []),
        )
        if config.slug == V2_SLUG:
            config.pair_roster = PairRoster.from_manifest(raw, yaml_path)
        if config.competition_sets:
            receptors = {cs.receptor for cs in config.competition_sets.values()}
            if config.targets and set(config.targets) != receptors:
                raise ProtocolError("Declared targets disagree with competition receptors")
            config.targets = list(config.competition_sets)
        if data_dir_raw:
            # Absolute at construction: the engine runs with cwd=<per-entry tmp
            # dir> (DatasetRunner._run_flexaid), so a relative data_dir resolves
            # against that tmp dir for the child and finds nothing. It is never
            # correct to hand a subprocess a relative directory, regardless of
            # where the runner itself was invoked from.
            config.data_dir = Path(data_dir_raw).expanduser().resolve()
        if config.ci_ranking_status and config.ci_ranking_status not in VALID_RANKING_STATUS:
            raise ValueError(
                f"ci_ranking_status must be unregistered|registered, got "
                f"{config.ci_ranking_status!r}"
            )
        assert_unregistered_ranking_is_advisory(config)
        return config

    def _tier_selection_params(self, tier: int) -> Tuple[int, str, Optional[int]]:
        """(subset_size, selection_mode, yaml_seed) for a tier. size 0/negative = all."""
        if tier == 1:
            return int(self.tier1_subset_size), self.tier1_selection, self.tier1_seed
        return int(self.tier2_subset_size), self.tier2_selection, self.tier2_seed

    def resolve_tier_seed(self, tier: int) -> int:
        """Resolve the RNG seed used by ``tier{N}_selection: random``.

        Precedence: ``FLEXAIDDS_TIER{N}_SEED`` env > yaml ``tier{N}_seed`` > the UTC
        date as ``YYYYMMDD``.  The date default rotates the sampled targets daily
        while keeping every run within a day identical; any run is replayable
        exactly by exporting the seed recorded in its log.

        A non-integer env value is an error rather than a silent fallback: a
        mistyped seed must not quietly produce a different draw than intended.
        """
        var = f"FLEXAIDDS_TIER{int(tier)}_SEED"
        env = os.environ.get(var, "").strip()
        if env:
            try:
                return int(env)
            except ValueError as exc:
                raise ValueError(f"{var} must be an integer, got {env!r}") from exc
        _, _, yaml_seed = self._tier_selection_params(tier)
        if yaml_seed is not None:
            return int(yaml_seed)
        return int(datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d"))

    def resolve_tier1_seed(self) -> int:
        """Back-compat alias for :meth:`resolve_tier_seed` at tier 1."""
        return self.resolve_tier_seed(1)

    def estimate_tier_wall_minutes(
        self,
        tier: int,
        n_workers: int,
        per_target_minutes: float = DEFAULT_TARGET_MINUTES,
    ) -> float:
        """Estimate wall-clock minutes for a tier at a given worker count.

        ``ceil(n / workers) * per_target`` -- targets run in batches of ``workers``,
        so wall time is floored by the slowest single target no matter how small the
        subset is.  That is why dropping tier-1 from 4 targets to 2 saves nothing:
        both fit one batch.  Use it to size a subset against a CI cap rather than
        guessing.
        """
        n = len(self.scheduled_targets(tier))
        w = max(1, int(n_workers))
        return math.ceil(n / w) * float(per_target_minutes)

    def tier_targets(self, tier: int) -> List[str]:
        """Return the subset of targets scheduled for ``tier``.

        ``tier{N}_selection: fixed`` takes the first N targets.  Stable, but every
        target after the Nth is then never exercised -- on astex_diverse that left
        83 of 85 codes untested by the tier-1 gate.

        ``tier{N}_selection: random`` samples without replacement from a seeded
        RNG, so coverage rotates across runs while a single run stays exactly
        reproducible.  The seed is logged; re-run with
        ``FLEXAIDDS_TIER{N}_SEED=<logged seed>`` to reproduce a draw.

        ``tier1_wall_time_exclusions`` removes targets from the eligible pool
        BEFORE selection in both modes.  This is a WALL-TIME exclusion (the
        target measured over the per-entry timeout cap), not a science one:
        the target is not "too hard", it is "too slow for this job budget",
        and it stays fully eligible for tier-2 and campaign runs.

        A subset size of 0 (or negative) means *every* target, which is the
        historical tier-2 behaviour and remains the tier-2 default.

        COMPARABILITY WARNING: under ``random`` the sampled set differs between
        runs, so target-dependent aggregates (``mean_rmsd``, ``docking_power_*``)
        are NOT comparable run-to-run and must not be diffed against a baseline
        calibrated on a different draw.  Only compare runs reporting the same seed.
        """
        size, selection, _ = self._tier_selection_params(tier)
        mode = (selection or "fixed").strip().lower()
        # Wall-time exclusions apply only to tier 1: they exist to keep known
        # over-cap targets out of a job with a hard step budget.
        excl = (
            {t.strip().lower() for t in self.tier1_wall_time_exclusions}
            if tier == 1
            else set()
        )
        if excl and not set(t.lower() for t in self.targets).issuperset(excl):
            unknown = sorted(
                e for e in excl
                if e not in {t.lower() for t in self.targets}
            )
            raise ValueError(
                f"tier1_wall_time_exclusions names targets not in the dataset: "
                f"{', '.join(unknown)}"
            )
        # Eligible pool keeps dataset order; exclusions only ever shrink it.
        eligible = [t for t in self.targets if t.lower() not in excl]
        if excl:
            logger.info(
                "tier-1 wall-time exclusions active: %s (%d of %d targets eligible)",
                ",".join(sorted(excl)), len(eligible), len(self.targets),
            )
        # size <= 0 means "all targets" -- subsetting is opt-in per tier.
        k = len(eligible) if size <= 0 else min(size, len(eligible))
        if mode == "fixed":
            return eligible[:k]
        if mode != "random":
            raise ValueError(
                f"tier{tier}_selection must be 'fixed' or 'random', got {selection!r}"
            )
        if k >= len(eligible):
            return list(eligible)  # nothing to sample; keep dataset order
        seed = self.resolve_tier_seed(tier)
        # Anchors are pinned into every draw so a fixed core of the run stays
        # directly comparable across runs; only the remaining slots rotate.
        # They draw from the ELIGIBLE pool: a wall-time exclusion outranks an
        # anchor, so an excluded anchor is dropped, not silently re-admitted.
        anchor_set = set(self.anchor_targets)
        anchors = [t for t in eligible if t in anchor_set][:k]
        pool = [t for t in eligible if t not in set(anchors)]
        n_draw = max(0, k - len(anchors))
        drawn = random.Random(seed).sample(pool, min(n_draw, len(pool)))
        picked = anchors + drawn
        # Restore dataset order within the draw so run/display order is stable.
        picked.sort(key=eligible.index)
        logger.info(
            "tier-%d subset: seed=%d k=%d of %d eligible | anchors=%s | drawn=%s "
            "(replay this exact draw with FLEXAIDDS_TIER%d_SEED=%d)",
            tier, seed, k, len(eligible),
            ",".join(anchors) or "-", ",".join(sorted(drawn, key=eligible.index)) or "-",
            tier, seed,
        )
        return picked

    def tier_anchor_targets(self, tier: int) -> List[str]:
        """Anchors actually scheduled for ``tier`` (dataset order).

        Metrics restricted to these are comparable run-to-run even when the rest
        of the subset rotates; metrics over the full draw are not.
        """
        scheduled = set(self.tier_targets(tier))
        return [t for t in self.targets if t in set(self.anchor_targets) and t in scheduled]

    def tier1_targets(self) -> List[str]:
        """Back-compat alias for :meth:`tier_targets` at tier 1."""
        return self.tier_targets(1)

    def _uses_crossdock_catalog(self, tier: int) -> bool:
        """Full-N crossdock catalog applies only when YAML requests crossdock state."""
        return (
            tier == 2
            and self.slug in KNOWN_LARGE_DATASETS
            and "crossdock" in self.structural_states
        )

    def scheduled_targets(self, tier: int) -> List[str]:
        """Targets actually scheduled for this tier."""
        if self.slug == V2_SLUG or self._uses_crossdock_catalog(tier):
            return list(dict.fromkeys(tid for tid, _ in self.scheduled_work_items(tier)))
        return self.tier_targets(tier)

    def scheduled_work_items(self, tier: int) -> List[Tuple[str, str]]:
        """(entry_id, state) pairs scheduled for this tier."""
        if self.slug == V2_SLUG:
            if self.pair_roster is None or self.docking_mode != "cross_docking":
                raise ProtocolError(f"{V2_SLUG} requires an explicit cross-docking pair roster")
            return self.pair_roster.work_items(self.targets, self.tier_targets(tier), self.structural_states)
        if self._uses_crossdock_catalog(tier):
            catalog = [entry for entry in load_large_dataset_catalog(self.slug)
                       if entry.get("state", "crossdock") in self.structural_states]
            families = {t.upper() for t in self.targets} if self.targets else None
            items: List[Tuple[str, str]] = []
            for entry in catalog:
                if families and entry.get("family", "").upper() not in families:
                    continue
                items.append((entry["entry_id"], entry.get("state", "crossdock")))
            if items:
                return items
            return [(e["entry_id"], e.get("state", "crossdock")) for e in catalog]
        targets = self.scheduled_targets(tier)
        return [(tid, st) for tid in targets for st in self.structural_states]

    def execution_work_items(self, tier: int) -> List[Tuple[str, str]]:
        """Keep roster inspection separate from unsupported scoring protocols."""
        items = self.scheduled_work_items(tier)
        if self.slug == V2_SLUG:
            # Raw donor coordinates are not a reference in the receiver frame.
            # A generic docking metric cannot stand in for a v2 endpoint.
            raise ProtocolError(
                f"{V2_SLUG} requires validated pair alignment and unsupported cross-docking metrics "
                f"({', '.join(self.metrics)}). Refusing to substitute self-docking."
            )
        return items

    def effective_entry_count(self, tier: int) -> int:
        """Entry count for runtime planning."""
        if self._uses_crossdock_catalog(tier):
            items = self.scheduled_work_items(tier)
            if items:
                return len(items)
            return KNOWN_LARGE_DATASETS[self.slug]
        return len(self.scheduled_work_items(tier))


def load_large_dataset_catalog(
    slug: str,
    catalog_path: Optional[Union[str, Path]] = None,
) -> List[Dict[str, Any]]:
    """Load tier-2 work-item catalog for large datasets (1113+ entries)."""
    p = Path(catalog_path) if catalog_path else _CATALOG_PATH
    if not p.is_file():
        return []
    try:
        data = json.loads(p.read_text())
        return list(data.get("datasets", {}).get(slug, {}).get("entries", []))
    except Exception:
        return []


# ---------------------------------------------------------------------------
# Result dataclasses
# ---------------------------------------------------------------------------


@dataclass
class TargetResult:
    """Docking results for a single target.

    Attributes:
        target_id:          Target identifier.
        structural_state:   Receptor state used (``holo`` / ``apo`` / ``af2``).
        poses:              All scored poses from this docking run.
        duration_seconds:   Wall-clock time for this target.
        error:              Non-empty if docking failed.
    """

    target_id: str
    structural_state: str
    poses: List[PoseScore]
    duration_seconds: float = 0.0
    error: str = ""
    grand_log_Z: Optional[float] = None  # P3: ensemble log_Z for this ligand (for grand Xi)
    conc_M: Optional[float] = 1.0  # Singleton only. Each competitor has its own dose.
    grand_xi: Optional[float] = None  # Shared log_Xi, including the empty site.
    grand_summary: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    # Early-termination evidence. Without this a run that stopped at 14% of its
    # generation budget is indistinguishable in the artifact from a full one.
    early_termination: Dict[str, Any] = field(default_factory=dict)
    early_exit_params: Dict[str, Any] = field(default_factory=dict)
    entry_exit_codes: Dict[str, Optional[int]] = field(default_factory=dict)
    entry_timeouts: Dict[str, int] = field(default_factory=dict)
    provenance: Dict[str, Any] = field(default_factory=dict)

    @property
    def success(self) -> bool:
        return not self.error and bool(self.poses)


# ---------------------------------------------------------------------------
# Regression direction registry
# ---------------------------------------------------------------------------
# check_regressions used to infer "lower is better" from the substring "rmse"
# or "mae". That silently inverted every distance metric whose name is spelled
# differently -- mean_rmsd, median_rmsd, crossdock_*_rmsd, selectivity_log_error
# -- so a 37% WORSE RMSD scored as "no regression". Direction is a property of
# the metric, not of its spelling: declare it here, beside nothing else.
#
# Every metric named in any benchmarks/datasets/*.yaml expected_baselines block
# AND produced by compute_all_metrics must appear in exactly one of these sets.
# An unlisted metric logs a warning and falls back to higher-is-better rather
# than failing the run.
#
# A direction is only registered for a metric something can PRODUCE. A metric
# that nothing computes has no behaviour to contradict its entry, so an entry
# for it is not a record -- it is an instruction: the next person to implement
# the metric reads the registry and writes code to match, and the guess becomes
# true by recruiting the person who could have falsified it. Eleven such names
# were removed here (they remain declared in dataset YAMLs and will be
# re-registered by whoever dispatches them, in the same diff as the producer,
# where the sign convention and the assignment are visible together).
_LOWER_IS_BETTER = frozenset({
    "mean_rmsd",
    "median_rmsd",
    "scoring_power_rmse",
    "scoring_power_mae",
})

_HIGHER_IS_BETTER = frozenset({
    "docking_power_top1",
    "docking_power_top3",
    "sampling_power",
    "ef_1pct",
    "ef_5pct",
    "entropy_rescue_rate",
    "hit_rate_top10",
    "log_auc",
    "scoring_power_pearson_r",
    "scoring_power_spearman_r",
})

# Deliberately in NEITHER set: shannon_energy_collapse. Its preferred direction
# is not determinable from the name or from any docstring in this repo, so it
# warns rather than silently taking a side. Declare it once someone who knows
# the physics says which way is better.


@dataclass
class DatasetResult:
    """Aggregated results for one complete dataset run.

    Attributes:
        config:             The dataset config that was run.
        tier:               Tier at which this run was executed.
        metrics:            ``{metric_name: scalar_value}`` computed across all targets.
        ci_95:              ``{metric_name: (lower, upper)}`` bootstrap CIs.
        regression_flags:   ``{metric_name: True}`` when metric regressed vs baseline.
        targets_attempted:  Declared target roster, including expected targets absent from execution.
        targets_completed:  Target IDs that produced at least one pose.
        targets_failed:     Target IDs where docking failed or produced no poses.
        duration_seconds:   Total wall-clock time for this dataset.
        timestamp:          ISO-8601 timestamp of run completion.
        git_sha:            Git commit SHA of the FlexAIDdS repo at run time.
        host:               Hostname of the machine that ran this dataset.
        grand_summary:      P3: per-ligand grand info (log_Z, conc, Xi, p_bind etc) for grand canonical emission.
    """

    config: DatasetConfig
    tier: int
    metrics: Dict[str, float] = field(default_factory=dict)
    ci_95: Dict[str, Tuple[float, float]] = field(default_factory=dict)
    regression_flags: Dict[str, bool] = field(default_factory=dict)
    targets_attempted: List[str] = field(default_factory=list)
    targets_completed: List[str] = field(default_factory=list)
    targets_failed: List[str] = field(default_factory=list)
    duration_seconds: float = 0.0
    timestamp: str = ""
    git_sha: str = ""
    host: str = ""
    grand_summary: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    binary: str = ""
    temperature: float = 300.0
    full_command: str = ""
    dry_run: bool = False
    metrics_note: str = ""
    # Benchmark liveness/productivity gate (#326): a run where the binary
    # crashed or produced nothing must not read as "no regression". These
    # fields let cli.main distinguish PASS / FAIL / INCONCLUSIVE.
    flexaid_crashes: int = 0
    total_poses: int = 0
    # value is a real exit/return code, or None when the engine never executed
    # (exec failure) — mirrors DatasetRunner._entry_exit_codes.
    entry_exit_codes: Dict[str, Optional[int]] = field(default_factory=dict)
    # "target/ligand" -> the per-entry timeout cap (seconds) that killed it.
    # A subset of the keys whose entry_exit_codes value is None: those keys
    # split into "timed out" (here) and "exec failure" (not here). Same
    # liveness class for the science verdict — the gate counts both as crashes
    # — but a different triage meaning, which is why the reason string
    # distinguishes them (cli._benchmark_inconclusive_reasons).
    entry_timeouts: Dict[str, int] = field(default_factory=dict)
    # "target/state" -> early-termination record for entries whose GA stopped
    # before its configured budget. Keyed per entry like entry_exit_codes above,
    # so an MPI merge is a dict update rather than a sum. Empty is the normal
    # case; a non-empty map means this run's numbers came from less search than
    # the configuration asked for, and are not comparable run-to-run.
    early_terminations: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    # The governing knobs, as the engine actually saw them (one entry sampled;
    # they are process-level and identical across entries of a run).
    early_exit_params: Dict[str, Any] = field(default_factory=dict)
    inconclusive_metrics: List[str] = field(default_factory=list)
    entry_errors: Dict[str, str] = field(default_factory=dict)
    # Freshly executed observations; resumed observations are restored and
    # judged by the same quality and completeness gates as fresh observations.
    newly_executed: int = 0
    # Observations loaded from verified --resume checkpoints (not re-executed).
    resumed: int = 0
    observation_roster: List[Tuple[str, str]] = field(default_factory=list)
    observations_completed: List[Tuple[str, str]] = field(default_factory=list)
    observations_failed: List[Tuple[str, str]] = field(default_factory=list)
    ranking_objective: str = "cf_minus_ts"
    checkpoint_provenance: Dict[str, Any] = field(default_factory=dict)
    scheduled_observation_roster: List[Tuple[str, str]] = field(default_factory=list)
    expected_target_manifest: Dict[str, Any] = field(default_factory=dict)
    output_dir: str = ""

    def check_regressions(self) -> Dict[str, bool]:
        """Flag metrics that regressed below baseline − tolerance.

        Returns dict of ``{metric: True}`` for regressed metrics.
        """
        flags: Dict[str, bool] = {}
        missing: List[str] = []
        tol = self.config.baseline_tolerance
        for metric, baseline in self.config.expected_baselines.items():
            measured = self.metrics.get(metric)
            if measured is None or not math.isfinite(measured):
                # Completeness gate (#326): a metric that was never measured is
                # NOT "no regression" — it is an inconclusive run. Record it so
                # cli.main can fail the run rather than silently pass it.
                missing.append(metric)
                continue
            # Direction is looked up, never inferred from the name. See
            # _LOWER_IS_BETTER: substring-sniffing silently inverted
            # mean_rmsd/median_rmsd because "rmsd" is not "rmse".
            # Tolerance is ADDITIVE slack around the baseline, not a scaling
            # of it.  `baseline * (1 + tol)` happens to equal
            # `baseline + abs(baseline) * tol` for every POSITIVE baseline, so
            # the scaling form was correct until a negative one appeared:
            # erds_specificity declares target_specificity_zscore: -2.50, and
            # scaling moves a negative baseline AWAY from zero -- demanding
            # -2.625, stricter than the target itself, so exactly-on-baseline
            # flagged as a regression.  The additive form is sign-correct in
            # both directions and byte-identical on all 143 positive baselines
            # currently in the repo.
            #
            # Degenerate case, stated so the next person finds it rather than
            # discovers it: at baseline == 0 the slack is abs(0) * tol == 0, so
            # ANY non-zero measurement flags.  Arguably correct -- 5% of zero is
            # zero -- but "additive slack" stops being slack there.  The scaling
            # form has the identical hole; no dataset declares a zero baseline
            # today (checked across both trees).
            slack = abs(baseline) * tol
            if metric in _LOWER_IS_BETTER:
                threshold = baseline + slack
                flags[metric] = bool(measured > threshold)
            else:
                if metric not in _HIGHER_IS_BETTER:
                    logger.warning(
                        "Metric %r has no declared direction in "
                        "_LOWER_IS_BETTER/_HIGHER_IS_BETTER; assuming "
                        "higher-is-better. Declare it before trusting this "
                        "regression verdict.",
                        metric,
                    )
                threshold = baseline - slack
                flags[metric] = bool(measured < threshold)
        self.regression_flags = flags
        self.inconclusive_metrics = missing
        return flags

    def blocking_regressions(self) -> Dict[str, bool]:
        """Quality flags that must fail CI (``ci_gate_class: hard``)."""
        blocking, _advisory = split_regression_flags(
            self.config, self.regression_flags
        )
        return blocking

    def advisory_regressions(self) -> Dict[str, bool]:
        """Quality flags that are reported but must not fail CI."""
        _blocking, advisory = split_regression_flags(
            self.config, self.regression_flags
        )
        return advisory

    def to_dict(self) -> dict:
        """Serialise to a JSON-compatible dict."""
        payload = {
            "dataset": self.config.slug,
            "structural_states": list(self.config.structural_states),
            "output_dir": self.output_dir,
            "tier": self.tier,
            "timestamp": self.timestamp,
            "git_sha": self.git_sha,
            "host": self.host,
            "binary": self.binary,
            "temperature": self.temperature,
            "full_command": self.full_command,
            "duration_seconds": self.duration_seconds,
            "targets_attempted": len(self.targets_attempted),
            "targets_completed": len(self.targets_completed),
            "targets_failed": len(self.targets_failed),
            "metrics": self.metrics,
            "ci_95": {k: list(v) for k, v in self.ci_95.items()},
            "regression_flags": self.regression_flags,
            "blocking_regressions": self.blocking_regressions(),
            "advisory_regressions": self.advisory_regressions(),
            "ci_gate_class": dict(getattr(self.config, "ci_gate_class", None) or {}),
            "ci_ranking_status": getattr(self.config, "ci_ranking_status", "") or "",
            "ci_election_objective": getattr(self.config, "ci_election_objective", "") or "",
            "expected_baselines": self.config.expected_baselines,
            "published_baselines": self.config.published_baselines,
            "published_source": self.config.published_source,
            "dry_run": self.dry_run,
            "grand_summary": self.grand_summary,  # P3
            # #326 gate provenance
            "flexaid_crashes": self.flexaid_crashes,
            "total_poses": self.total_poses,
            "entry_exit_codes": self.entry_exit_codes,
            "entry_timeouts": self.entry_timeouts,
            "early_terminations": self.early_terminations,
            "early_exit_params": self.early_exit_params,
            "inconclusive_metrics": self.inconclusive_metrics,
            "entry_errors": self.entry_errors,
            "newly_executed": self.newly_executed,
            "resumed": self.resumed,
            "observation_roster": self.observation_roster,
            "observations_completed": self.observations_completed,
            "observations_failed": self.observations_failed,
            "docking_power_denominator": len(self.targets_attempted),
            "ranking_objective": self.ranking_objective,
            "checkpoint_provenance": self.checkpoint_provenance,
            "scheduled_observation_roster": self.scheduled_observation_roster,
            "expected_target_manifest": self.expected_target_manifest,
        }
        if self.metrics_note:
            payload["metrics_note"] = self.metrics_note
        return payload


# ---------------------------------------------------------------------------
# Benchmark report
# ---------------------------------------------------------------------------


@dataclass
class BenchmarkReport:
    """Aggregated report across all datasets in a run.

    Attributes:
        datasets:      One :class:`DatasetResult` per dataset run.
        generated_at:  ISO-8601 timestamp.
        git_sha:       Repo commit SHA.
        host:          Hostname.
        runner_info:   Dict of environment/runtime metadata.
    """

    datasets: List[DatasetResult] = field(default_factory=list)
    generated_at: str = ""
    git_sha: str = ""
    host: str = ""
    runner_info: Dict[str, str] = field(default_factory=dict)
    temperature: float = 300.0
    binary: str = ""
    full_command: str = ""

    # ------------------------------------------------------------------
    # Serialisation
    # ------------------------------------------------------------------

    def to_dict(self) -> dict:
        return {
            "generated_at": self.generated_at,
            "git_sha": self.git_sha,
            "host": self.host,
            "runner_info": self.runner_info,
            "temperature": self.temperature,
            "binary": self.binary,
            "full_command": self.full_command,
            "datasets": [d.to_dict() for d in self.datasets],
        }

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent)

    def to_markdown(self) -> str:
        """Generate a human-readable Markdown summary."""
        lines = [
            "# FlexAIDdS Benchmark Report",
            "",
            f"**Generated**: {self.generated_at}  ",
            f"**Commit**: `{self.git_sha or 'unknown'}`  ",
            f"**Host**: {self.host}  ",
            f"**Temperature**: {getattr(self, 'temperature', 300.0)} K  ",
            f"**Binary**: {getattr(self, 'binary', 'unknown')}  ",
            f"**Command**: {getattr(self, 'full_command', '')[:200]}  ",
            "",
            "---",
            "",
        ]

        for dr in self.datasets:
            lines += self._dataset_section(dr)

        return "\n".join(lines)

    @staticmethod
    def _load_entry_manifest_summary(dr: DatasetResult) -> Optional[dict]:
        """Try to locate and load the rich per-entry manifest generated by EntryTaskManager."""
        candidates = [Path(dr.output_dir) / dr.config.slug / f"tier{dr.tier}" / "_entry_manifest.json"] if dr.output_dir else [
            Path(f"results/{dr.config.slug}/tier{dr.tier}/_entry_manifest.json"),
            Path("results/benchmarks") / dr.config.slug / f"tier{dr.tier}" / "_entry_manifest.json",
            Path.cwd() / "results" / dr.config.slug / f"tier{dr.tier}" / "_entry_manifest.json",
        ]
        for p in candidates:
            if p.is_file():
                try:
                    return json.loads(p.read_text())
                except Exception:
                    continue
        return None

    @staticmethod
    def _dataset_section(dr: DatasetResult) -> List[str]:
        lines = [
            f"## {dr.config.name}",
            "",
            f"*Tier {dr.tier} · {len(dr.targets_completed)}/{len(dr.targets_attempted)} targets · "
            f"{dr.duration_seconds:.1f}s*",
            "",
            f"**Structural states**: {', '.join(dr.config.structural_states)}",
            "",
        ]

        if dr.dry_run:
            note = dr.metrics_note or DRY_RUN_METRICS_NOTE
            lines += [
                f"> **DRY-RUN** — {note}",
                "",
            ]

        if dr.metrics:
            lines += ["| Metric | Value | 95% CI | Baseline | Published | Gate | Flag |",
                      "|--------|-------|--------|----------|-----------|------|------|"]
            for metric, value in sorted(dr.metrics.items()):
                ci = dr.ci_95.get(metric)
                ci_str = f"[{ci[0]:.3f}, {ci[1]:.3f}]" if ci else "—"
                baseline = dr.config.expected_baselines.get(metric)
                baseline_str = f"{baseline:.3f}" if baseline is not None else "—"
                published = dr.config.published_baselines.get(metric)
                published_str = f"{published:.3f}" if published is not None else "—"
                klass = (
                    gate_class_for(dr.config, metric)
                    if metric in dr.config.expected_baselines
                    else "—"
                )
                regressed = dr.regression_flags.get(metric, False)
                if not regressed:
                    flag = "OK"
                elif klass == "advisory":
                    flag = "⚠ advisory"
                else:
                    flag = "⚠ HARD"
                lines.append(
                    f"| {metric} | {value:.4f} | {ci_str} | {baseline_str} | "
                    f"{published_str} | {klass} | {flag} |"
                )
            lines.append("")
            if dr.advisory_regressions():
                lines += [
                    "> **Advisory ranking / ΔS metrics missed aspirational "
                    "baselines.** This does **not** fail the CI job. Do not "
                    "read it as Softβ or entropy failure. Hard gates are "
                    "sampling (min-RMSD / library) + completion + matrix + "
                    "roster replay. See `docs/TIER1_CI_CONTRACT.md`.",
                    "",
                ]

        if dr.config.published_source:
            lines += [
                f"**Published comparator**: {dr.config.published_source}",
                "",
            ]

        # P3: grand canonical summary emission (Ξ, p_bind_like etc) if present
        if dr.grand_summary:
            lines += ["### Grand Canonical Summary (P3, proxy_only / p_bind_like)", ""]
            lines += ["| Ligand | log_Z | conc_M | log_Xi | p_bind_like |", "|--------|-------|--------|--------|-------------|"]
            for lid, info in sorted(dr.grand_summary.items()):
                p_like = info.get("p_bind_like", info.get("p_bind", 0))
                lines.append(f"| {lid} | {info.get('log_Z', 0):.4f} | {info.get('conc_M', 1):.2e} | {info.get('log_Xi', 0):.4f} | {p_like:.4f} |")
            lines.append("")

        if dr.targets_failed:
            lines += [
                f"**Failed targets** ({len(dr.targets_failed)}): "
                + ", ".join(dr.targets_failed[:10])
                + ("…" if len(dr.targets_failed) > 10 else ""),
                "",
            ]

        # === Richer per-entry cost exposure ===
        manifest = BenchmarkReport._load_entry_manifest_summary(dr)
        manifest_rel = str(Path(dr.output_dir or "results") / dr.config.slug / f"tier{dr.tier}" / "_entry_manifest.json")

        if manifest and "timings" in manifest:
            t = manifest["timings"]
            summary = t.get("summary", {})
            per_cost = t.get("per_entry_cost_cpu_seconds", {})

            lines.append("### Per-Entry Cost & Timing Summary (from EntryTaskManager)")
            lines.append(f"**Manifest**: `{manifest_rel}`")
            lines.append("")

            lines.append(f"- Entries timed: **{summary.get('num_timed_entries', 0)}**")
            lines.append(f"- Total estimated cost: **{summary.get('estimated_total_cost_cpu_seconds', 0):.1f}** CPU-seconds")
            lines.append(f"- Mean / Median / P90: {summary.get('mean_entry_seconds', 0):.2f}s / "
                         f"{summary.get('median_entry_seconds', 0):.2f}s / "
                         f"{summary.get('p90_entry_seconds', 0):.2f}s")
            lines.append("")

            if per_cost:
                sorted_cost = sorted(per_cost.items(), key=lambda x: -x[1])[:5]
                lines.append("**Top 5 most expensive entries:**")
                for name, cost in sorted_cost:
                    lines.append(f"- `{name}`: {cost:.2f} CPU-s")
                lines.append("")

            lines.append(f"Full per-entry breakdown (wall time + costs) is in the manifest.")
            lines.append("")
        else:
            lines.append(f"**Per-entry artifacts**: `{manifest_rel}`")
            lines.append("Run with the DatasetRunner (especially `--resume`) to generate detailed per-entry timing and cost data.")
            lines.append("")

        return lines

    def save(self, prefix: Union[str, Path]) -> Tuple[Path, Path]:
        """Save JSON and Markdown reports.

        Args:
            prefix: File path prefix (without extension).

        Returns:
            ``(json_path, md_path)``
        """
        prefix = Path(prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        json_path = prefix.with_suffix(".json")
        md_path = prefix.with_suffix(".md")
        json_path.write_text(self.to_json())
        md_path.write_text(self.to_markdown())
        logger.info("Report saved: %s, %s", json_path, md_path)
        return json_path, md_path

    @classmethod
    def load(cls, json_path: Union[str, Path]) -> "BenchmarkReport":
        """Load a previously saved JSON report (metadata only, no raw poses)."""
        data = json.loads(Path(json_path).read_text())
        # Reconstruct lightweight DatasetResult objects (no config, no poses)
        ds_results = []
        for d in data.get("datasets", []):
            stub_config = DatasetConfig(
                slug=d["dataset"],
                name=d["dataset"],
                description="",
                expected_baselines=d.get("expected_baselines", {}),
                ci_gate_class=parse_ci_gate_class(d.get("ci_gate_class", {}) or {}),
                ci_ranking_status=str(d.get("ci_ranking_status", "") or ""),
                ci_election_objective=str(d.get("ci_election_objective", "") or ""),
                structural_states=d.get("structural_states", ["holo"]),
            )
            dr = DatasetResult(
                config=stub_config,
                tier=d["tier"],
                metrics=d.get("metrics", {}),
                ci_95={k: tuple(v) for k, v in d.get("ci_95", {}).items()},  # type: ignore[misc]
                regression_flags=d.get("regression_flags", {}),
                timestamp=d.get("timestamp", ""),
                git_sha=d.get("git_sha", ""),
                host=d.get("host", ""),
                duration_seconds=d.get("duration_seconds", 0.0),
                dry_run=bool(d.get("dry_run", False)),
                metrics_note=str(d.get("metrics_note", "") or ""),
                grand_summary=d.get("grand_summary", {}) or {},
                entry_errors=d.get("entry_errors", {}) or {},
                output_dir=d.get("output_dir", ""),
            )
            ds_results.append(dr)
        return cls(
            datasets=ds_results,
            generated_at=data.get("generated_at", ""),
            git_sha=data.get("git_sha", ""),
            host=data.get("host", ""),
            runner_info=data.get("runner_info", {}),
        )


# ---------------------------------------------------------------------------
# Helper: Git SHA + env info
# ---------------------------------------------------------------------------


def _git_sha(repo_root: Optional[Path] = None) -> str:
    try:
        r = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True,
            cwd=repo_root or Path.cwd(),
            timeout=5,
        )
        return r.stdout.strip() if r.returncode == 0 else "unknown"
    except Exception:
        return "unknown"


def _runner_info() -> Dict[str, str]:
    return {
        "python": sys.version.split()[0],
        "platform": sys.platform,
        "cpu_count": str(os.cpu_count() or 1),
        "flexaidds_version": _flexaidds_version(),
    }


def _flexaidds_version() -> str:
    try:
        import importlib.metadata
        return importlib.metadata.version("flexaidds")
    except Exception:
        try:
            from flexaidds import __version__
            return __version__
        except Exception:
            return "unknown"


# ---------------------------------------------------------------------------
# MPI / multiprocessing helpers
# ---------------------------------------------------------------------------


def _mpi_context():
    """Fail closed if independent processes would otherwise all act as root."""
    try:
        from mpi4py import MPI
    except ImportError as exc:
        raise ProtocolError("Distributed execution requires mpi4py") from exc
    comm = MPI.COMM_WORLD
    return comm.Get_rank(), comm.Get_size(), comm.Get_rank() == 0, comm


def _split_targets(targets: List[Any], rank: int, size: int) -> List[Any]:
    """Distribute any list of work items across MPI ranks (round-robin).
    Works for str target_ids or (target_id, state) tuples.
    """
    return [t for i, t in enumerate(targets) if i % size == rank]


# ---------------------------------------------------------------------------
# EntryTaskManager — the Master coordinator for individual dataset entries
# ---------------------------------------------------------------------------

class EntryTaskManager:
    """Master manager that automates allocation of individual dataset entries
    (target + structural state) to workers.

    Responsibilities:
    - Owns the queue of fine-grained work items (per-entry).
    - Dispatches to local workers (ThreadPoolExecutor today; easy to extend to ProcessPool or MPI master-worker).
    - Tracks completion for resource accounting and resume.
    - Provides a clean hook for future dynamic resource management (CPU pinning, memory-aware scheduling, heterogeneous target costs, etc.).

    This is the central automation the user requested for "how a master datasetrunner manager manages the allocation of resources for individual entries/workers to work together in parallel."
    """

    def __init__(
        self,
        work_items: List[Tuple[str, str]],
        n_workers: int = 1,
        omp_threads: int = 4,
        mpi_comm: Any = None,
        mpi_rank: int = 0,
        mpi_size: int = 1,
        mpi_root: bool = True,
        cost_hints: Optional[Dict[str, float]] = None,
    ):
        self.work_items = list(work_items)
        self.n_workers = max(1, int(n_workers))
        self.omp_threads = max(1, int(omp_threads))
        self.completed: List[Tuple[str, str, List[PoseScore], float, str]] = []

        # MPI context for stronger master-worker mode
        self._mpi_comm = mpi_comm
        self._mpi_rank = mpi_rank
        self._mpi_size = mpi_size
        self._mpi_root = mpi_root

        # Cost-aware scheduling hints (target_state -> estimated cost, e.g. from previous manifest)
        self.cost_hints = cost_hints or {}

        # Apply cost-aware ordering immediately if hints provided (cheaper first)
        if self.cost_hints:
            def _cost_key(item):
                key = f"{item[0]}_{item[1]}"
                return self.cost_hints.get(key, 999999.0)
            self.work_items.sort(key=_cost_key)

    @classmethod
    def load_cost_hints_from_manifest(cls, manifest_path: Union[str, Path]) -> Dict[str, float]:
        """Load per-entry cost hints from a previous _entry_manifest.json (timings section)."""
        p = Path(manifest_path)
        if not p.is_file():
            return {}
        try:
            data = json.loads(p.read_text())
            timings = data.get("timings", {}).get("per_entry_cost_cpu_seconds", {})
            # Also fall back to wall time if cost not present
            if not timings:
                timings = data.get("timings", {}).get("per_entry_wall_seconds", {})
            return {k: float(v) for k, v in timings.items()}
        except Exception:
            return {}

    def run(
        self,
        processor: Callable[[Tuple[str, str]], Tuple[str, str, List[PoseScore], float, str]],
    ) -> List[Tuple[str, str, List[PoseScore], float, str]]:
        """Execute all work items using the processor function.

        Dispatch strategy (in priority order):
        1. MPI multi-rank: dynamic master-worker (root farms tasks on demand).
        2. Local parallel: ThreadPoolExecutor with per-future exception isolation.
        3. Serial: simple loop (n_workers=1 or single item).

        Cost-aware ordering is applied in __init__ when hints are provided.
        """
        if self.cost_hints and (self._mpi_root or self._mpi_size <= 1):
            logger.info(
                "EntryTaskManager: cost-aware scheduling enabled (%d hints loaded)",
                len(self.cost_hints),
            )

        if self._mpi_size > 1 and self._mpi_comm is not None:
            return self._run_mpi_master_worker(processor)

        if not self.work_items:
            return []

        if self.n_workers <= 1 or len(self.work_items) == 1:
            for item in self.work_items:
                res = processor(item)
                self.completed.append(res)
            return list(self.completed)

        logger.info(
            "EntryTaskManager: dispatching %d entries across %d workers "
            "(OMP_NUM_THREADS=%d)",
            len(self.work_items), self.n_workers, self.omp_threads,
        )
        with ThreadPoolExecutor(max_workers=self.n_workers) as pool:
            future_to_item = {
                pool.submit(processor, item): item for item in self.work_items
            }
            for future in as_completed(future_to_item):
                try:
                    res = future.result()
                    self.completed.append(res)
                except Exception as exc:
                    item = future_to_item[future]
                    tid, st = item
                    logger.error("Worker exception on %s/%s: %s", tid, st, exc)
                    self.completed.append((tid, st, [], 0.0, str(exc)))

        return list(self.completed)

    def _run_mpi_master_worker(
        self,
        processor: Callable[[Tuple[str, str]], Tuple[str, str, List[PoseScore], float, str]],
    ) -> List[Tuple[str, str, List[PoseScore], float, str]]:
        """One outstanding task per rank. A result doubles as the next request.

        Every rank asks at least once, even in a fully resumed run. A stopped
        rank has already delivered its final result, so no worker can be left
        waiting for its stop while root enters the collective gather.
        """
        comm = self._mpi_comm
        request_tag, task_tag = 11, 12
        if self._mpi_root:
            queue = iter(self.work_items)
            workers = set(range(1, self._mpi_size))
            while workers:
                # mpi4py defaults to ANY_SOURCE. Keep requests and results in
                # one ordered stream, and block instead of polling Iprobe.
                rank, result = comm.recv(tag=request_tag)
                if rank not in workers:
                    raise RuntimeError(f"Unexpected MPI request from rank {rank}")
                if result is not None:
                    self.completed.append(result)
                task = next(queue, None)
                comm.send(task, dest=rank, tag=task_tag)
                if task is None:
                    workers.remove(rank)
            if len(self.completed) != len(self.work_items):
                raise RuntimeError("MPI workers returned an incomplete observation set")
            return list(self.completed)

        result = None
        while True:
            comm.send((self._mpi_rank, result), dest=0, tag=request_tag)
            task = comm.recv(source=0, tag=task_tag)
            if task is None:
                return []
            try:
                result = processor(task)
            except Exception as exc:
                result = (*task, [], 0.0, f"EXCEPTION: {exc}")


class CostHistory:
    """Persistent per-entry cost model with exponential moving average (EMA).

    Tracks historical docking costs so cost-aware scheduling improves
    automatically across repeated benchmark campaigns.
    """

    def __init__(self, history_path: Union[str, Path], alpha: float = 0.3):
        self.path = Path(history_path)
        self.alpha = max(0.05, min(0.8, alpha))
        self.data: Dict[str, float] = {}
        self._load()

    def _load(self) -> None:
        if self.path.is_file():
            try:
                self.data = json.loads(self.path.read_text())
            except Exception:
                self.data = {}

    def update(self, target_costs: Dict[str, float]) -> None:
        """Update historical costs using exponential moving average."""
        for key, cost in target_costs.items():
            if key in self.data and self.data[key] > 0:
                self.data[key] = self.alpha * cost + (1 - self.alpha) * self.data[key]
            else:
                self.data[key] = cost
        self._save()

    def get_hints(self) -> Dict[str, float]:
        return dict(self.data)

    def _save(self) -> None:
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self.path.write_text(json.dumps(self.data, indent=2))
        except Exception:
            pass  # non-fatal

    @classmethod
    def for_dataset(cls, base_results_dir: Path, slug: str, tier: int) -> "CostHistory":
        history_path = base_results_dir / slug / f"tier{tier}" / ".cost_history.json"
        return cls(history_path)



# ---------------------------------------------------------------------------
# Early-termination tracking
# ---------------------------------------------------------------------------
# The GA can stop before its configured generation budget through several
# independent paths.  The engine announces each on stdout, but the runner used to
# scan stdout only for "[GRAND]" and discard the rest -- so a run that stopped at
# 14% of budget was indistinguishable in the artifact from one that ran to 2000
# generations, while METHODOLOGY §0 pins the budget at 2000 x 1000.
#
# Guard status (LIB/gaboom.cpp) -- this is the part that matters:
#   * stagnation, entropy-convergence, SEC and the H-plateau exits are all
#     guarded by `!no_sec`, and this runner sets FLEXAIDDS_NO_SEC=1 on every
#     benchmark subprocess, so they are OFF on the benchmark path.
#   * the [P5-ADAPTIVE-GEN] best-CF plateau exit is guarded ONLY by
#     `ag_patience > 0` (gaboom.cpp:927) -- it does NOT check `no_sec`, so
#     FLEXAIDDS_ADAPTIVE_GENERATIONS still fires on a benchmark run and silently
#     shortens the budget the NO_SEC switch is there to guarantee.
# Recording both the event and the governing parameters makes that visible in the
# artifact instead of only in a discarded log.
_TERMINATION_PATTERNS: Tuple[Tuple[str, "re.Pattern[str]"], ...] = (
    ("adaptive_cf_plateau", re.compile(
        r"\[P5-ADAPTIVE-GEN\] GA converged: best-CF plateau for (?P<plateau>\d+) gens "
        r"\(best_CF=(?P<best_cf>[-\d.eE+]+)\) at gen (?P<generation>\d+) .*?"
        r"max_generations=(?P<max_generations>\d+)")),
    ("h_plateau", re.compile(
        r"Early exit at gen (?P<generation>\d+): H plateau < (?P<eps>[-\d.eE+]+) "
        r"\(H_now=(?P<h_now>[-\d.eE+]+) nats, delta=(?P<delta>[-\d.eE+]+) nats\)")),
    ("cf_stagnant_gene_collapsed", re.compile(
        r"GA terminated: CF stagnant for (?P<plateau>\d+) gens "
        r"\(best_CF=(?P<best_cf>[-\d.eE+]+)\)")),
    ("entropy_convergence", re.compile(r"GA terminated early by entropy convergence")),
    ("fitness_stagnation", re.compile(r"GA terminated early by fitness stagnation")),
)

# The progress line prints `gen_id` 0-based -- a complete 2000-generation run
# emits "Generation: 0" through "Generation: 1999" (verified on a full 1gpk run).
# Every exit message above instead prints `i + 1`, i.e. 1-based. Reporting both
# conventions in one dict would make `last_generation` look one short of
# `max_generations` on a run that finished, which is precisely the false positive
# this tracking must not manufacture, so the parser normalises to 1-based.
_LAST_GENERATION_RE = re.compile(r"Generation:\s*(\d+)")


def parse_early_termination(stdout: str) -> Dict[str, Any]:
    """Extract early-termination evidence from engine stdout.

    Returns ``{"terminated_early": bool, "reason": str|None, ...}``.  ``reason`` is
    None when the GA ran its full budget.  ``last_generation`` is reported either
    way so a silent truncation is visible even if a future exit path forgets to
    announce itself, and is 1-based like ``generation``/``max_generations`` so the
    three are directly comparable.
    """
    out: Dict[str, Any] = {"terminated_early": False, "reason": None}
    if not stdout:
        return out
    for reason, pat in _TERMINATION_PATTERNS:
        m = pat.search(stdout)
        if m:
            out["terminated_early"] = True
            out["reason"] = reason
            for k, v in (m.groupdict() or {}).items():
                try:
                    out[k] = float(v) if "." in v or "e" in v.lower() else int(v)
                except (TypeError, ValueError):
                    out[k] = v
            break
    gens = _LAST_GENERATION_RE.findall(stdout)
    if gens:
        out["last_generation"] = int(gens[-1]) + 1  # 0-based print -> 1-based
    return out


def early_exit_parameters(env: Optional[Dict[str, str]] = None) -> Dict[str, Any]:
    """Governing early-termination settings, as actually seen by the engine.

    These are ``getenv``-only knobs; METHODOLOGY §0.2 classes anything read from
    the environment and written nowhere as LOST after the shell exits.  Recording
    them beside the result is what makes a completed run distinguishable from one
    that ran under different termination settings.
    """
    e = os.environ if env is None else env
    adaptive = (e.get("FLEXAIDDS_ADAPTIVE_GENERATIONS") or "").strip()
    return {
        # master switch: disables stagnation / entropy / SEC / H-plateau exits
        "FLEXAIDDS_NO_SEC": e.get("FLEXAIDDS_NO_SEC"),
        "FLEXAIDDS_BENCHMARK": e.get("FLEXAIDDS_BENCHMARK"),
        # NOT covered by NO_SEC -- see the note above
        "FLEXAIDDS_ADAPTIVE_GENERATIONS": adaptive or None,
        "FLEXAIDDS_ADAPTIVE_EPS": (e.get("FLEXAIDDS_ADAPTIVE_EPS") or "").strip() or None,
        "adaptive_bypasses_no_sec": bool(adaptive and adaptive not in ("0", "")),
        # compiled-in thresholds, recorded so the artifact is self-describing
        "compiled_stagnation_limit": 300,          # gaboom.cpp:548 STAGNATION_LIMIT
        "compiled_entropy_check_interval": 10,     # ga_constants.h:21
        "compiled_h_plateau_window": 20,           # gaboom.cpp:589 kHPlateauWindow
        "compiled_h_plateau_eps_nats": 0.001,      # gaboom.cpp:590 kHPlateauEps
    }


# ---------------------------------------------------------------------------
# DatasetRunner
# ---------------------------------------------------------------------------


class DatasetRunner:
    """Orchestrates FlexAIDdS benchmarks across datasets and compute nodes.

    Discovers dataset YAML configs, dispatches docking jobs (locally or via
    MPI), aggregates metrics, and produces structured reports.

    Args:
        datasets_dir:   Directory containing ``*.yaml`` dataset configs.
        results_dir:    Directory for output files (created if missing).
        binary:         Path to the ``FlexAID`` executable.  Auto-detected
                        from ``FLEXAIDDS_BINARY`` env var or ``$PATH`` if None.
        temperature:    Simulation temperature in Kelvin (default 300).
        n_workers:      Local worker processes for parallel target evaluation
                        (ignored when ``use_mpi=True``).
        use_mpi:        Whether to use MPI for distributed execution.
        cache_dir:      Dataset cache directory; uses ``$FLEXAIDDS_BENCHMARK_DATA``
                        env var if None.
        bootstrap_ci:   Whether to compute 95% bootstrap CIs (slower).
        n_bootstrap:    Number of bootstrap resamples.
        dry_run:        Skip actual docking; use synthetic poses for pipeline
                        smoke tests. docking_power_* is never reported as a real
                        success rate in this mode.
        repo_root:      Root of the FlexAIDdS repository (for git SHA detection).
    """

    def __init__(
        self,
        datasets_dir: Union[str, Path, None] = None,
        results_dir: Union[str, Path] = "results/benchmarks",
        binary: Optional[str] = None,
        temperature: float = 300.0,
        n_workers: int = 1,
        omp_threads: Optional[int] = None,
        use_mpi: bool = False,
        cache_dir: Optional[Union[str, Path]] = None,
        bootstrap_ci: bool = False,
        n_bootstrap: int = 5_000,
        dry_run: bool = False,
        repo_root: Optional[Union[str, Path]] = None,
        resume: bool = False,
        command_line: Optional[str] = None,
        default_conc_M: Optional[float] = None,
        entry_timeout_seconds: Optional[int] = None,
        ranking_objective: str = "cf_minus_ts",
        expected_target_manifest: Optional[Union[str, Path]] = None,
    ) -> None:
        _default_datasets = Path(__file__).resolve().parent / "datasets"
        self.datasets_dir = Path(datasets_dir) if datasets_dir is not None else _default_datasets
        self.results_dir = Path(results_dir)
        self.binary = binary or os.environ.get("FLEXAIDDS_BINARY") or "FlexAID"
        # _resolve_binary already existed and was correct -- but it was wired
        # only into the *report* (provenance), while the actual invocation used
        # the raw string. Resolve once here so the engine and the report agree.
        # It deliberately does NOT blanket-absolutise: a bare name is left for
        # PATH (subprocess ignores cwd for those), a name containing a separator
        # is made absolute, and an unfindable name is left alone so subprocess
        # raises and the liveness gate counts it.
        self.binary = self._resolve_binary()
        self.temperature = temperature
        if ranking_objective not in RANKING_OBJECTIVES:
            raise ValueError(f"Unknown ranking objective: {ranking_objective}")
        self.ranking_objective = ranking_objective
        self.expected_target_manifest = Path(expected_target_manifest).resolve() if expected_target_manifest else None
        self.n_workers = max(1, int(n_workers))
        # OMP threads per worker: explicit > env > auto (aim for 2 on M3 Pro's 5 P-cores).
        if omp_threads is None:
            env_val = os.environ.get("FLEXAIDDS_OMP_THREADS")
            omp_threads = int(env_val) if env_val else max(1, 2 if self.n_workers > 1 else 4)
        self.omp_threads = max(1, int(omp_threads))
        self.use_mpi = use_mpi
        # Same reason as DatasetConfig.data_dir: this root is joined into paths
        # handed to a subprocess running in a tmp dir. Note the fallback literal
        # is relative, so the *default* is the trap, not just a bad override.
        self.cache_dir = Path(
            cache_dir or os.environ.get("FLEXAIDDS_BENCHMARK_DATA", "benchmark_data")
        ).expanduser().resolve()
        self.do_bootstrap = bootstrap_ci
        self.n_bootstrap = n_bootstrap
        self.dry_run = dry_run
        self.repo_root = Path(repo_root) if repo_root else Path.cwd()
        self.resume = bool(resume)
        self.command_line = command_line
        self._explicit_conc = default_conc_M is not None
        self.default_conc_M = concentration(default_conc_M) if self._explicit_conc else 1.0
        # Per-entry FlexAID wall-time cap (WO-1). Explicit arg > env > 3600.
        # The DEFAULT MUST REMAIN 3600 so this knob is a no-op outside CI —
        # matching the C++ runner's --job-timeout-seconds default
        # (LIB/benchmark_datasets.cpp). Logged once here, per run, so a
        # timeout in the artifact is attributable to the cap that produced it.
        if entry_timeout_seconds is None:
            env_cap = os.environ.get("FLEXAIDDS_ENTRY_TIMEOUT_SECONDS", "").strip()
            entry_timeout_seconds = int(env_cap) if env_cap else 3600
        self.entry_timeout_seconds = int(entry_timeout_seconds)
        if self.entry_timeout_seconds <= 0:
            raise ValueError(
                f"entry_timeout_seconds must be > 0, got {self.entry_timeout_seconds}"
            )
        logger.info(
            "Per-entry FlexAID timeout: %d s "
            "(override with --entry-timeout-seconds or FLEXAIDDS_ENTRY_TIMEOUT_SECONDS)",
            self.entry_timeout_seconds,
        )
        # Pose PDBs are written by the engine into a per-ligand TemporaryDirectory
        # and destroyed when that ligand's iteration ends -- before the target
        # finishes, let alone the job.  Every question that needs coordinates
        # rather than scalars (was the search collapsed, do these poses share a
        # conformer, what ΔS did the engine actually compute) is unanswerable
        # from a run's output for that reason alone, and no workflow change can
        # fix it: the CI upload step names RESULTS_DIR, which never held a PDB.
        # Opt-in, because keeping them costs disk on every entry and the default
        # behaviour of every existing run must not change.
        self.keep_poses = os.environ.get("FLEXAIDDS_KEEP_POSES", "").strip() not in ("", "0")

        self.results_dir.mkdir(parents=True, exist_ok=True)

        if use_mpi:
            self._mpi_rank, self._mpi_size, self._mpi_root, self._mpi_comm = (
                _mpi_context()
            )
        else:
            self._mpi_rank, self._mpi_size, self._mpi_root, self._mpi_comm = (
                0, 1, True, None
            )

        # Store original requested temp for reference; effective is per-dataset
        self._requested_temperature = temperature

        # #326 liveness gate: FlexAID non-zero exits are recorded here (under a
        # lock, since entries dispatch across a local thread pool) so a crashed
        # binary can never read as "no regression". Reset per dataset run.
        self._crash_lock = threading.Lock()
        self._flexaid_crashes = 0
        # int = a real process exit/return code; None = the engine never
        # executed (exec failure) or was killed at the cap (timeout), which no
        # completed subprocess.run can produce.
        self._entry_exit_codes: Dict[str, Optional[int]] = {}
        # "target/ligand" -> cap seconds, for entries killed at the wall-time
        # cap. Keyed like _entry_exit_codes so an MPI merge is a dict update.
        # Lets the liveness reason name TIMED OUT separately from CRASHED
        # (same science verdict, different triage meaning) without changing
        # what entry_exit_codes records.
        self._entry_timeouts: Dict[str, int] = {}
        # Early-termination evidence, keyed "target/state", recorded by
        # _run_flexaid and consumed by run_dataset when it builds the
        # TargetResult.  Routed through instance state under the same lock as
        # the crash tally for the same reason: _run_flexaid returns only poses,
        # and entries dispatch across a thread pool, so there is no other way
        # for the per-entry evidence to reach the artifact.
        self._entry_early_termination: Dict[str, Dict[str, Any]] = {}
        self._entry_early_exit_params: Dict[str, Dict[str, Any]] = {}
        # Poses whose element list disagreed with the reference's.  Per
        # instance and reset per dataset, like the crash tally above it: a
        # process-global would report the previous dataset's refusals as
        # this one's, which is the misattribution this PR exists to close.
        self._element_mismatches: List[str] = []

    def _effective_temperature(self, slug: str) -> float:
        """Auto-force 298 K for ITC/thermo datasets (handoff requirement).

        Non-thermo datasets retain the configured temperature (default 300).
        Always returns the value that should be used for this run.
        """
        if slug in THERMO_DATASETS:
            return THERMO_DEFAULT_TEMP
        return self.temperature

    def _dataset_temperature(self, config: DatasetConfig) -> float:
        default = self._effective_temperature(config.slug)
        temperatures = {cs.temperature_K if cs.temperature_K is not None else default
                        for cs in config.competition_sets.values()}
        if len(temperatures) > 1:
            raise ProtocolError("Split competition sets at different temperatures into separate runs")
        temperature = next(iter(temperatures), default)
        if config.slug in THERMO_DATASETS and temperature != default:
            raise ProtocolError("Competition temperature conflicts with the ITC protocol")
        return temperature

    def _doses(self, config: DatasetConfig, target_id: str, names: List[str]) -> Dict[str, float]:
        """Resolve each set, ligand, dataset and CLI override in that order."""
        condition = config.competition_sets.get(target_id)
        if len(names) != len(set(names)):
            raise ProtocolError("Ambiguous ligand identity in one competition")
        if condition and set(names) != condition.doses.keys():
            raise ProtocolError(f"Missing or unexpected ligand in {target_id}")
        default = self.default_conc_M if config.default_conc_M is None else config.default_conc_M
        doses = {}
        for name in names:
            dose = condition.doses[name] if condition else None
            doses[name] = concentration(config.ligand_concs.get(name, default) if dose is None else dose)
        return doses

    def _grand_summary(
        self, config: DatasetConfig, target_id: str, state: str, poses: List[PoseScore],
        doses: Dict[str, float], temperature: float,
    ) -> Dict[str, Dict[str, Any]]:
        if self.dry_run:
            return {}
        required = (bool(config.competition_sets or config.ligand_concs) or len(doses) > 1
                    or self._explicit_conc or config.default_conc_M is not None)
        return grand_summary(target_id, state, poses, doses, temperature,
                             config.competition_sets.get(target_id), required)

    def _resolve_binary(self) -> str:
        """Return resolved absolute path to FlexAID binary when possible."""
        import shutil
        b = self.binary
        if os.path.isabs(b) and os.path.isfile(b):
            return str(Path(b).resolve())
        found = shutil.which(b)
        if found and os.path.isfile(found):
            return str(Path(found).resolve())
        return b

    # ------------------------------------------------------------------
    # Dataset discovery
    # ------------------------------------------------------------------

    def discover_datasets(self) -> List[DatasetConfig]:
        """Discover and load all ``*.yaml`` configs from ``datasets_dir``.

        Returns:
            List of :class:`DatasetConfig` objects sorted by benchmark order,
            then slug.
        """
        if not self.datasets_dir.is_dir():
            logger.warning("datasets_dir does not exist: %s", self.datasets_dir)
            return []

        configs: List[DatasetConfig] = []
        for yaml_path in sorted(self.datasets_dir.glob("*.yaml")):
            try:
                cfg = DatasetConfig.from_yaml(yaml_path)
                if cfg.data_dir is None:
                    cfg.data_dir = self.cache_dir / cfg.slug
                configs.append(cfg)
                logger.debug("Loaded dataset config: %s (%d targets)",
                             cfg.slug, len(cfg.targets))
            except Exception as exc:
                raise ProtocolError(f"Failed to load {yaml_path}: {exc}") from exc

        return sorted(configs, key=lambda cfg: (cfg.benchmark_order, cfg.slug))

    def load_dataset_config(self, yaml_path: Union[str, Path]) -> DatasetConfig:
        """Load a single dataset config from an explicit path."""
        cfg = DatasetConfig.from_yaml(Path(yaml_path))
        if cfg.data_dir is None:
            cfg.data_dir = self.cache_dir / cfg.slug
        return cfg

    # ------------------------------------------------------------------
    # Core docking dispatch
    # ------------------------------------------------------------------

    def _resolve_entry_paths(
        self,
        config: DatasetConfig,
        target_id: str,
        state: str,
    ) -> Tuple[Optional[Path], List[Path]]:
        """Locate receptor PDB and ligand files for a benchmark entry."""
        if config.data_dir is None:
            return None, []
        condition = config.competition_sets.get(target_id)
        receptor_id = condition.receptor if condition else target_id
        receptor, ligands = resolve_benchmark_paths(
            config.slug, config.data_dir, receptor_id, state
        )
        if condition:
            # A receptor may host several sets. Select exactly the declared
            # competitors, even if the folder also has a named native ligand.
            folder = config.data_dir / receptor_id
            if not folder.is_dir():
                folder = config.data_dir / receptor_id.upper()
            if receptor is None:
                receptor = next((p for p in (
                    folder / f"{receptor_id}_{state}.pdb",
                    folder / f"{receptor_id}.pdb", folder / "receptor.pdb",
                ) if p.is_file()), None)
            ligands = [folder / f"{name}.{ext}" for name in condition.doses
                       for ext in ("mol2", "sdf") if (folder / f"{name}.{ext}").is_file()]
        if receptor is None:
            logger.warning(
                "No receptor found for %s (%s) in %s",
                target_id, state, config.data_dir,
            )
        return receptor, ligands

    def _dock_target(
        self,
        target_id: str,
        receptor_path: Path,
        ligand_paths: List[Path],
        structural_state: str = "holo",
        with_entropy: bool = True,
        conc_M: float = 1.0,
        protocol: Optional[EngineProtocol] = None,
    ) -> List[PoseScore]:
        """Run FlexAIDdS on one target and return scored poses.

        In dry-run mode, returns synthetic poses for framework testing.

        Args:
            target_id:        Target identifier.
            receptor_path:    Receptor PDB file.
            ligand_paths:     Ligand files (Mol2 or SDF).
            structural_state: Receptor structural state.
            with_entropy:     Include TΔS correction.

        Returns:
            List of :class:`PoseScore` objects.
        """
        if self.dry_run:
            return self._synthetic_poses(
                target_id, ligand_paths, structural_state, self.ranking_objective,
                getattr(self, "_checkpoint_protocol", {}).get("temperature", self.temperature),
            )

        # The per-entry dispatcher persists exceptions as failed observations.
        # Do not erase a protocol mismatch by treating it as an empty library.
        return self._run_flexaid(
            target_id, receptor_path, ligand_paths, structural_state,
            with_entropy, conc_M=conc_M, protocol=protocol,
        )

    def _run_flexaid(
        self,
        target_id: str,
        receptor_path: Path,
        ligand_paths: List[Path],
        structural_state: str,
        with_entropy: bool,
        conc_M: float = 1.0,
        protocol: Optional[EngineProtocol] = None,
    ) -> List[PoseScore]:
        """Invoke the FlexAID binary and parse output poses."""
        poses: List[PoseScore] = []

        protocol = protocol or EngineProtocol.resolve(self.binary, self.temperature)
        for ligand_path in ligand_paths:
            ligand_id = ligand_path.stem

            with tempfile.TemporaryDirectory(prefix=f"flexaid_{target_id}_") as tmp:
                tmp_path = Path(tmp)

                sub_env = os.environ.copy()
                launch_args = protocol.prepare(tmp_path, sub_env)
                sub_env["OMP_NUM_THREADS"] = str(self.omp_threads)
                # Disable early termination (stagnation/entropy) during benchmarking
                # so the *full* configured generation budget is always consumed.
                # Spare generations after a would-be early exit are used for
                # additional conformational search (see GABOOM no_sec + exploration boost).
                sub_env["FLEXAIDDS_NO_SEC"] = "1"
                # Signal to core that this is a benchmark run needing equal search effort
                sub_env["FLEXAIDDS_BENCHMARK"] = "1"
                # Record the governing knobs BEFORE the engine runs: a timeout or
                # exec failure below returns without ever reaching the stdout
                # parse, and those are exactly the runs whose settings we most
                # want on record.
                entry_key = f"{target_id}/{structural_state}"
                with self._crash_lock:
                    self._entry_early_exit_params[entry_key] = early_exit_parameters(sub_env)
                # Wrap ONLY the subprocess call: the exceptions here (timeout,
                # exec failure) are properties of *running the engine*. Pose
                # parsing lives below, deliberately outside this try, so an
                # OSError while reading result files is never miscounted as a
                # liveness crash — the engine ran; only the read failed.
                try:
                    # Direct CLI: <receptor> <ligand> -o prefix  (binary auto-detects files)
                    # Write outputs as flexaid_*.pdb so parser glob *.pdb catches them.
                    result = subprocess.run(
                        [self.binary, str(receptor_path), str(ligand_path), "-o", "flexaid",
                         *launch_args, "--conc", str(conc_M)],
                        capture_output=True,
                        text=True,
                        timeout=self.entry_timeout_seconds,
                        cwd=tmp_path,
                        env=sub_env,
                    )
                except subprocess.TimeoutExpired:
                    # #326 liveness: a timeout is the same class as the OSError
                    # below — the engine produced no result — and the rationale
                    # written there applies verbatim: without recording it, "the
                    # run would look like 'executed, 0 poses' (productivity)
                    # rather than 'engine did not run' (liveness)."  That fix was
                    # applied to the OSError sibling and not to this one, so a
                    # timed-out dock left NOTHING in the artifact: no crash count,
                    # no exit code, only this log line.  Record it the same way.
                    #
                    # None, not a numeric sentinel, for the same reason the
                    # OSError branch gives: subprocess encodes signal death as a
                    # negative returncode, so -1 already means "ran, killed by
                    # signal 1".  None is a value no completed subprocess.run can
                    # yield, so in entry_exit_codes it means "did not complete"
                    # and only that.
                    #
                    # The entry is ALSO recorded in _entry_timeouts with the cap
                    # that killed it, so the liveness reason can say TIMED OUT
                    # at N s rather than the unactionable "no exit code".  Same
                    # crash class and same gate verdict either way — a timeout
                    # is liveness-negative regardless of the cap.
                    with self._crash_lock:
                        self._flexaid_crashes += 1
                        self._entry_exit_codes[f"{target_id}/{ligand_id}"] = None
                        self._entry_timeouts[f"{target_id}/{ligand_id}"] = int(
                            self.entry_timeout_seconds
                        )
                    logger.error(
                        "Docking timed out: %s/%s (killed at the %d s per-entry cap)",
                        target_id, ligand_id, self.entry_timeout_seconds,
                    )
                    continue
                except OSError as exc:
                    # #326 liveness: subprocess.run itself raising (the binary is
                    # missing or not executable -> FileNotFoundError; permission
                    # denied -> PermissionError; both OSError) means the engine
                    # NEVER RAN. That is exactly the case the liveness gate is
                    # named for, yet the returncode-based counter below never
                    # sees it — the exception would otherwise be swallowed
                    # per-entry by _process_one_item and the run would look like
                    # "executed, 0 poses" (productivity) rather than "engine did
                    # not run" (liveness). Record it as a crash so gate 1 fires
                    # even when productivity is relaxed (FLEXAIDDS_BENCH_ALLOW_EMPTY)
                    # or vacuous (a dataset declaring 0 baselines). Record None,
                    # not a numeric sentinel: the engine produced no exit code at
                    # all. A value like -1 would be ambiguous — subprocess encodes
                    # signal death as a negative returncode (SIGHUP -> -1), so -1
                    # already means "ran, killed by signal 1" in the returncode
                    # branch above. None is a value no completed subprocess.run
                    # can yield, so in entry_exit_codes it means "did not execute"
                    # and only that.
                    with self._crash_lock:
                        self._flexaid_crashes += 1
                        self._entry_exit_codes[f"{target_id}/{ligand_id}"] = None
                    logger.error(
                        "FlexAID failed to execute for %s/%s: %s",
                        target_id, ligand_id, exc,
                    )
                    continue

                # The engine ran (exec succeeded); everything below is parsing
                # and is NOT under the exec try — a read error here is not a
                # liveness crash.
                if result.returncode != 0:
                    # #326 liveness: a non-zero exit is a gate failure, not
                    # a debug aside. Record it so the run is scored
                    # INCONCLUSIVE instead of silently passing on 0 poses.
                    stderr_head = (result.stderr or "").strip().splitlines()
                    stderr_head = stderr_head[0][:200] if stderr_head else ""
                    with self._crash_lock:
                        self._flexaid_crashes += 1
                        self._entry_exit_codes[f"{target_id}/{ligand_id}"] = result.returncode
                    logger.warning(
                        "FlexAID non-zero exit %d for %s/%s: %s",
                        result.returncode, target_id, ligand_id, stderr_head,
                    )
                    if result.stderr:
                        logger.debug("stderr: %s", result.stderr[:500])
                    continue
                parsed = self._parse_flexaid_output(
                    tmp_path,
                    target_id,
                    ligand_id,
                    structural_state,
                    reference_ligand=ligand_path,
                    mismatches=self._element_mismatches,
                    ranking_objective=self.ranking_objective,
                )
                # Copy the coordinates out BEFORE the with-block closes and
                # takes them.  Deliberately after the parse, so a preservation
                # failure can never cost us the scalars we already have.
                if self.keep_poses:
                    self._preserve_pose_pdbs(
                        tmp_path, target_id, ligand_id, structural_state
                    )
                # Early-termination evidence from engine stdout (otherwise discarded).
                early_term = parse_early_termination(result.stdout or "")
                with self._crash_lock:
                    self._record_early_termination(entry_key, ligand_id, early_term)
                if early_term.get("terminated_early"):
                    logger.warning(
                        "%s/%s: GA stopped early (%s) at generation %s -- the "
                        "configured budget was NOT consumed; see early_termination "
                        "in the entry artifact",
                        target_id, ligand_id, early_term.get("reason"),
                        early_term.get("generation") or early_term.get("last_generation"),
                    )
                if parsed:
                    log_z = protocol.verify(result.stdout or "", conc_M)
                    for pose in parsed:
                        if pose.temperature is not None and pose.temperature != protocol.temperature_K:
                            raise ProtocolError(
                                f"Emitted pose temperature {pose.temperature} K disagrees with "
                                f"the resolved {protocol.temperature_K} K for {target_id}/{ligand_id}"
                            )
                        # This is the verified engine T, never an assumed default.
                        pose.temperature = protocol.temperature_K
                        # Only a successful, nonempty global-ensemble witness may
                        # supply the partition used by the competitive model.
                        pose.ensemble_log_Z = log_z
                poses.extend(parsed)

        return poses

    def _early_termination_for(
        self, target_id: str, structural_state: str
    ) -> Dict[str, Dict[str, Any]]:
        """TargetResult kwargs carrying this entry's early-termination record.

        Empty dicts when nothing was recorded (dry runs, and any path where the
        engine was never invoked) -- an absent record and a clean full-budget
        run must not look alike, so nothing is synthesised here.
        """
        key = f"{target_id}/{structural_state}"
        with self._crash_lock:
            return {
                "early_termination": dict(self._entry_early_termination.get(key) or {}),
                "early_exit_params": dict(self._entry_early_exit_params.get(key) or {}),
            }

    def _record_early_termination(
        self, entry_key: str, ligand_id: str, early_term: Dict[str, Any]
    ) -> None:
        """Merge one ligand's termination evidence into the entry's record.

        Caller must hold ``self._crash_lock``.  An entry is reported as
        terminated early if ANY of its ligands did: the entry's scores are
        pooled across ligands, so one truncated ligand is enough to make the
        entry's numbers incomparable with a full-budget run.  Per-ligand detail
        is kept alongside so which one it was stays recoverable.
        """
        rec = self._entry_early_termination.setdefault(
            entry_key, {"terminated_early": False, "reason": None, "per_ligand": {}}
        )
        rec["per_ligand"][ligand_id] = early_term
        if early_term.get("terminated_early") and not rec["terminated_early"]:
            rec["terminated_early"] = True
            rec["reason"] = early_term.get("reason")
            if early_term.get("generation") is not None:
                rec["generation"] = early_term["generation"]
        last = early_term.get("last_generation")
        if isinstance(last, int):
            rec["last_generation"] = max(last, rec.get("last_generation", 0))

    def pose_pdb_dir(self, target_id: str, ligand_id: str, structural_state: str) -> Path:
        """Destination for preserved pose PDBs, ALWAYS under ``results_dir``.

        The destination root is not a detail.  ``benchmark-tier1.yml`` uploads
        exactly ``${{ env.RESULTS_DIR }}/``, so files preserved anywhere else
        survive the run, satisfy any local check, and still reach nobody --
        the same empty-artifact outcome, relocated one step later and harder to
        see.  Tests assert against this method rather than a literal path so
        that "it persists" and "CI can reach it" cannot drift apart.
        """
        safe_target = re.sub(r"[^A-Za-z0-9_.-]", "_", target_id)
        safe_ligand = re.sub(r"[^A-Za-z0-9_.-]", "_", ligand_id)
        safe_state = re.sub(r"[^A-Za-z0-9_.-]", "_", structural_state)
        return self.results_dir / "poses" / safe_target / f"{safe_ligand}_{safe_state}"

    def _preserve_pose_pdbs(
        self,
        work_dir: Path,
        target_id: str,
        ligand_id: str,
        structural_state: str,
    ) -> List[Path]:
        """Copy pose PDBs out of the engine's temp dir into ``results_dir``.

        Returns the files written.  Never raises: preserving coordinates is a
        diagnostic convenience, and it must not be able to fail a docking run
        that has already produced its scores.
        """
        copied: List[Path] = []
        try:
            sources = sorted(work_dir.glob("*.pdb"))
            if not sources:
                return copied
            dest_dir = self.pose_pdb_dir(target_id, ligand_id, structural_state)
            dest_dir.mkdir(parents=True, exist_ok=True)
            for src in sources:
                dest = dest_dir / src.name
                shutil.copy2(src, dest)
                copied.append(dest)
        except OSError as exc:
            logger.warning(
                "Could not preserve pose PDBs for %s/%s: %s",
                target_id, ligand_id, exc,
            )
        return copied

    @staticmethod
    def _parse_flexaid_output(
        work_dir: Path,
        target_id: str,
        ligand_id: str,
        structural_state: str,
        reference_ligand: Optional[Path] = None,
        mismatches: Optional[List[str]] = None,
        ranking_objective: str = "cf_minus_ts",
    ) -> List[PoseScore]:
        """Parse FlexAIDdS result PDB files from a completed docking run.

        Accepts both legacy ``REMARK CF_SCORE:`` headers and current
        ``REMARK CF=`` / ``REMARK <rmsd> RMSD to ref. structure`` output.
        Computes post-hoc RMSD vs the reference ligand when REMARK omits it.
        """
        if ranking_objective not in RANKING_OBJECTIVES:
            raise ValueError(f"Unknown ranking objective: {ranking_objective}")
        poses: List[PoseScore] = []
        pdb_files = sorted(
            p for p in work_dir.glob("*.pdb")
            if (p.name.startswith("flexaid") or p.name.startswith("FlexAID"))
            and not _is_initial_pose_file(p)
        )
        if not pdb_files:
            pdb_files = sorted(
                p for p in work_dir.glob("*.pdb") if not _is_initial_pose_file(p)
            )
        # The final numeric filename suffix is the emitted election index.
        # binding_mode is the original cluster ID in DensityPeak output and
        # can disagree with the CF-sorted order used to write these files.
        def output_index(path: Path) -> Optional[int]:
            match = re.search(r"_(\d+)\.pdb$", path.name, re.IGNORECASE)
            return int(match.group(1)) if match else None

        pdb_files.sort(key=lambda path: (
            output_index(path) if output_index(path) is not None else math.inf,
            path.name,
        ))

        # A contaminated reference is a refusal, not a docking failure, and it
        # must not reach the caller's broad `except Exception` looking like one.
        # Without this the raise escapes the per-file try below, degrades to
        # "this target produced nothing", and is indistinguishable from bad
        # docking -- the exact shape #366 exists to remove.
        ref_coords = None
        ref_elements = None
        if reference_ligand:
            try:
                ref_coords, ref_elements = _reference_ligand_atoms(
                    reference_ligand)
            except ValueError as exc:
                logger.warning(
                    "Reference ligand refused for %s/%s: %s  No RMSD will be "
                    "computed for this target; it is scored as a miss.  This "
                    "is a REFERENCE FILE problem, not a docking result.",
                    target_id, ligand_id, exc,
                )

        for rank, pdb_path in enumerate(pdb_files, start=1):
            rmsds: Dict[str, float] = {}
            enthalpy_score: Optional[float] = None
            entropy_correction = 0.0
            entropy: Optional[float] = None
            temperature: Optional[float] = None
            ensemble_mean_energy: Optional[float] = None
            ensemble_free_energy: Optional[float] = None
            generator_score: Optional[float] = None
            emitted_total_score: Optional[float] = None
            grand_log_z: Optional[float] = None
            emitted_index = output_index(pdb_path)
            generator_rank = emitted_index + 1 if emitted_index is not None else rank
            binding_mode_id: Optional[int] = None
            is_active = False
            exp_affinity: Optional[float] = None

            try:
                lines = pdb_path.read_text().splitlines()
                for line in lines:
                    if not line.startswith("REMARK"):
                        continue
                    record_rmsd(line, rmsds)
                    if "CF_SCORE:" in line:
                        enthalpy_score = _parse_remark_float(line, "CF_SCORE:")
                    elif "ENTROPY:" in line:
                        entropy = _parse_remark_float(line, "ENTROPY:")
                    elif "TOTAL_SCORE:" in line:
                        emitted_total_score = _parse_remark_float(line, "TOTAL_SCORE:")
                    elif "EXP_AFFINITY:" in line:
                        exp_affinity = _parse_remark_float(line, "EXP_AFFINITY:")
                    elif "ACTIVE:1" in line:
                        is_active = True
                    elif re.match(r"REMARK\s+binding_mode\s*=", line):
                        binding_mode_id = int(line.split("=", 1)[1].strip())
                    elif "ENSEMBLE_LOG_Z:" in line or "GRAND_LOG_Z:" in line:
                        grand_log_z = float(line.split(":")[-1].strip())
                        if not math.isfinite(grand_log_z):
                            raise ValueError("Invalid ensemble log_Z")
                    else:
                        cf = _CF_REMARK_RE.match(line)
                        if cf:
                            enthalpy_score = float(cf.group(1))
                        for label in ("entropy", "temperature", "enthalpy", "proxy_free_energy", "free_energy", "soft_beta_G"):
                            match = re.match(rf"REMARK\s+{label}\s*=\s*(\S*)", line)
                            if match:
                                value = float(match.group(1))
                                if label not in {"entropy", "temperature"} and not math.isfinite(value):
                                    raise ValueError(f"Nonfinite {label} in pose")
                                if label == "entropy":
                                    entropy = value
                                elif label == "temperature":
                                    if temperature is not None and value != temperature:
                                        raise ValueError("Contradictory emitted temperatures")
                                    temperature = value
                                elif label == "enthalpy":
                                    ensemble_mean_energy = value
                                elif label in {"free_energy", "proxy_free_energy"}:
                                    ensemble_free_energy = value
                                else:
                                    generator_score = value

                # The CI diagnostic is positional. Hungarian and graph values
                # are retained separately and never substituted for this gate.
                rmsd = rmsds.get("rmsd_raw", rmsds.get("legacy", -1.0))
                if rmsd < 0.0 and ref_coords is not None:
                    rmsd = _pose_rmsd_vs_reference(
                        pdb_path, ref_coords, ref_elements, mismatches)
                    if rmsd >= 0.0:
                        rmsds["rmsd_raw"] = rmsd

            except Exception as exc:
                raise ValueError(f"Invalid pose metadata in {pdb_path}: {exc}") from exc

            # S is emitted in score units / K. A nonzero S without its own
            # emitted T has no dimensionally valid correction; never borrow
            # the CLI default or silently drop that pose from the election.
            if enthalpy_score is None or not math.isfinite(enthalpy_score):
                raise ValueError(f"Missing or nonfinite CF score in {pdb_path}")
            if entropy is not None and not math.isfinite(entropy):
                raise ValueError(f"Nonfinite entropy in {pdb_path}")
            if temperature is not None and (not math.isfinite(temperature) or temperature <= 0):
                raise ValueError(f"Invalid emitted temperature in {pdb_path}")
            if entropy and temperature is None:
                raise ValueError(f"Nonzero entropy without emitted temperature in {pdb_path}")
            entropy_correction = (entropy or 0.0) * (temperature or 0.0)
            subtraction = (entropy or 0.0) if ranking_objective == "legacy_cf_minus_s" else entropy_correction
            total_score = enthalpy_score - subtraction
            if not math.isfinite(total_score):
                raise ValueError(f"Nonfinite reranking score in {pdb_path}")

            poses.append(
                PoseScore(
                    target_id=target_id,
                    ligand_id=ligand_id,
                    pose_rank=generator_rank,
                    rmsd=rmsd,
                    rmsd_raw=rmsds.get("rmsd_raw"),
                    rmsd_hungarian=rmsds.get("rmsd_hungarian"),
                    rmsd_symmcorr=rmsds.get("rmsd_symmcorr"),
                    enthalpy_score=enthalpy_score,
                    entropy_correction=entropy_correction,
                    total_score=total_score,
                    is_active=is_active,
                    exp_affinity=exp_affinity,
                    structural_state=structural_state,
                    entropy=entropy,
                    temperature=temperature,
                    ensemble_mean_energy=ensemble_mean_energy,
                    ensemble_free_energy=ensemble_free_energy,
                    generator_score=generator_score,
                    emitted_total_score=emitted_total_score,
                    ensemble_log_Z=grand_log_z,
                    ranking_objective=ranking_objective,
                    binding_mode_id=binding_mode_id,
                )
            )

        return poses

    @staticmethod
    def _synthetic_poses(
        target_id: str,
        ligand_paths: List[Path],
        structural_state: str,
        ranking_objective: str = "cf_minus_ts",
        temperature: float = 300.0,
    ) -> List[PoseScore]:
        """Generate synthetic poses for dry-run / framework testing."""
        import random
        rng = random.Random(hash(target_id) & 0xFFFFFFFF)
        poses: List[PoseScore] = []
        for lig_path in ligand_paths:
            ligand_id = lig_path.stem
            for rank in range(1, 6):
                enthalpy = rng.uniform(-12, -4)
                entropy = rng.uniform(0.5, 3.0)
                total = enthalpy - (entropy / temperature if ranking_objective == "legacy_cf_minus_s" else entropy)
                # Synthetic near-native pose at rank 2 sometimes
                rmsd = rng.uniform(0.5, 1.5) if rank == 2 else rng.uniform(1.0, 5.0)
                poses.append(
                    PoseScore(
                        target_id=target_id,
                        ligand_id=ligand_id,
                        pose_rank=rank,
                        rmsd=rmsd,
                        enthalpy_score=enthalpy,
                        entropy_correction=entropy,
                        total_score=total,
                        is_active=rng.random() < 0.3,
                        exp_affinity=rng.uniform(-12, -6),
                        structural_state=structural_state,
                        entropy=entropy / temperature,
                        temperature=temperature,
                        ranking_objective=ranking_objective,
                    )
                )
        return poses

    # ------------------------------------------------------------------
    # Per-dataset run
    # ------------------------------------------------------------------

    def run_dataset(
        self,
        config: DatasetConfig,
        tier: int = 2,
        metric_subset: Optional[List[str]] = None,
        structural_states: Optional[List[str]] = None,
    ) -> DatasetResult:
        """Run benchmarks for one dataset.

        Now uses automated per-entry (per-target) saving and processing.
        Individual TargetResult files are written atomically as soon as each
        (target, structural_state) finishes. This enables resume and fine-grained
        progress / resource monitoring.

        A lightweight EntryTaskManager (see below) coordinates the work items.
        """
        t0 = time.monotonic()
        states = structural_states or config.structural_states
        scheduled_items = config.execution_work_items(tier)
        if config._uses_crossdock_catalog(tier):
            scheduled_items = [(tid, st) for tid, st in scheduled_items if st in states]
        else:
            scheduled_items = [(tid, st) for tid in config.scheduled_targets(tier) for st in states]
        if not scheduled_items:
            raise ProtocolError(f"Dataset {config.slug} scheduled no observations for tier {tier}")
        if len(set(scheduled_items)) != len(scheduled_items):
            raise ValueError("Duplicate scheduled observation identities")
        scheduled_targets = list(dict.fromkeys(tid for tid, _ in scheduled_items))
        if len(scheduled_items) != len(scheduled_targets):
            raise ValueError(
                "Mixed structural states would pool distinct observations in target-level metrics; "
                "run one structural state at a time via structural_states=[state]"
            )
        targets, manifest_identity = self._expected_targets(config, scheduled_targets)
        canonical_ids = {target.casefold(): target for target in targets}
        declared_roster = ([(target, states[0]) for target in targets]
                           if manifest_identity else list(scheduled_items))
        # Fail closed before docking: a seed/YAML drift must not silently
        # evaluate a different 4-target draw against pinned sampling floors.
        assert_tier1_roster_lock(config, scheduled_targets, tier)
        assert_election_objective(
            config, getattr(self, "ranking_objective", DEFAULT_ELECTION_OBJECTIVE)
        )
        slug = config.slug
        eff_temp = self._dataset_temperature(config)
        protocol = None if self.dry_run else EngineProtocol.resolve(
            self.binary, eff_temp, config.matrix_pin_md5,
        )
        if slug in THERMO_DATASETS and eff_temp != self.temperature:
            logger.info(
                "ITC/thermo dataset %s: auto-forcing temperature=%.1f K "
                "(bulletproof per handoff; was %.1f)",
                slug, eff_temp, self.temperature,
            )

        requested_metrics = metric_subset or config.metrics or None
        if slug in THERMO_DATASETS:
            # Strictly limit to scoring + entropy_rescue (docking_power OFF for thermo)
            if requested_metrics:
                filtered = [
                    m for m in requested_metrics
                    if m in THERMO_METRICS or (m.startswith("scoring_power_") and "docking" not in m.lower())
                ]
                if set(filtered) != set(requested_metrics or []):
                    logger.info(
                        "Thermo dataset %s: restricting metrics to scoring_power_* + entropy_rescue_rate only",
                        slug,
                    )
                    requested_metrics = filtered or list(THERMO_METRICS)
            else:
                requested_metrics = list(THERMO_METRICS)

        if self.dry_run:
            # Synthetic poses must never produce docking_power success rates.
            before = list(requested_metrics) if requested_metrics is not None else None
            requested_metrics = _filter_requested_metrics_for_dry_run(requested_metrics)
            if before is not None and before != requested_metrics:
                logger.info(
                    "Dry-run: omitting docking_power_* metrics (synthetic poses are not real docking results)"
                )

        dr = DatasetResult(
            config=replace(config, structural_states=list(states)) if states != config.structural_states else config,
            tier=tier,
            targets_attempted=list(targets),
            timestamp=datetime.datetime.utcnow().isoformat() + "Z",
            git_sha=_git_sha(self.repo_root),
            host=socket.gethostname(),
            binary=self._resolve_binary(),
            temperature=eff_temp,
            full_command=getattr(self, "command_line", None) or " ".join(sys.argv),
            dry_run=bool(self.dry_run),
            metrics_note=DRY_RUN_METRICS_NOTE if self.dry_run else "",
            observation_roster=declared_roster,
            ranking_objective=self.ranking_objective,
            scheduled_observation_roster=list(scheduled_items),
            expected_target_manifest=manifest_identity,
            output_dir=str(self.results_dir.resolve()),
        )

        if not targets:
            raise ProtocolError(f"Dataset {config.slug} has no declared observations")

        self._checkpoint_protocol = self._protocol_provenance(config, tier, protocol)
        self._checkpoint_protocol["observation_roster"] = [list(item) for item in scheduled_items]
        self._checkpoint_protocol["expected_target_manifest"] = manifest_identity
        cached_results: Dict[Tuple[str, str], TargetResult] = {}
        if self.resume:
            for tid, st in scheduled_items:
                cached = self._load_target_result(config, tier, tid, st)
                if cached is not None:
                    cached_results[(tid, st)] = cached
            if cached_results:
                logger.info(
                    "Resume mode: restoring %d/%d observations and their provenance",
                    len(cached_results), len(scheduled_items)
                )

        # Build work items from catalog (large-N tier-2) or targets × states
        all_work_items: List[Tuple[str, str]] = []
        for tid, st in scheduled_items:
            if (tid, st) in cached_results:
                continue
            all_work_items.append((tid, st))

        if config._uses_crossdock_catalog(tier):
            logger.info(
                "Large-N dataset %s tier-%d: %d scheduled crossdock work items",
                config.slug, tier, len(scheduled_items),
            )

        # For stronger dynamic MPI master-worker, root sees the full remaining list.
        # Non-roots will participate as workers when the manager detects MPI.
        if self.use_mpi and self._mpi_size > 1:
            work_for_manager = all_work_items if self._mpi_root else []
        else:
            work_for_manager = _split_targets(all_work_items, self._mpi_rank, self._mpi_size)

        logger.info(
            "[rank %d/%d] Dataset %s: preparing %d work items for EntryTaskManager (dynamic MPI master-worker when applicable)",
            self._mpi_rank, self._mpi_size, config.slug, len(work_for_manager),
        )

        # Master entry manager — with MPI context + persistent CostHistory (EMA)
        cost_hints = {}
        cost_history = None
        try:
            cost_history = CostHistory.for_dataset(self.results_dir, config.slug, tier)
            cost_hints = cost_history.get_hints()

            # Also layer in fresh manifest costs on resume (they take precedence)
            if self.resume:
                prev_manifest = self._entry_results_dir(config, tier) / "_entry_manifest.json"
                fresh = EntryTaskManager.load_cost_hints_from_manifest(prev_manifest)
                cost_hints.update(fresh)
        except Exception:
            pass

        entry_manager = EntryTaskManager(
            work_items=work_for_manager,
            n_workers=self.n_workers if self._mpi_size == 1 else 1,
            omp_threads=self.omp_threads,
            mpi_comm=self._mpi_comm,
            mpi_rank=self._mpi_rank,
            mpi_size=self._mpi_size,
            mpi_root=self._mpi_root,
            cost_hints=cost_hints,
        )

        # Only root contributes cached observations to MPI aggregation. The
        # cache is shared, so adding it on every rank would multiply evidence.
        restored = cached_results if self._mpi_root else {}
        all_poses: List[PoseScore] = []
        completed_targets: set[str] = set()
        failed_targets: set[str] = set()

        # #326: reset per-dataset FlexAID crash tally before this run's entries.
        with self._crash_lock:
            self._flexaid_crashes = 0
            self._entry_exit_codes = {}
            self._entry_timeouts = {}
            self._entry_early_termination = {}
            self._entry_early_exit_params = {}
            self._element_mismatches = []

        for (tid, st), cached in restored.items():
            self._entry_exit_codes.update(cached.entry_exit_codes)
            self._entry_timeouts.update(cached.entry_timeouts)
            if cached.early_termination:
                self._entry_early_termination[f"{tid}/{st}"] = cached.early_termination
            if cached.early_exit_params:
                self._entry_early_exit_params[f"{tid}/{st}"] = cached.early_exit_params
        self._flexaid_crashes = len(self._entry_exit_codes)

        def _process_one_item(item: Tuple[str, str]) -> Tuple[str, str, List[PoseScore], float, str]:
            """Process a single (target_id, structural_state) entry.

            All exceptions are caught and returned as an error string so that one
            bad target never kills the entire campaign (in both serial and parallel
            dispatch modes).
            """
            target_id, state = item
            t_start = time.monotonic()
            try:
                error = ""
                receptor = None
                ligands: List[Path] = []

                if config.data_dir and not self.dry_run:
                    receptor, ligands = self._resolve_entry_paths(config, target_id, state)
                    if receptor is None:
                        raise ValueError(f"No receptor found for {target_id}/{state}")
                    if not ligands:
                        raise ValueError(f"No ligand found for {target_id}/{state}")

                condition = config.competition_sets.get(target_id)
                if not ligands:
                    names = list(condition.doses) if condition else [target_id]
                    ligands = [Path(f"{name}.mol2") for name in names]
                doses = self._doses(config, target_id, [lig.stem for lig in ligands])
                poses = []
                for ligand in ligands:
                    ligand_poses = self._dock_target(
                        target_id, receptor or Path("/dev/null"), [ligand],
                        structural_state=state, conc_M=doses[ligand.stem], protocol=protocol,
                    )
                    if condition:
                        for pose in ligand_poses:
                            pose.competition_set = condition.name
                    poses.extend(ligand_poses)

                elapsed = time.monotonic() - t_start
                cost_cpu = elapsed * max(1, self.omp_threads)
                if not poses:
                    error = "No poses produced"
                summary = self._grand_summary(config, target_id, state, poses, doses, eff_temp) if poses else {}
                first_row = next(iter(summary.values()), {})
                tr = TargetResult(
                    target_id=target_id,
                    structural_state=state,
                    poses=poses,
                    duration_seconds=elapsed,
                    error=error,
                    conc_M=next(iter(doses.values())) if len(doses) == 1 else None,
                    grand_log_Z=first_row.get("log_Z") if len(summary) == 1 else None,
                    grand_xi=first_row.get("log_Xi"),
                    grand_summary=summary,
                    **self._early_termination_for(target_id, state),
                )
                self._save_target_result(tr, config, tier, cost_cpu=cost_cpu)
                return target_id, state, poses, elapsed, error

            except Exception as exc:
                elapsed = time.monotonic() - t_start
                logger.error(
                    "Unhandled exception for %s/%s: %s", target_id, state, exc,
                    exc_info=True,
                )
                error = f"EXCEPTION: {exc}"
                try:
                    self._save_target_result(TargetResult(
                        target_id=target_id, structural_state=state, poses=[],
                        duration_seconds=elapsed, error=error,
                        **self._early_termination_for(target_id, state),
                    ), config, tier, cost_cpu=elapsed * max(1, self.omp_threads))
                except Exception as save_exc:
                    logger.warning("Could not persist failed observation %s/%s: %s", target_id, state, save_exc)
                return target_id, state, [], elapsed, error

        # Dispatch via the EntryTaskManager (local ThreadPool or sequential)
        results = entry_manager.run(_process_one_item)
        newly = len(results)
        fresh_results = list(results)
        results = list(results) + [
            (tid, st, tr.poses, tr.duration_seconds, tr.error)
            for (tid, st), tr in restored.items()
        ]

        for target_id, state, poses, elapsed, error in results:
            all_poses.extend(poses)
            if error or not poses:
                failed_targets.add(target_id)
                logger.warning("Failed %s/%s: %s", target_id, state, error)
            else:
                completed_targets.add(target_id)

                if not self.dry_run and any(p.ensemble_log_Z is not None for p in poses):
                    names = list(dict.fromkeys(p.ligand_id for p in poses))
                    dr.grand_summary.update(self._grand_summary(
                        config, target_id, state, poses, self._doses(config, target_id, names), eff_temp,
                    ))

        completed = sorted(completed_targets - failed_targets)
        failed = sorted(failed_targets)

        # #326: snapshot this rank's FlexAID crash tally + count of targets
        # actually executed this run. `results` is the dispatched work list,
        # which excludes --resume checkpoints (skipped before dispatch), so it
        # is exactly "fresh work" — the denominator gates 2-3 should judge.
        with self._crash_lock:
            crashes = self._flexaid_crashes
            exit_codes = dict(self._entry_exit_codes)
            timeouts = dict(self._entry_timeouts)
            early_terms = {
                k: dict(v) for k, v in self._entry_early_termination.items()
                if v.get("terminated_early")
            }
            early_params = next(
                (dict(v) for v in self._entry_early_exit_params.values()), {}
            )
        resumed = len(cached_results)

        # Element-order refusals are scored as misses, so they must be visible
        # or a correspondence bug reads as bad docking.
        if self._element_mismatches:
            logger.warning(
                "%d pose(s) had an element list disagreeing with their "
                "reference and were scored as misses: %s%s",
                len(self._element_mismatches),
                ", ".join(
                    Path(p).name for p in self._element_mismatches[:5]),
                " ..." if len(self._element_mismatches) > 5 else "",
            )

        if early_terms:
            logger.warning(
                "%d entr%s stopped before the configured generation budget "
                "(reasons: %s). These numbers came from less search than "
                "configured and are NOT comparable with a full-budget run.",
                len(early_terms), "y" if len(early_terms) == 1 else "ies",
                ", ".join(sorted({str(v.get("reason")) for v in early_terms.values()})),
            )
            if early_params.get("adaptive_bypasses_no_sec"):
                logger.warning(
                    "FLEXAIDDS_ADAPTIVE_GENERATIONS=%s is set: the adaptive "
                    "best-CF plateau exit is NOT covered by FLEXAIDDS_NO_SEC "
                    "(gaboom.cpp:927), so the no-early-exit guarantee this "
                    "runner relies on does not hold for this run.",
                    early_params.get("FLEXAIDDS_ADAPTIVE_GENERATIONS"),
                )

        # MPI gather (still works at target granularity for final aggregation)
        if self._mpi_comm is not None:
            all_results_by_rank = self._mpi_comm.gather(
                (all_poses, completed, failed, crashes, exit_codes, timeouts,
                 newly, resumed, early_terms, early_params), root=0
            )
            if self._mpi_root:
                all_poses = []
                completed = []
                failed = []
                crashes = 0
                exit_codes = {}
                timeouts = {}
                newly = 0
                resumed = 0
                merged_early_terms: Dict[str, Dict[str, Any]] = {}
                merged_early_params: Dict[str, Any] = {}
                for (poses_i, comp_i, fail_i, crash_i, codes_i, timeouts_i,
                     newly_i, resumed_i, early_i, params_i) in (all_results_by_rank or []):
                    all_poses.extend(poses_i)
                    completed.extend(comp_i)
                    failed.extend(fail_i)
                    crashes += crash_i
                    exit_codes.update(codes_i)
                    # Timeouts are keyed per entry like exit_codes, so an
                    # update merges partitioned ranks without double-counting.
                    timeouts.update(timeouts_i or {})
                    # Keyed per entry and partitioned across ranks, like
                    # exit_codes: a dict update merges without double-counting.
                    merged_early_terms.update(early_i or {})
                    merged_early_params = merged_early_params or (params_i or {})
                    newly += newly_i
                    # `resumed` is REPLICATED, not partitioned: every rank runs
                    # _discover_completed_targets over the same shared disk, so
                    # each reports the same count. Summing would give
                    # resumed × n_ranks. Take the common value (max == that
                    # value) so the report-JSON provenance stays honest. The
                    # gate only asks `resumed == 0`, which summing preserved,
                    # but a wrong number in the artifact is the exact thing this
                    # whole change exists to prevent.
                    resumed = max(resumed, resumed_i)
                early_terms = merged_early_terms
                early_params = early_params or merged_early_params

        # Root finalizes
        if self._mpi_root:
            all_poses = [replace(pose, target_id=canonical_ids[pose.target_id.casefold()])
                         for pose in all_poses]
            completed = [canonical_ids[target.casefold()] for target in completed]
            failed = [canonical_ids[target.casefold()] for target in failed]
            failed.extend(target for target in targets if target.casefold() not in {tid.casefold() for tid in scheduled_targets})
            dr.targets_completed = completed
            dr.targets_failed = failed
            dr.entry_errors = {
                f"{tid}/{state}": error for tid, state, _, _, error in results
                if error.startswith("EXCEPTION:")
            }
            dr.flexaid_crashes = crashes
            dr.entry_exit_codes = exit_codes
            dr.entry_timeouts = timeouts
            dr.early_terminations = early_terms
            dr.early_exit_params = early_params
            dr.total_poses = len(all_poses)
            dr.newly_executed = newly
            dr.resumed = resumed
            observed = {(p.target_id, p.structural_state) for p in all_poses}
            if not observed.issubset(set(declared_roster)):
                raise ValueError("Observed poses outside the declared observation roster")
            dr.observations_completed = [item for item in declared_roster if item in observed]
            dr.observations_failed = [item for item in declared_roster if item not in observed]
            dr.checkpoint_provenance = dict(self._checkpoint_protocol)
            dr.targets_completed = sorted(set(completed) - set(failed))
            dr.targets_failed = sorted(set(failed))

            if declared_roster:
                metrics = compute_all_metrics(
                    all_poses, requested=requested_metrics, n_targets=len(targets))
                if self.dry_run:
                    # Safety net: never surface docking_power_* from synthetic poses.
                    metrics = _strip_docking_power_metrics(metrics)
                dr.metrics = metrics

                if self.do_bootstrap:
                    cis = self._compute_bootstrap_cis(all_poses, requested_metrics, declared_roster)
                    if self.dry_run:
                        cis = _strip_docking_power_metrics(cis)
                    dr.ci_95 = cis

            if not self.dry_run:
                dr.check_regressions()
            else:
                logger.info(
                    "Dry-run mode — skipping regression checks; docking_power_* omitted "
                    "(synthetic poses are not production docking rates)"
                )

            # Also write a small per-dataset manifest of individual entry status (for audit + reproducibility)
            self._write_entry_manifest(config, tier, dr.targets_completed, dr.targets_failed,
                                       observation_roster=declared_roster,
                                       scheduled_observation_roster=scheduled_items)

            # Update persistent cost history (CostHistory + EMA)
            if cost_history is not None:
                try:
                    observed_costs = {}
                    for target_id, state, poses, elapsed, error in fresh_results:
                        if not error and elapsed > 0:
                            key = f"{target_id}_{state}"
                            observed_costs[key] = elapsed * max(1, self.omp_threads)
                    if observed_costs:
                        cost_history.update(observed_costs)
                        logger.info("CostHistory updated with %d new observations", len(observed_costs))
                except Exception:
                    pass

        dr.duration_seconds = time.monotonic() - t0
        return dr

    def _compute_bootstrap_cis(
        self,
        poses: List[PoseScore],
        requested: Optional[List[str]],
        observation_roster: Optional[List[Tuple[str, str]]] = None,
    ) -> Dict[str, Tuple[float, float]]:
        """Resample declared targets, including missing-output targets.

        Each draw gets a distinct ID so repeated draws are not collapsed by
        metric grouping. Resampling poses would change both election and N.
        """
        cis: Dict[str, Tuple[float, float]] = {}
        roster = observation_roster or list(dict.fromkeys((p.target_id, p.structural_state) for p in poses))
        if not roster:
            return cis
        grouped = {item: [] for item in roster}
        for pose in poses:
            grouped[(pose.target_id, pose.structural_state)].append(pose)
        observations = list(grouped.values())

        def _flatten(sample):
            return [replace(pose, target_id=f"draw_{index}")
                    for index, bucket in enumerate(sample) for pose in bucket]

        def _rescue_fn(sample):
            return entropy_rescue_rate(_flatten(sample))

        def _dock_fn(sample):
            return docking_power(_flatten(sample), top_n=1, n_targets=len(sample))

        fns = {
            "entropy_rescue_rate": _rescue_fn,
            "docking_power_top1": _dock_fn,
        }
        for name, fn in fns.items():
            # Dry-run never bootstraps docking_power (synthetic poses ≠ real rates).
            if self.dry_run and _is_docking_power_metric(name):
                continue
            if requested is None or name in requested:
                lo, hi = bootstrap_ci(fn, observations, n_resamples=self.n_bootstrap)
                cis[name] = (lo, hi)

        return cis

    # ------------------------------------------------------------------
    # Run all datasets
    # ------------------------------------------------------------------

    def run_all(
        self,
        datasets: Optional[List[str]] = None,
        tier: int = 2,
        distributed: bool = False,
        n_nodes: int = 1,
        metric_subset: Optional[List[str]] = None,
    ) -> BenchmarkReport:
        """Run benchmarks across all (or selected) datasets.

        Args:
            datasets:      Dataset slugs to run; None = all discovered.
            tier:          Benchmark tier (1 = fast, 2 = full).
            distributed:   Enable MPI-distributed execution.
            n_nodes:       Number of MPI nodes (used for logging only; actual
                           distribution is controlled by ``mpirun``).
            metric_subset: Restrict metrics to this list.

        Returns:
            :class:`BenchmarkReport` containing all dataset results.
        """
        all_configs = self.discover_datasets()
        if datasets:
            slugs = set(datasets)
            all_configs = [c for c in all_configs if c.slug in slugs]
            missing = slugs - {c.slug for c in all_configs}
            if missing:
                raise ProtocolError("Datasets not found: " + ", ".join(sorted(missing)))

        if not all_configs:
            raise ProtocolError("No datasets to run")
        # Validate the entire requested roster before starting any engine.
        for config in all_configs:
            if not config.execution_work_items(tier):
                raise ProtocolError(f"Dataset {config.slug} scheduled no observations for tier {tier}")

        if self._mpi_root:
            logger.info(
                "DatasetRunner: %d dataset(s) · tier %d · %d MPI rank(s) · temperature=%s K (exact for best BindingMode thermo ledger)",
                len(all_configs), tier, self._mpi_size, self.temperature,
            )

        results: List[DatasetResult] = []
        for config in all_configs:
            logger.info("Running dataset: %s", config.slug)
            states = list(dict.fromkeys(config.structural_states))
            if len(states) <= 1:
                dr = self.run_dataset(config, tier=tier, metric_subset=metric_subset)
                results.append(dr)
                if self._mpi_root:
                    self._save_dataset_result(dr)
                continue

            # Each state is a separate target-level endpoint. Keep the dataset
            # slug for path resolution and give all output/checkpoint artifacts
            # a separate namespace so no state's manifest overwrites another.
            base_results_dir = self.results_dir
            try:
                for state in states:
                    if not re.fullmatch(r"[A-Za-z0-9_-]+", state):
                        raise ValueError(f"Unsafe structural state namespace: {state!r}")
                    self.results_dir = base_results_dir / "states" / state
                    self.results_dir.mkdir(parents=True, exist_ok=True)
                    state_config = replace(config, structural_states=[state])
                    dr = self.run_dataset(state_config, tier=tier, metric_subset=metric_subset)
                    results.append(dr)
                    if self._mpi_root:
                        self._save_dataset_result(dr)
            finally:
                self.results_dir = base_results_dir

        report = BenchmarkReport(
            datasets=results,
            generated_at=datetime.datetime.utcnow().isoformat() + "Z",
            git_sha=_git_sha(self.repo_root),
            host=socket.gethostname(),
            runner_info=_runner_info(),
            temperature=results[0].temperature if results else self.temperature,
            binary=results[0].binary if results else self._resolve_binary(),
            full_command=getattr(self, "command_line", None) or "",
        )
        return report

    def _save_dataset_result(self, dr: DatasetResult) -> None:
        """Write a per-dataset JSON result file as soon as it's ready.
        P3: also emit grand_summary.csv when grand canonical data present (Ξ, p_bind, concs etc).
        """
        output_dir = Path(dr.output_dir) if dr.output_dir else self.results_dir
        out_path = output_dir / f"{dr.config.slug}_tier{dr.tier}.json"
        # Install the JSON only after the companion table is durable.
        if dr.grand_summary:
            csv_path = output_dir / f"{dr.config.slug}_tier{dr.tier}_grand_summary.csv"
            rows = [row for _, row in sorted(dr.grand_summary.items())]
            tmp_csv = csv_path.with_suffix(".csv.tmp")
            with tmp_csv.open("w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            tmp_csv.replace(csv_path)
            logger.info("Grand summary saved: %s", csv_path)
        tmp_json = out_path.with_suffix(".json.tmp")
        tmp_json.write_text(json.dumps(dr.to_dict(), indent=2))
        tmp_json.replace(out_path)
        logger.info("Dataset result saved: %s", out_path)

    # ------------------------------------------------------------------
    # Per-entry (per-target) persistence — the new automated model
    # ------------------------------------------------------------------

    def _entry_results_dir(self, config: DatasetConfig, tier: int) -> Path:
        """Directory layout for individual entry results:
        results/<slug>/tier<tier>/
        """
        d = self.results_dir / config.slug / f"tier{tier}"
        d.mkdir(parents=True, exist_ok=True)
        return d

    def _target_result_path(
        self, config: DatasetConfig, tier: int, target_id: str, structural_state: str
    ) -> Path:
        safe_id = target_id.replace("/", "_")
        return self._entry_results_dir(config, tier) / f"{safe_id}_{structural_state}.json"

    def _protocol_provenance(
        self, config: DatasetConfig, tier: int, protocol: Optional[EngineProtocol] = None,
    ) -> Dict[str, Any]:
        """Identity of the observation/scorer protocol, separate from verdicts.

        Baselines may be re-evaluated without redocking. Changed inputs, engine,
        scoring objective or runtime knobs require a new result namespace.
        """
        if protocol is None and not self.dry_run:
            protocol = EngineProtocol.resolve(
                self.binary, self._dataset_temperature(config), config.matrix_pin_md5,
            )
        spec = asdict(config)
        for key in ("expected_baselines", "published_baselines", "published_source", "baseline_tolerance", "metrics"):
            spec.pop(key, None)
        environment = {key: value for key, value in os.environ.items()
                       if key.startswith(("FLEXAID", "OMP_", "CUDA_"))}
        return {
            "schema_version": CHECKPOINT_SCHEMA_VERSION,
            "dataset": config.slug,
            "tier": tier,
            "observation_roster": [list(item) for item in config.scheduled_work_items(tier)],
            "dataset_spec_sha256": hashlib.sha256(json.dumps(spec, sort_keys=True, default=str).encode()).hexdigest(),
            "runtime_environment_sha256": hashlib.sha256(json.dumps(environment, sort_keys=True).encode()).hexdigest(),
            "git_sha": _git_sha(self.repo_root),
            "binary": self._resolve_binary(),
            "binary_sha256": _file_sha256(Path(self._resolve_binary())),
            "requested_temperature": self.temperature,
            "temperature": self._dataset_temperature(config),
            "matrix_path": str(protocol.matrix_path) if protocol else None,
            "matrix_md5": protocol.matrix_md5 if protocol else None,
            "ga_seed": protocol.ga_seed if protocol else None,
            "default_conc_M": self.default_conc_M,
            "explicit_conc": self._explicit_conc,
            "ranking_objective": self.ranking_objective,
            "omp_threads": self.omp_threads,
            "scorer_source_sha256": {
                name: _file_sha256(Path(__file__).parent / name)
                for name in ("runner.py", "metrics.py", "data_paths.py", "engine_protocol.py",
                             "competition.py", "crossdock.py", "../grand_canonical.py")
            },
            "entry_timeout_seconds": self.entry_timeout_seconds,
            "dry_run": self.dry_run,
            "expected_target_manifest": self._expected_targets(config, config.scheduled_targets(tier))[1],
        }

    def _expected_targets(self, config: DatasetConfig, scheduled: List[str]) -> Tuple[List[str], Dict[str, Any]]:
        """Use an explicitly pinned manifest as N even if execution omitted rows."""
        path = self.expected_target_manifest
        if path is None:
            return list(scheduled), {}
        data = json.loads(path.read_text())
        targets = data.get("targets")
        if data.get("dataset") != config.slug or not isinstance(targets, list) or not targets:
            raise ValueError("Expected-target manifest has the wrong dataset or no target roster")
        if any(not isinstance(target, str) or not target.strip() for target in targets):
            raise ValueError("Expected-target manifest contains invalid target identities")
        normalized = {target.casefold() for target in targets}
        if len(normalized) != len(targets) or data.get("N") != len(targets):
            raise ValueError("Expected-target manifest has duplicate identities or inconsistent N")
        if len({target.casefold() for target in scheduled}) != len(scheduled):
            raise ValueError("Scheduled target identities are not unique")
        if not {target.casefold() for target in scheduled}.issubset(normalized):
            raise ValueError("Scheduled targets are outside the expected-target manifest")
        if len(config.structural_states) != 1:
            raise ValueError("A pinned target manifest requires a single declared structural state")
        codes_digest = hashlib.sha256(",".join(sorted(targets)).encode("utf-8")).hexdigest()
        if data.get("sha256_of_sorted_codes") is not None and data["sha256_of_sorted_codes"] != codes_digest:
            raise ValueError("Expected-target manifest sorted-code digest mismatch")
        return list(targets), {"path": str(path), "sha256": _file_sha256(path),
                               "sha256_of_sorted_codes": codes_digest,
                               "schema": data.get("schema"), "dataset": config.slug, "N": len(targets)}

    def _input_provenance(self, config: DatasetConfig, target_id: str, state: str) -> List[Dict[str, Any]]:
        if self.dry_run or not config.data_dir:
            return []
        receptor, ligands = self._resolve_entry_paths(config, target_id, state)
        paths = ([receptor] if receptor else []) + list(ligands)
        return [{"path": str(path.resolve()), "sha256": _file_sha256(path)} for path in paths]

    def _save_target_result(self, tr: TargetResult, config: DatasetConfig, tier: int, cost_cpu: float = 0.0) -> Path:
        """Atomic write of one TargetResult (crash-safe). Includes simple cost tracking."""
        path = self._target_result_path(config, tier, tr.target_id, tr.structural_state)
        tmp = path.with_suffix(".json.tmp")
        with self._crash_lock:
            exit_codes = {k: v for k, v in self._entry_exit_codes.items() if k.startswith(f"{tr.target_id}/")}
            timeouts = {k: v for k, v in self._entry_timeouts.items() if k.startswith(f"{tr.target_id}/")}
        payload = {
            "schema_version": CHECKPOINT_SCHEMA_VERSION,
            "provenance": {
                "protocol": getattr(self, "_checkpoint_protocol", None) or self._protocol_provenance(config, tier),
                "inputs": self._input_provenance(config, tr.target_id, tr.structural_state),
            },
            "target_id": tr.target_id,
            "structural_state": tr.structural_state,
            "duration_seconds": tr.duration_seconds,
            "cost_cpu_seconds": round(cost_cpu, 2),
            "error": tr.error,
            "poses": [p.to_dict() if hasattr(p, "to_dict") else p.__dict__ for p in tr.poses],
            "success": tr.success,
            "grand_log_Z": getattr(tr, 'grand_log_Z', None),
            "grand_xi": tr.grand_xi,
            "grand_summary": tr.grand_summary,
            "conc_M": getattr(tr, 'conc_M', 1.0),
            # Was the configured generation budget actually consumed? Recorded so a
            # truncated run cannot be mistaken for a complete one.
            "early_termination": getattr(tr, 'early_termination', {}) or {},
            "early_exit_params": getattr(tr, 'early_exit_params', {}) or {},
            "entry_exit_codes": exit_codes,
            "entry_timeouts": timeouts,
            "timestamp": datetime.datetime.utcnow().isoformat() + "Z",
        }
        tmp.write_text(json.dumps(payload, indent=2))
        os.replace(tmp, path)  # atomic on POSIX + Windows
        return path

    def _load_target_result(
        self, config: DatasetConfig, tier: int, target_id: str, structural_state: str
    ) -> Optional["TargetResult"]:
        path = self._target_result_path(config, tier, target_id, structural_state)
        if not path.is_file():
            return None
        try:
            data = json.loads(path.read_text())
            expected = {
                "protocol": getattr(self, "_checkpoint_protocol", None) or self._protocol_provenance(config, tier),
                "inputs": self._input_provenance(config, target_id, structural_state),
            }
            if data.get("schema_version") != CHECKPOINT_SCHEMA_VERSION or data.get("provenance") != expected:
                raise ValueError("checkpoint schema or input/scorer protocol differs; use a new results directory")
            if (data.get("target_id"), data.get("structural_state")) != (target_id, structural_state):
                raise ValueError("checkpoint observation identity differs from its scheduled identity")
            if not isinstance(data.get("poses"), list) or not isinstance(data.get("error"), str):
                raise ValueError("checkpoint lacks a typed observation result")
            pose_fields = {entry.name for entry in fields(PoseScore)}
            if any(not isinstance(p, dict) or set(p) != pose_fields for p in data["poses"]):
                raise ValueError("checkpoint pose schema is incomplete or incompatible")
            poses = [PoseScore(**p) for p in data["poses"]]
            identities = set()
            for pose in poses:
                if (pose.target_id, pose.structural_state) != (target_id, structural_state):
                    raise ValueError("cached pose belongs to a different observation")
                if pose.ranking_objective != self.ranking_objective:
                    raise ValueError("cached pose uses a different scoring objective")
                if not isinstance(pose.pose_rank, int) or pose.pose_rank < 1:
                    raise ValueError("invalid cached generator rank")
                identity = (pose.ligand_id, pose.pose_rank)
                if identity in identities:
                    raise ValueError("duplicate cached pose identity")
                identities.add(identity)
                if not all(math.isfinite(value) for value in (pose.rmsd, pose.enthalpy_score, pose.entropy_correction, pose.total_score)):
                    raise ValueError("cached pose contains a nonfinite score or RMSD")
                for channel in (pose.rmsd_raw, pose.rmsd_hungarian, pose.rmsd_symmcorr):
                    if channel is not None and (not math.isfinite(channel) or channel < 0):
                        raise ValueError("cached pose contains an invalid typed RMSD")
                if pose.rmsd_raw is not None and pose.rmsd != pose.rmsd_raw:
                    raise ValueError("cached positional RMSD differs from its raw measurement")
                if not self.dry_run and expected["inputs"] and pose.temperature is None:
                    raise ValueError("cached pose is missing its engine temperature")
                if (not self.dry_run and pose.temperature is not None
                        and pose.temperature != expected["protocol"]["temperature"]):
                    raise ValueError("cached pose temperature differs from the engine protocol")
                if pose.entropy is not None:
                    if not math.isfinite(pose.entropy) or (pose.entropy and pose.temperature is None):
                        raise ValueError("cached entropy lacks valid temperature provenance")
                    if pose.temperature is not None and (not math.isfinite(pose.temperature) or pose.temperature <= 0):
                        raise ValueError("cached pose has invalid temperature")
                    correction = pose.entropy * (pose.temperature or 0.0)
                    if not math.isclose(pose.entropy_correction, correction, rel_tol=1e-12, abs_tol=1e-12):
                        raise ValueError("cached T*S disagrees with emitted S and T")
                subtraction = (pose.entropy or 0.0) if self.ranking_objective == "legacy_cf_minus_s" else pose.entropy_correction
                if not math.isclose(pose.total_score, pose.enthalpy_score - subtraction, rel_tol=1e-12, abs_tol=1e-12):
                    raise ValueError("cached score disagrees with declared ranking objective")
            summary = {}
            if poses and not self.dry_run:
                inputs = expected["inputs"]
                names = ([Path(record["path"]).stem for record in inputs[1:]] if inputs
                         else list(dict.fromkeys(p.ligand_id for p in poses)))
                doses = self._doses(config, target_id, names)
                summary = self._grand_summary(config, target_id, structural_state, poses, doses,
                                              expected["protocol"]["temperature"])
                first_row = next(iter(summary.values()), {})
                if (data.get("grand_summary") != summary
                        or data.get("grand_xi") != first_row.get("log_Xi")
                        or data.get("grand_log_Z") != (first_row.get("log_Z") if len(summary) == 1 else None)
                        or data.get("conc_M") != (next(iter(doses.values())) if len(doses) == 1 else None)):
                    raise ValueError("checkpoint competition summary or dose does not match its ensembles")
            for evidence_key in ("early_termination", "early_exit_params", "entry_exit_codes", "entry_timeouts"):
                if not isinstance(data.get(evidence_key), dict):
                    raise ValueError(f"checkpoint lacks {evidence_key} provenance")
            return TargetResult(
                target_id=data["target_id"],
                structural_state=data["structural_state"],
                poses=poses,
                duration_seconds=data.get("duration_seconds", 0.0),
                error=data.get("error", ""),
                grand_log_Z=data.get("grand_log_Z"),
                conc_M=data.get("conc_M", 1.0),
                grand_xi=data.get("grand_xi"),
                grand_summary=summary,
                # Carried across resume: an entry reloaded from cache that lost
                # its termination record would read as "no record", which is the
                # exact conflation with a full-budget run this tracking exists
                # to prevent.
                early_termination=data.get("early_termination") or {},
                early_exit_params=data.get("early_exit_params") or {},
                entry_exit_codes=data["entry_exit_codes"],
                entry_timeouts=data["entry_timeouts"],
                provenance=data["provenance"],
            )
        except Exception as e:
            raise ValueError(f"Refusing unverified resume checkpoint {path}: {e}") from e

    def _discover_completed_targets(self, config: DatasetConfig, tier: int) -> set[str]:
        """Return set of target_ids that have at least one successful result for every requested state."""
        states = config.structural_states
        completed = set()
        for target_id in config.scheduled_targets(tier):
            all_states_ok = True
            for st in states:
                tr = self._load_target_result(config, tier, target_id, st)
                if not (tr and tr.success):
                    all_states_ok = False
                    break
            if all_states_ok:
                completed.add(target_id)
        return completed

    def _write_entry_manifest(
        self,
        config: DatasetConfig,
        tier: int,
        completed: List[str],
        failed: List[str],
        raw_results: Optional[List[Tuple[str, str, List[PoseScore], float, str]]] = None,
        observation_roster: Optional[List[Tuple[str, str]]] = None,
        scheduled_observation_roster: Optional[List[Tuple[str, str]]] = None,
    ) -> None:
        """Write rich per-entry manifest with timing and cost tracking.

        This is the enhanced version delivering automated per-target timing/cost
        data for manifests (audit, planning, reproducibility).
        """
        manifest_path = self._entry_results_dir(config, tier) / "_entry_manifest.json"

        # Build timing/cost data by scanning the individual result files we just wrote.
        # This is robust across MPI (each rank wrote its own) and resume runs.
        entry_dir = self._entry_results_dir(config, tier)
        per_entry: Dict[str, float] = {}
        per_entry_cost: Dict[str, float] = {}
        durations: List[float] = []
        checkpoint_files: Dict[str, str] = {}

        roster = observation_roster if observation_roster is not None else config.scheduled_work_items(tier)
        scheduled = scheduled_observation_roster if scheduled_observation_roster is not None else config.scheduled_work_items(tier)
        checkpoint_ids = {(tid.casefold(), st): tid for tid, st in scheduled}
        for tid, st in roster:
            checkpoint_id = checkpoint_ids.get((tid.casefold(), st))
            if checkpoint_id is None:
                continue
            jf = self._target_result_path(config, tier, checkpoint_id, st)
            if not jf.is_file():
                continue
            try:
                data = json.loads(jf.read_text())
                key = f"{tid}_{st}"
                checkpoint_files[key] = jf.name
                dur = float(data.get("duration_seconds", 0.0))
                cost = float(data.get("cost_cpu_seconds", dur * max(1, self.omp_threads)))
                per_entry[key] = round(dur, 2)
                per_entry_cost[key] = round(cost, 2)
                if dur > 0:
                    durations.append(dur)
            except Exception:
                continue

        # Compute summary statistics (stdlib only, no extra imports)
        n = len(durations)
        total_wall = sum(durations)
        mean = total_wall / n if n > 0 else 0.0
        median = sorted(durations)[n // 2] if n > 0 else 0.0
        p90 = sorted(durations)[int(n * 0.9)] if n > 0 else 0.0
        total_cost = sum(per_entry_cost.values())

        data = {
            "dataset": config.slug,
            "tier": tier,
            "timestamp": datetime.datetime.utcnow().isoformat() + "Z",
            "omp_threads": self.omp_threads,
            "n_workers_used": self.n_workers,
            "completed": completed,
            "failed": failed,
            "total_attempted": len({tid for tid, _ in roster}),
            "observation_roster": roster,
            "checkpoint_files": checkpoint_files,
            # --- NEW: per-target timing + cost tracking (user priority #2 first) ---
            "timings": {
                "per_entry_wall_seconds": per_entry,
                "per_entry_cost_cpu_seconds": per_entry_cost,
                "summary": {
                    "num_timed_entries": n,
                    "total_entry_wall_seconds": round(total_wall, 2),
                    "mean_entry_seconds": round(mean, 2),
                    "median_entry_seconds": round(median, 2),
                    "p90_entry_seconds": round(p90, 2),
                    "estimated_total_cost_cpu_seconds": round(total_cost, 2),
                    "cost_model": "wall_time * omp_threads (simple upper-bound CPU-second estimate)",
                },
            },
        }
        manifest_path.write_text(json.dumps(data, indent=2))
        logger.info("Per-entry manifest with timing/cost written: %s", manifest_path)

    # ------------------------------------------------------------------
    # Public convenience helpers
    # ------------------------------------------------------------------

    def run_single(
        self,
        dataset_slug: str,
        tier: int = 2,
        metric: Optional[str] = None,
    ) -> DatasetResult:
        """Run a single named dataset.

        Args:
            dataset_slug: Dataset slug (matches YAML filename stem).
            tier:         Benchmark tier.
            metric:       Run only this metric (None = all).

        Returns:
            :class:`DatasetResult`.

        Raises:
            FileNotFoundError: When the YAML config is not found.
        """
        yaml_path = self.datasets_dir / f"{dataset_slug}.yaml"
        if not yaml_path.is_file():
            raise FileNotFoundError(
                f"No config found for dataset '{dataset_slug}' at {yaml_path}"
            )
        config = self.load_dataset_config(yaml_path)
        metrics = [metric] if metric else None
        result = self.run_dataset(config, tier=tier, metric_subset=metrics)
        if self._mpi_root:
            self._save_dataset_result(result)
        return result

    def generate_report(self, results: List[DatasetResult]) -> Tuple[dict, str]:
        """Generate JSON dict and Markdown string from a list of results.

        Args:
            results: List of completed :class:`DatasetResult`.

        Returns:
            ``(json_dict, markdown_str)``
        """
        report = BenchmarkReport(
            datasets=results,
            generated_at=datetime.datetime.utcnow().isoformat() + "Z",
            git_sha=_git_sha(self.repo_root),
            host=socket.gethostname(),
            runner_info=_runner_info(),
            temperature=results[0].temperature if results else self.temperature,
            binary=results[0].binary if results else self._resolve_binary(),
            full_command=getattr(self, "command_line", None) or "",
        )
        return report.to_dict(), report.to_markdown()


# ---------------------------------------------------------------------------
# Utilities
# ---------------------------------------------------------------------------


def _parse_remark_float(line: str, key: str) -> float:
    """Extract a float value following ``key`` in a REMARK line."""
    try:
        idx = line.index(key) + len(key)
        value = float(line[idx:].split()[0])
    except (ValueError, IndexError) as exc:
        raise ValueError(f"Malformed REMARK {key}") from exc
    if not math.isfinite(value):
        raise ValueError(f"Nonfinite REMARK {key}")
    return value


def _is_initial_pose_file(pdb_path: Path) -> bool:
    """True for FlexAID's ``flexaid_INI.pdb`` starting structure.

    FlexAID writes the *input* ligand placement alongside the docked results as
    ``flexaid_INI.pdb`` (``REMARK initial structure``).  It is not a docking
    result and must never enter the pose list.

    On a self-docking benchmark the input IS the crystal pose, so this file
    scores ~0 A RMSD against the reference — measured at 0.0320 A on 1gpk, and
    identical in every sweep cell because it never depends on the search.  Two
    consequences if it is globbed in:

    * it silently drags ``mean_rmsd``/``median_rmsd`` down (1gpk F=130:
      3.841 A over the ten real poses vs 3.495 A once the 0.032 A input is
      counted as an eleventh), and the pollution is constant across cells, so
      the aggregate looks frozen while ``docking_power`` moves;
    * more seriously it is a latent FALSE POSITIVE for ``docking_power`` — a
      near-0 A entry that counts as a success whenever its score ranks inside
      top-N.  It stayed out of top-N in the runs measured so far only because
      its CF was worse than the docked poses, which is luck, not a guarantee.
    """
    return pdb_path.stem.upper().endswith("_INI")


def _reference_ligand_atoms(ligand_path: Path):
    """Heavy-atom coordinates AND elements from a reference ligand file.

    The elements are needed to type the symmetry-corrected RMSD.  Typing the
    reference with the *pose's* element list would assume the two files list
    atoms in the same order -- and #354 exists precisely because FlexAID pose
    order and SDF file order are not guaranteed to agree.
    """
    from flexaidds.benchmark import extract_ligand_atoms_from_pdb

    suffix = ligand_path.suffix.lower()
    if suffix == ".pdb":
        # Reference PDBs can carry cofactors too.  No count is available here
        # (this IS the count source), so the extractor must refuse to union
        # rather than silently merge a cofactor into the reference (#366).
        return extract_ligand_atoms_from_pdb(ligand_path)
    if suffix in {".sdf", ".mol"}:
        return _extract_ligand_atoms_from_sdf(ligand_path)
    if suffix == ".mol2":
        from flexaidds.dataset_adapters import parse_mol2_atoms

        atoms = parse_mol2_atoms(str(ligand_path))
        if not atoms:
            raise ValueError(f"No atoms in {ligand_path}")
        import numpy as np

        return (np.array([[a.x, a.y, a.z] for a in atoms], dtype=np.float64),
                [str(getattr(a, "element", "") or "").upper() for a in atoms])
    raise ValueError(f"Unsupported reference ligand format: {ligand_path}")


def _reference_ligand_coords(ligand_path: Path):
    """Coordinates only.  See :func:`_reference_ligand_atoms`."""
    return _reference_ligand_atoms(ligand_path)[0]


def _extract_ligand_atoms_from_sdf(sdf_path: Path):
    """Parse heavy-atom XYZ rows and element symbols from a V2000 SD file."""
    import numpy as np

    lines = sdf_path.read_text().splitlines()
    counts_line = None
    for i, line in enumerate(lines):
        if "V2000" in line or "V3000" in line:
            counts_line = i
            break
    if counts_line is None:
        raise ValueError(f"Cannot parse SDF atom block in {sdf_path}")

    n_atoms = int(lines[counts_line][0:3].strip())
    coords = []
    elements = []
    for line in lines[counts_line + 1: counts_line + 1 + n_atoms]:
        parts = line.split()
        if len(parts) < 4:
            continue
        element = parts[3] if len(parts) > 3 else ""
        if element.upper() == "H":
            continue
        coords.append((float(parts[0]), float(parts[1]), float(parts[2])))
        elements.append(element.upper())
    if not coords:
        raise ValueError(f"No heavy atoms in {sdf_path}")
    return np.array(coords, dtype=np.float64), elements


def _extract_ligand_coords_from_sdf(sdf_path: Path):
    """Coordinates only.  See :func:`_extract_ligand_atoms_from_sdf`."""
    return _extract_ligand_atoms_from_sdf(sdf_path)[0]


def _pose_rmsd_vs_reference(
    pose_pdb: Path, ref_coords, ref_elements=None, mismatches=None
) -> float:
    """RMSD between docked pose ligand heavy atoms and reference coordinates."""
    from flexaidds.benchmark import compute_rmsd, extract_ligand_atoms_from_pdb

    try:
        pred, pred_elements = extract_ligand_atoms_from_pdb(
            pose_pdb, expected_n_atoms=len(ref_coords))
    except ValueError:
        return -1.0
    if pred.shape != ref_coords.shape or not len(pred):
        # Do NOT truncate.  The previous behaviour trimmed both arrays to the
        # shorter length and computed an RMSD anyway, which silently compared
        # atom i of one molecule against atom i+1 of the other whenever the
        # extra atom sat at the front.  On 1mq6 that reported 6.49 A where the
        # true best-of-10 is 7.18 A -- a plausible number, in the optimistic
        # direction, indistinguishable from a measurement.  A count mismatch
        # here is a bug in selection, not a condition to work around.
        return -1.0
    try:
        # Positional, in-place gate per METHODOLOGY.md §0. The element
        # lists validate correspondence, never authorize reassignment.
        # Both element lists are read from their own file.  If they disagree,
        # the two files do not list the same atoms in the same order -- the
        # #354 correspondence bug, resurfacing on a new pair -- and every
        # number downstream is measured against a shifted correspondence.
        # Report the sentinel rather than a plausible RMSD.
        if ref_elements is not None and list(ref_elements) != list(pred_elements):
            # Fail closed, but LOUDLY.  -1.0 is the same sentinel a genuine
            # miss produces, and metrics.docking_power keeps the target in the
            # denominator either way -- so a systematic element-order
            # divergence would silently depress reported docking power with no
            # diagnostic anywhere.  A refusal nobody can see has the same shape
            # as the bug it replaced.
            logger.warning(
                "RMSD refused for %s: reference and pose list different "
                "elements (ref %s..., pose %s...).  The two files do not "
                "describe the same atoms in the same order; this target is "
                "scored as a miss and the count is reported in the run "
                "summary.",
                pose_pdb.name, list(ref_elements)[:6], list(pred_elements)[:6],
            )
            if mismatches is not None:
                mismatches.append(str(pose_pdb))
            return -1.0
        rmsd = compute_rmsd(pred, ref_coords)
        return rmsd if math.isfinite(rmsd) else -1.0
    except ValueError:
        return -1.0
