# SPDX-License-Identifier: Apache-2.0
"""Resolve the engine inputs once and validate the direct-mode witnesses."""

from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .tier1_contract import MATRIX_NAME, MATRIX_PIN_MD5, find_matrix_file, md5_file


class ProtocolError(ValueError):
    """The engine has not produced evidence for the requested experiment."""


def engine_temperature(value: float) -> int:
    # config_parser.cpp stores thermodynamics.temperature via jint(). Never
    # write a rounded value while retaining the original one in the receipt.
    t = float(value)
    if not math.isfinite(t) or not t.is_integer() or not 0 < t <= 2**31 - 1:
        raise ProtocolError(f"Direct docking requires a positive integer temperature in K, got {value!r}")
    return int(t)


@dataclass(frozen=True)
class EngineProtocol:
    temperature_K: int
    matrix_path: Path
    matrix_md5: str
    ga_seed: Optional[int] = None

    @classmethod
    def resolve(cls, binary: str, temperature: float, pin: str = "") -> "EngineProtocol":
        matrix = find_matrix_file(binary=binary)
        if matrix is None or matrix.name != MATRIX_NAME:
            raise ProtocolError(f"Unable to resolve {MATRIX_NAME} for {binary}")
        digest = md5_file(matrix)
        expected = pin.strip().lower() or MATRIX_PIN_MD5
        if digest != expected:
            raise ProtocolError(f"Matrix pin mismatch: {matrix} md5={digest}, expected {expected}")
        # Direct-mode GB->seed is the low 31 bits of FLEXAID_SEED, with
        # zero mapped to one. The tier seed only chooses the target roster.
        raw_seed = os.environ.get("FLEXAID_SEED", "")
        seed = None
        if raw_seed:
            if not raw_seed.isascii() or not raw_seed.isdecimal() or int(raw_seed) >= 2**64:
                raise ProtocolError("FLEXAID_SEED must be an unsigned 64-bit integer")
            seed = (int(raw_seed) & 0x7fffffff) or 1
        return cls(engine_temperature(temperature), matrix, digest, seed)

    def prepare(self, work_dir: Path, env: dict[str, str]) -> list[str]:
        config = work_dir / "protocol.json"
        settings = {"thermodynamics": {"temperature": self.temperature_K}}
        if self.ga_seed is not None:
            settings["ga"] = {"seed": self.ga_seed}
        config.write_text(json.dumps(settings))
        data_dir = str(self.matrix_path.parent)
        env["FLEXAIDDS_DATA_DIR"] = data_dir
        env["FLEXAIDDS_REPORT_PROTOCOL"] = "1"
        return ["--config", str(config), "--data-dir", data_dir]

    def verify(self, stdout: str, concentration: float) -> Optional[float]:
        """Require one matching protocol and at most one typed ensemble per process.

        The direct CLI runs exactly one ligand. The generic 'ga-ligand' label
        is process-local. The other [GRAND] lines contain rounded summaries.
        """
        protocols = []
        ensembles = []
        for line in stdout.splitlines():
            tokens = line.split()
            if not tokens or tokens[0] not in ("[RUN_PROTOCOL]", "[GRAND]"):
                continue
            if tokens[0] == "[GRAND]" and not line.strip().startswith("[GRAND] log_Z="):
                continue
            pairs = [token.split("=", 1) for token in tokens[1:] if "=" in token]
            fields = dict(pairs)
            if len(fields) != len(pairs):
                raise ProtocolError(f"Duplicate keys in engine witness: {line}")
            (protocols if tokens[0] == "[RUN_PROTOCOL]" else ensembles).append(fields)
        if len(protocols) != 1:
            raise ProtocolError(f"Expected one [RUN_PROTOCOL] witness, found {len(protocols)}")
        protocol = protocols[0]
        if protocol.get("matrix_md5", "").lower() != self.matrix_md5:
            raise ProtocolError("Engine matrix_md5 differs from the pinned matrix")
        try:
            if float(protocol["temperature_K"]) != self.temperature_K:
                raise ProtocolError("Engine temperature differs from the resolved protocol")
            if self.ga_seed is not None or "seed" in protocol:
                seed = int(protocol["seed"])
                if not 0 < seed <= 0x7fffffff or (self.ga_seed is not None and seed != self.ga_seed):
                    raise ProtocolError("Engine seed differs from the resolved protocol")
            if not ensembles:
                return None
            if len(ensembles) != 1:
                raise ProtocolError("Ambiguous direct-mode ensemble log_Z")
            record = ensembles[0]
            if record["ligand"] != "ga-ligand":
                raise ProtocolError("Unexpected direct-mode ensemble identity")
            if record.get("claim_validity", "proxy_only") != "proxy_only":
                raise ProtocolError("Unexpected ensemble validity label")
            if float(record["temperature_K"]) != self.temperature_K:
                raise ProtocolError("Ensemble temperature differs from the resolved protocol")
            if float(record["conc"]) != concentration:
                raise ProtocolError("Ensemble concentration differs from the requested dose")
            log_z = float(record["log_Z"])
            if not math.isfinite(log_z) or int(record["n_modes"]) <= 0:
                raise ProtocolError("Nonfinite or empty ensemble")
            return log_z
        except ProtocolError:
            raise
        except (KeyError, ValueError) as exc:
            raise ProtocolError(f"Malformed engine witness: {exc}") from exc
