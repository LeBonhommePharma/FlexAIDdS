"""Direct-mode protocol and pose parser controls. No docking or external files."""

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from flexaidds.dataset_runner import runner as module
from flexaidds.dataset_runner.engine_protocol import ProtocolError
from flexaidds.dataset_runner.runner import DatasetConfig, DatasetRunner
from flexaidds.dataset_runner.tier1_contract import MATRIX_NAME, MATRIX_PIN_MD5


@pytest.fixture
def engine(monkeypatch, tmp_path):
    """A per-process witness matching the direct CLI, with an editable failure mode."""
    matrix = tmp_path / MATRIX_NAME
    root = Path(__file__).resolve().parents[2]
    matrix.write_bytes((root / MATRIX_NAME).read_bytes())
    fake = SimpleNamespace(calls=[], log_z={}, matrix_md5=MATRIX_PIN_MD5, matrix=matrix,
                           emit_protocol=True, pose_temperature=None, temperature=None,
                           grand_override="", returncode=0)

    def invoke(argv, *, cwd, env, **kwargs):
        config = json.loads(Path(argv[argv.index("--config") + 1]).read_text())
        temperature = config["thermodynamics"]["temperature"]
        assert env["FLEXAIDDS_REPORT_PROTOCOL"] == "1"
        assert Path(argv[argv.index("--data-dir") + 1]) == Path(env["FLEXAIDDS_DATA_DIR"]) == matrix.parent
        concentration = float(argv[argv.index("--conc") + 1])
        ligand = Path(argv[2]).stem
        fake.calls.append((ligand, concentration, temperature))
        output = ""
        if fake.emit_protocol:
            output += (f"[RUN_PROTOCOL] temperature_K={fake.temperature or temperature} "
                       f"matrix_md5={fake.matrix_md5}\n")
        if ligand in fake.log_z:
            output += (f"[GRAND] log_Z={fake.log_z[ligand]:.17g} ligand=ga-ligand n_modes=2 "
                       f"conc={concentration:.17g} temperature_K={temperature}\n")
            # The rounded display is diagnostic only.
            output += f"[GRAND] ga-ligand: log_Z={fake.log_z[ligand]:.6g} p_bind=0 dG=0\n"
        output += fake.grand_override
        (Path(cwd) / "flexaid_0.pdb").write_text(
            "REMARK CF= 1.00000\nREMARK entropy = 0.01\nREMARK RMSD: 1.5\n"
            f"REMARK temperature = {fake.pose_temperature or temperature}\nEND\n"
        )
        return SimpleNamespace(returncode=fake.returncode, stdout=output, stderr="")

    monkeypatch.setattr(module, "_git_sha", lambda *args: "synthetic")
    monkeypatch.setattr(module, "subprocess", SimpleNamespace(run=invoke))
    monkeypatch.setenv("FLEXAIDDS_DATA_DIR", str(tmp_path / "conflicting-environment"))
    fake.runner = DatasetRunner(results_dir=tmp_path / "results", binary=str(tmp_path / "FlexAID"),
                                temperature=310, omp_threads=1, n_workers=1)
    data = tmp_path / "inputs"
    receptor = data / "REC"
    receptor.mkdir(parents=True)
    (receptor / "REC.pdb").write_text("END\n")
    (receptor / "A.mol2").write_text("synthetic ligand\n")
    fake.config = DatasetConfig(slug="protocol", name="protocol", description="", data_dir=data,
                                targets=["REC"], metrics=["docking_power_top1"])
    return fake


def checkpoint(engine, target="REC", state="holo"):
    return engine.runner._target_result_path(engine.config, 2, target, state)


@pytest.mark.parametrize("slug,temperature", [("protocol", 310), ("itc187", 298)])
def test_launch_and_checkpoint_pin_actual_temperature_and_matrix(engine, slug, temperature):
    engine.config.slug = slug
    result = engine.runner.run_dataset(engine.config)
    assert result.targets_completed == ["REC"]
    assert engine.calls == [("A", 1.0, temperature)]
    assert result.temperature == temperature
    payload = json.loads(checkpoint(engine).read_text())
    protocol = payload["provenance"]["protocol"]
    assert protocol["requested_temperature"] == 310
    assert protocol["temperature"] == payload["poses"][0]["temperature"] == temperature
    assert protocol["matrix_md5"] == MATRIX_PIN_MD5
    assert Path(protocol["matrix_path"]) == engine.matrix
    assert payload["poses"][0]["total_score"] == pytest.approx(1.0 - 0.01 * temperature)
    engine.runner.resume = True
    assert engine.runner.run_dataset(engine.config).resumed == 1
    payload["poses"][0]["temperature"] = 300
    checkpoint(engine).write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="temperature differs"):
        engine.runner.run_dataset(engine.config)
    assert len(engine.calls) == 1


@pytest.mark.parametrize("attribute,value", [
    ("temperature", 300), ("pose_temperature", 300), ("matrix_md5", "0" * 32),
    ("emit_protocol", False), ("returncode", 3),
])
def test_wrong_or_failed_invocation_cannot_supply_poses(engine, attribute, value):
    setattr(engine, attribute, value)
    result = engine.runner.run_dataset(engine.config)
    assert result.targets_failed == ["REC"]
    assert result.total_poses == 0
    assert not json.loads(checkpoint(engine).read_text())["success"]


def test_matrix_and_fractional_temperature_refused_before_work(engine):
    engine.runner.temperature = 310.5
    with pytest.raises(ProtocolError, match="integer temperature"):
        engine.runner.run_dataset(engine.config)
    engine.runner.temperature = 310
    engine.matrix.write_bytes(b"wrong matrix")
    with pytest.raises(ProtocolError, match="pin mismatch"):
        engine.runner.run_dataset(engine.config)
    assert not engine.calls


def parse(tmp_path, contents):
    (tmp_path / "flexaid_0.pdb").write_text(contents + "\nEND\n")
    return DatasetRunner._parse_flexaid_output(tmp_path, "T", "L", "holo")[0]


@pytest.mark.parametrize("reverse", [False, True])
def test_rmsd_instruments_and_full_cf_are_independent_of_record_order(tmp_path, reverse):
    remarks = [
        "REMARK CF= 0.00000", "REMARK CF.app= 9.00000",
        "REMARK  3.40000 RMSD to ref. structure (no symmetry correction)",
        "REMARK rmsd_raw = 3.4",
        "REMARK  1.20000 RMSD to ref. structure     (symmetry corrected)",
        "REMARK rmsd_sym = 1.2", "REMARK rmsd_symmcorr = 1.7",
    ]
    pose = parse(tmp_path, "\n".join(reversed(remarks) if reverse else remarks))
    assert pose.rmsd == pose.rmsd_raw == 3.4
    assert pose.rmsd_hungarian == 1.2
    assert pose.rmsd_symmcorr == 1.7
    assert pose.enthalpy_score == 0.0


@pytest.mark.parametrize("text", ["", "unknown", "-1", "nan", "inf"])
def test_bad_rmsd_never_becomes_zero_or_uses_hungarian(tmp_path, text):
    pose = parse(tmp_path, f"REMARK CF= 8.00000\nREMARK RMSD: {text}\nREMARK rmsd_sym = 0.0")
    assert pose.rmsd == -1
    assert pose.rmsd_hungarian == 0.0
    assert pose.enthalpy_score == 8.0


@pytest.mark.parametrize("line", ["", "REMARK CF.app=-10", "REMARK CF= nan",
                                  "REMARK CF=1e-3oops", "REMARK CF_SCORE: oops"])
def test_missing_or_malformed_cf_refused(tmp_path, line):
    with pytest.raises(ValueError):
        parse(tmp_path, line)


def test_partial_protocol_error_keeps_run_inconclusive_after_resume(engine):
    from flexaidds.dataset_runner.cli import _benchmark_inconclusive_reasons

    engine.config.targets.append("OTHER")
    result = engine.runner.run_dataset(engine.config)
    assert result.total_poses == 1
    assert list(result.entry_errors) == ["OTHER/holo"]
    assert _benchmark_inconclusive_reasons([result])
    engine.runner.resume = True
    cached = engine.runner.run_dataset(engine.config)
    assert cached.entry_errors == result.entry_errors
    assert _benchmark_inconclusive_reasons([cached])
