"""Direct-mode protocol and pose parser controls. No docking or external files."""

import csv
import json
import math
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
    monkeypatch.delenv("FLEXAID_SEED", raising=False)
    matrix = tmp_path / MATRIX_NAME
    root = Path(__file__).resolve().parents[2]
    matrix.write_bytes((root / MATRIX_NAME).read_bytes())
    fake = SimpleNamespace(calls=[], log_z={}, matrix_md5=MATRIX_PIN_MD5, matrix=matrix,
                           emit_protocol=True, pose_temperature=None, temperature=None,
                           grand_override="", returncode=0, seed_witness="")

    def invoke(argv, *, cwd, env, **kwargs):
        config = json.loads(Path(argv[argv.index("--config") + 1]).read_text())
        temperature = config["thermodynamics"]["temperature"]
        fake.ga_seed = config.get("ga", {}).get("seed")
        assert env["FLEXAIDDS_REPORT_PROTOCOL"] == "1"
        assert Path(argv[argv.index("--data-dir") + 1]) == Path(env["FLEXAIDDS_DATA_DIR"]) == matrix.parent
        concentration = float(argv[argv.index("--conc") + 1])
        ligand = Path(argv[2]).stem
        fake.calls.append((ligand, concentration, temperature))
        output = ""
        if fake.emit_protocol:
            output += (f"[RUN_PROTOCOL] temperature_K={fake.temperature or temperature} "
                       f"matrix_md5={fake.matrix_md5}{fake.seed_witness}\n")
        if ligand in fake.log_z:
            output += (f"[GRAND] log_Z={fake.log_z[ligand]:.17g} ligand=ga-ligand n_modes=2 "
                       f"conc={concentration:.17g} temperature_K={temperature} claim_validity=proxy_only\n")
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


def test_shared_partition_doses_evidence_and_resume(engine):
    (engine.config.data_dir / "REC" / "B.mol2").write_text("synthetic ligand\n")
    engine.config.ligand_concs = {"B": 1e-6, "A": 1e-6}
    engine.log_z = {"A": math.log(1e8), "B": math.log(1e7)}
    result = engine.runner.run_dataset(engine.config)
    assert sorted(engine.calls) == [("A", 1e-6, 310), ("B", 1e-6, 310)]
    assert result.targets_completed == ["REC"]
    a, b = (result.grand_summary[f"REC/holo/{name}"] for name in ("A", "B"))
    assert a["p_bind_like"] == pytest.approx(100 / 111)
    assert b["p_bind_like"] == pytest.approx(10 / 111)
    assert a["log_Xi"] == b["log_Xi"] == pytest.approx(math.log(111))
    assert a["p_empty"] == pytest.approx(1 / 111)
    assert a["mean_occupancy"] == pytest.approx(110 / 111)
    assert a["log_selectivity"] == pytest.approx(math.log(10))
    assert a["log_intrinsic_selectivity"] == pytest.approx(math.log(10))
    assert a["temperature_K"] == 310
    assert a["claim_validity"] == "proxy_only"

    engine.runner._save_dataset_result(result)
    base = engine.runner.results_dir
    persisted = json.loads((base / "protocol_tier2.json").read_text())
    assert persisted["grand_summary"] == result.grand_summary
    with (base / "protocol_tier2_grand_summary.csv").open() as fh:
        records = list(csv.DictReader(fh))
    assert [row["ligand"] for row in records] == ["A", "B"]
    assert all(float(row["log_Xi"]) == a["log_Xi"] for row in records)
    cache = json.loads(checkpoint(engine).read_text())
    assert cache["grand_summary"] == result.grand_summary
    assert cache["grand_log_Z"] is None and cache["conc_M"] is None
    assert cache["grand_xi"] == a["log_Xi"]
    engine.runner.resume = True
    assert engine.runner.run_dataset(engine.config).grand_summary == result.grand_summary
    assert len(engine.calls) == 2
    cache["grand_summary"]["REC/holo/A"]["p_bind"] = 0.5
    checkpoint(engine).write_text(json.dumps(cache))
    with pytest.raises(ValueError, match="summary or dose"):
        engine.runner.run_dataset(engine.config)
    engine.config.ligand_concs["A"] = 1e-9
    with pytest.raises(ValueError, match="protocol differs"):
        engine.runner.run_dataset(engine.config)


def test_real_example_manifest_keeps_repeated_sets_separate(engine):
    manifest = Path(__file__).resolve().parents[2] / "benchmarks/datasets/competition_example.yaml"
    engine.runner.datasets_dir = manifest.parent
    engine.runner.cache_dir = engine.config.data_dir
    config = engine.runner.load_dataset_config(manifest)
    assert len(config.targets) == 3
    assert config.ligand_concs == {}
    for condition in config.competition_sets.values():
        folder = config.data_dir / condition.receptor
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "receptor.pdb").write_text("END\n")
        for name in condition.doses:
            (folder / f"{name}.mol2").write_text("synthetic ligand\n")
            engine.log_z[name] = 0.0
    engine.log_z.update(ligA_tight=math.log(1e8), ligB_weak=math.log(1e7))
    result = engine.runner.run_single(config.slug)
    assert result.targets_failed == []
    assert len(engine.calls) == len(result.grand_summary) == 7
    assert all(temperature == 298 for _, _, temperature in engine.calls)
    assert sorted(c for name, c, _ in engine.calls if name == "ligA_tight") == [1e-9, 1e-6]
    a, b = (result.grand_summary[f"example_kinase_A__set-{i}/holo/ligA_tight"] for i in (1, 2))
    assert a["p_bind"] == pytest.approx(100 / 111)
    assert b["p_bind"] == pytest.approx(0.1 / 11.1)
    assert a["log_intrinsic_selectivity"] == b["log_intrinsic_selectivity"]
    assert b["log_selectivity"] == pytest.approx(math.log(0.01))
    assert (engine.runner.results_dir / "competition_example_tier2_grand_summary.csv").is_file()


@pytest.mark.parametrize("override", [
    "", "[GRAND] ga-ligand: log_Z=1.2 p_bind=0.1\n",
    "[GRAND] log_Z=10 ligand=ga-ligand n_modes=2 conc=1e-9 temperature_K=310\n",
    "[GRAND] log_Z=10 ligand=ga-ligand n_modes=2 conc=1e-6 temperature_K=305\n",
    "[GRAND] log_Z=10 ligand=other n_modes=2 conc=1e-6 temperature_K=310\n",
    "[GRAND] log_Z=nan ligand=ga-ligand n_modes=2 conc=1e-6 temperature_K=310\n",
    "[GRAND] log_Z=10 ligand=ga-ligand n_modes=0 conc=1e-6 temperature_K=310\n",
])
def test_explicit_competition_requires_the_exact_ensemble(engine, override):
    engine.config.ligand_concs = {"A": 1e-6}
    engine.grand_override = override
    result = engine.runner.run_dataset(engine.config)
    assert result.targets_failed == ["REC"]
    assert result.entry_errors and not result.grand_summary and result.total_poses == 0


def test_incomplete_competition_cannot_renormalize_away_the_other_ligand(engine):
    (engine.config.data_dir / "REC" / "B.mol2").write_text("synthetic ligand\n")
    engine.log_z = {"A": 0.0}
    result = engine.runner.run_dataset(engine.config)
    assert result.targets_failed == ["REC"]
    assert result.total_poses == 0 and not result.grand_summary
    assert "log_Z" in result.entry_errors["REC/holo"]


def test_cli_default_dose_with_yaml_overrides_and_zero_log_z(engine, tmp_path):
    manifest = tmp_path / "protocol.yaml"
    manifest.write_text("docking_mode: specialized\nslug: protocol\ntargets: [REC]\nligand_concs: {B: 0.5}\n"
                        "ligands:\n  - {ligand_id: C, conc_M: 0.125}\n")
    config = DatasetConfig.from_yaml(manifest)
    config.data_dir = engine.config.data_dir
    for name in ("B", "C"):
        (config.data_dir / "REC" / f"{name}.mol2").write_text("synthetic ligand\n")
    engine.log_z = {name: 0.0 for name in ("A", "B", "C")}
    runner = DatasetRunner(results_dir=tmp_path / "results", binary=engine.runner.binary,
                           temperature=310, omp_threads=1, n_workers=1, default_conc_M=0.25)
    result = runner.run_dataset(config)
    assert sorted(engine.calls) == [("A", 0.25, 310), ("B", 0.5, 310), ("C", 0.125, 310)]
    assert result.grand_summary["REC/holo/A"]["p_bind"] == pytest.approx(0.25 / 1.875)


def test_dry_run_has_no_ensemble_claims(engine):
    engine.runner.dry_run = True
    result = engine.runner.run_dataset(engine.config)
    assert result.total_poses > 0
    assert result.grand_summary == {}
    assert not engine.calls


def test_reordering_competitors_preserves_probabilities_and_identity(engine, tmp_path):
    manifest = tmp_path / "protocol.yaml"
    manifest.write_text(
        "docking_mode: specialized\nslug: protocol\ncompetition_sets:\n"
        "  - receptor_id: REC\n    set_id: set1\n    site_id: pocket\n    replicate: 2\n"
        "    ligands:\n      - ligand_id: A\n      - ligand_id: B\n"
    )
    config = DatasetConfig.from_yaml(manifest)
    config.data_dir = engine.config.data_dir
    (config.data_dir / "REC" / "B.mol2").write_text("synthetic ligand\n")
    engine.log_z = {"A": -900.0, "B": 900.0}
    first = engine.runner.run_dataset(config)
    assert len(first.grand_summary) == 2
    observation = "REC__set1__site-pocket__rep-2"
    row = first.grand_summary[f"{observation}/holo/B"]
    assert row["replicate"] == "2" and row["site_id"] == "pocket"
    assert row["p_bind"] == 1.0 and row["p_empty"] == 0
    doses = config.competition_sets[observation].doses
    doses["A"] = doses.pop("A")
    second = engine.runner.run_dataset(config)
    assert second.grand_summary == first.grand_summary
    assert [call[0] for call in engine.calls] == ["A", "B", "B", "A"]


@pytest.mark.parametrize("value", ["0", "1001", ".nan", ".inf", "-1"])
def test_bad_concentration_rejected_before_dispatch(tmp_path, value):
    manifest = tmp_path / "protocol.yaml"
    manifest.write_text(f"docking_mode: specialized\nligand_concs: {{A: {value}}}\n")
    with pytest.raises(ProtocolError, match="concentration"):
        DatasetConfig.from_yaml(manifest)


@pytest.mark.parametrize("header", ["REMARK RMSD: unavailable", "REMARK RMSD:", "REMARK RMSD: nan"])
def test_missing_rmsd_recomputed_positionally_without_reassignment(tmp_path, header):
    ref = tmp_path / "ref.sdf"
    ref.write_text(
        "two carbons\nfixture\n\n"
        "  2  0  0  0  0  0  0  0  0  0999 V2000\n"
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    9.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "M  END\n"
    )
    (tmp_path / "flexaid_0.pdb").write_text(
        f"REMARK CF= 5.00000\n{header}\nREMARK rmsd_sym = 0\n"
        "HETATM    1  C   LIG A   1       9.000   0.000   0.000  1.00 20.00           C\n"
        "HETATM    2  C   LIG A   1       0.000   0.000   0.000  1.00 20.00           C\nEND\n"
    )
    pose, = DatasetRunner._parse_flexaid_output(tmp_path, "REC", "A", "holo", reference_ligand=ref)
    assert pose.rmsd == pose.rmsd_raw == 9.0
    assert pose.rmsd_hungarian == 0.0
    assert pose.rmsd_symmcorr is None


@pytest.mark.parametrize("field, value", [
    ("rmsd_raw", 0.0), ("rmsd_hungarian", -1), ("rmsd_symmcorr", float("nan")), ("temperature", None),
])
def test_resume_rejects_corrupt_instrument_channel(engine, field, value):
    engine.runner.run_dataset(engine.config)
    path = checkpoint(engine)
    cached = json.loads(path.read_text())
    cached["poses"][0][field] = value
    path.write_text(json.dumps(cached))
    engine.runner.resume = True
    with pytest.raises(ValueError, match="RMSD|temperature"):
        engine.runner.run_dataset(engine.config)


def test_failure_to_publish_competition_table_cannot_publish_success_json(engine):
    engine.log_z = {"A": 2.0}
    result = engine.runner.run_dataset(engine.config)
    base = engine.runner.results_dir
    (base / "protocol_tier2_grand_summary.csv").mkdir()
    with pytest.raises(OSError):
        engine.runner._save_dataset_result(result)
    assert not (base / "protocol_tier2.json").exists()


@pytest.mark.parametrize("requested,expected", [(12345, 12345), (2**31 + 9, 9), (0, 1)])
def test_engine_seed_verified_and_bound_to_resume(engine, monkeypatch, requested, expected):
    monkeypatch.setenv("FLEXAID_SEED", str(requested))
    monkeypatch.setenv("FLEXAIDDS_TIER1_SEED", "11")
    engine.seed_witness = f" seed={expected}"
    result = engine.runner.run_dataset(engine.config)
    assert result.targets_completed == ["REC"]
    assert result.checkpoint_provenance["ga_seed"] == engine.ga_seed == expected
    monkeypatch.setenv("FLEXAID_SEED", "54321")
    engine.runner.resume = True
    with pytest.raises(ValueError, match="protocol differs"):
        engine.runner.run_dataset(engine.config)


@pytest.mark.parametrize("witness", ["", " seed=0", " seed=1", " seed=12345 seed=12345"])
def test_missing_wrong_or_duplicate_seed_refuses_pose(engine, monkeypatch, witness):
    monkeypatch.setenv("FLEXAID_SEED", "12345")
    engine.seed_witness = witness
    result = engine.runner.run_dataset(engine.config)
    assert result.total_poses == 0 and result.targets_failed == ["REC"]
