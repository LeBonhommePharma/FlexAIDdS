"""Preflight, pair identity and the finite MPI request/stop protocol."""

import hashlib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from queue import Queue

import pytest

from flexaidds.dataset_runner.cli import main
from flexaidds.dataset_runner.crossdock import V2_SLUG
from flexaidds.dataset_runner.data_paths import resolve_benchmark_paths
from flexaidds.dataset_runner.engine_protocol import ProtocolError
from flexaidds.dataset_runner.runner import DatasetConfig, DatasetRunner, EntryTaskManager


def _v2():
    path = Path(__file__).resolve().parents[2] / "benchmarks/datasets/astex_nonnative_v2.yaml"
    return DatasetConfig.from_yaml(path)


def _fixture_roster(config):
    """Exercise the parser on actual CSV bytes without modifying either pin on disk."""
    roster = config.pair_roster
    return replace(roster, sha256=hashlib.sha256(roster.path.read_bytes()).hexdigest(),
                   rejected_sha256=hashlib.sha256(roster.rejected_path.read_bytes()).hexdigest())


def test_v2_identity_and_declared_state_counts_survive_scheduling(tmp_path):
    config = _v2()
    config.pair_roster = _fixture_roster(config)
    items = config.scheduled_work_items(2)
    assert items[0] == ("1G9V_1A00", "non-apo")
    assert len(items) == len(set(items)) == len(config.scheduled_targets(2)) == 1982
    assert Counter(state for _, state in items) == {"apo": 354, "non-apo": 1628}
    assert replace(config, structural_states=["apo"]).scheduled_work_items(2) == [
        item for item in items if item[1] == "apo"
    ]
    # A verified roster alone cannot validate coordinate alignment or metrics.
    runner = DatasetRunner(results_dir=tmp_path / "out", dry_run=True)
    with pytest.raises(ProtocolError, match="crossdock_success_rate_2A"):
        runner.run_dataset(config)
    assert not (runner.results_dir / V2_SLUG).exists()


@pytest.mark.parametrize("field,pin", [
    ("sha256", ""), ("sha256", "xyz"), ("sha256", "0" * 64),
    ("rejected_sha256", "0" * 64),
])
def test_v2_stale_or_missing_pin_refuses_the_whole_run(tmp_path, monkeypatch, field, pin):
    config = _v2()
    config.pair_roster = replace(_fixture_roster(config), **{field: pin})
    other = DatasetConfig(slug="other", name="other", description="", targets=["REC"])
    runner = DatasetRunner(results_dir=tmp_path, dry_run=True)
    monkeypatch.setattr(runner, "discover_datasets", lambda: [other, config])
    with pytest.raises(ProtocolError, match="SHA-256"):
        runner.run_all()
    assert not (tmp_path / "other").exists()


@pytest.mark.parametrize("row", [
    "1g9v,,non-apo", "1g9v,1g9v,apo", "1g9v,1a00,bad",
    "1g9v,1a00,non-apo\n1g9v,1a00,non-apo",
])
def test_v2_rejects_invalid_or_duplicate_pair_even_when_pinned(tmp_path, row):
    config = _v2()
    csv = tmp_path / "roster.csv"
    csv.write_text(f"ligand_pdb,target_pdb,receptor_state\n{row}\n")
    config.pair_roster = replace(_fixture_roster(config), path=csv,
                                 sha256=hashlib.sha256(csv.read_bytes()).hexdigest())
    with pytest.raises(ProtocolError, match="invalid donor|duplicate"):
        config.scheduled_work_items(2)


def test_v2_path_lookup_never_self_docks_or_guesses_the_receiver(tmp_path):
    for code in ("1A00", "1G9V"):
        folder = tmp_path / code
        folder.mkdir()
        (folder / f"{code}.pdb").write_text("END\n")
        (folder / f"{code}_ligand.sdf").write_text("synthetic ligand\n")
    receptor, ligands = resolve_benchmark_paths(V2_SLUG, tmp_path, "1G9V_1A00", "non-apo")
    assert receptor == tmp_path / "1A00/1A00.pdb"
    assert ligands == [tmp_path / "1G9V/1G9V_ligand.sdf"]
    for bad in ("1G9V", "1G9V_1G9V", "1G9V_../x"):
        assert resolve_benchmark_paths(V2_SLUG, tmp_path, bad, "non-apo") == (None, [])
    assert resolve_benchmark_paths(V2_SLUG, tmp_path, "1G9V_9ZZZ", "apo")[0] is None


def test_empty_cli_refuses_to_publish_and_never_defaults_to_the_cloud(tmp_path, monkeypatch):
    manifests = tmp_path / "manifests"
    manifests.mkdir()
    cloud = tmp_path / "cloud"
    local = tmp_path / "local"
    prefix = tmp_path / "no-results"
    monkeypatch.setenv("FLEXAIDDS_ICLOUD", str(cloud))
    monkeypatch.setenv("FLEXAIDDS_RESULTS", str(cloud / "results"))
    monkeypatch.setenv("FLEXAIDDS_LOCAL_ROOT", str(local))
    args = ["--datasets-dir", str(manifests), "--report-prefix", str(prefix), "--dry-run"]
    assert main(["--all", *args]) == 2
    (manifests / "empty.yaml").write_text("docking_mode: specialized\ntargets: []\n")
    assert main(["--dataset", "empty", *args]) == 2
    assert not prefix.with_suffix(".json").exists()
    assert not cloud.exists()
    assert (local / "working").is_dir()


@pytest.mark.parametrize("size,count", [(2, 0), (2, 1), (3, 1), (3, 11)])
def test_mpi_empty_workers_pull_tasks_and_all_receive_stop(size, count):
    # Bounded mailboxes make a missed stop or an early return a failed test.
    queues = [Queue() for _ in range(size)]
    stopped = set()

    class Comm:
        def __init__(self, rank):
            self.rank = rank

        def send(self, message, *, dest, tag):
            if message is None:
                assert dest != 0 and dest not in stopped
                stopped.add(dest)
            queues[dest].put((self.rank, tag, message))

        def recv(self, *, source=None, tag):
            rank, observed_tag, message = queues[self.rank].get(timeout=3)
            assert source is None or rank == source
            assert observed_tag == tag
            return message

    def process(item):
        if item[0] == "target-2":
            raise ValueError("controlled worker error")
        return (*item, [], 0.0, "")

    items = [(f"target-{index}", "holo") for index in range(count)]

    def run(rank):
        manager = EntryTaskManager(items if rank == 0 else [], mpi_rank=rank, mpi_size=size,
                                   mpi_comm=Comm(rank), mpi_root=rank == 0)
        return manager.run(process)

    with ThreadPoolExecutor(max_workers=size) as pool:
        primary, *others = pool.map(run, range(size))
    assert all(rows == [] for rows in others)
    assert sorted(row[:2] for row in primary) == sorted(items)
    assert sum("controlled worker error" in row[4] for row in primary) == int(count > 2)
    assert stopped == set(range(1, size))
    assert all(queue.empty() for queue in queues)
