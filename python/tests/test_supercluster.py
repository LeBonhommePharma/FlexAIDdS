"""Tests for flexaidds.supercluster — super-cluster extraction module."""

import math
from itertools import permutations
from types import SimpleNamespace

import pytest

from flexaidds.supercluster import SuperCluster
from flexaidds.docking import BindingMode, BindingPopulation, Pose
from flexaidds.tencm import run_shannon_thermo_stack, FullThermoResult


# ── SuperCluster basic tests ────────────────────────────────────────────────

class TestSuperCluster:
    def test_uniform_energies_keeps_most(self):
        energies = [-10.0 + 0.1 * i for i in range(20)]
        sc = SuperCluster(energies)
        filtered = sc.filter_energies()
        # Uniform spread — should keep a substantial fraction
        assert len(filtered) >= 4
        assert len(filtered) <= len(energies)

    def test_bimodal_filters_to_dominant(self):
        # Dense cluster near -10, sparse outliers near 0
        energies = [-10.0 + 0.1 * i for i in range(30)]
        energies += [0.0, 1.0, 2.0, 3.0, 4.0]
        sc = SuperCluster(energies)
        filtered = sc.filter_energies()
        assert len(filtered) < len(energies)
        assert len(filtered) > 0

    def test_empty_input(self):
        sc = SuperCluster([])
        assert sc.n_total == 0
        assert sc.n_selected == 0
        assert sc.filter_energies() == []

    def test_single_energy(self):
        sc = SuperCluster([-5.0])
        assert sc.n_selected == 1
        assert sc.filter_energies() == [-5.0]

    def test_identical_energies(self):
        energies = [-10.0] * 20
        sc = SuperCluster(energies)
        filtered = sc.filter_energies()
        # All identical → all should be kept
        assert len(filtered) >= 4

    def test_indices_are_valid(self):
        energies = [-10.0, -8.0, -12.0, -9.0, -11.0]
        sc = SuperCluster(energies)
        indices = sc.extract()
        for idx in indices:
            assert 0 <= idx < len(energies)

    def test_filter_preserves_values(self):
        energies = [-10.0, -8.0, -12.0, -9.0, -11.0]
        sc = SuperCluster(energies)
        filtered = sc.filter_energies()
        for e in filtered:
            assert e in energies

    def test_repr(self):
        sc = SuperCluster([-10.0, -9.0, -8.0])
        r = repr(sc)
        assert "SuperCluster" in r
        assert "n_selected=" in r

    def test_min_pts_respected(self):
        energies = [-10.0, -5.0, 0.0, 5.0, 10.0]
        sc = SuperCluster(energies, min_pts=3)
        indices = sc.extract()
        # Should return at least min_pts if possible
        assert len(indices) >= 3

    @pytest.mark.parametrize("energies,min_pts", [
        ((-10, -5, 0, 5, 10), 3),
        ((0, 1, 2, 4, 8, 16), 4),
        ((-10, -10, -10, -10, 0, 10), 4),
    ])
    def test_permutations_keep_the_same_energy_multiset(self, energies, min_pts):
        memberships = set()
        for values in set(permutations(energies)):
            cluster = SuperCluster(values, min_pts=min_pts)
            indices = cluster.extract()
            assert indices == sorted(set(indices))
            assert len(indices) >= min_pts
            assert cluster.filter_energies() == [values[i] for i in indices]
            memberships.add(tuple(sorted(cluster.filter_energies())))
        assert len(memberships) == 1

    @pytest.mark.parametrize("selection,expected", [
        ([2], [0, 1, 2, 3, 4]),  # Undersized native component.
        ([4, 1, 0], [1, 2, 3]),  # Map back into the caller's ordering.
    ])
    def test_native_indices_round_trip(self, monkeypatch, selection, expected):
        import flexaidds.supercluster as module

        def native(points, min_pts):
            assert points == [[-4], [-4], [1], [2], [10]]
            assert min_pts == 3
            return SimpleNamespace(extract_super_cluster=lambda mode: selection)

        backend = SimpleNamespace(Point=lambda value: value, FastOPTICSLight=native,
                                  ClusterMode=SimpleNamespace(SUPER_CLUSTER_ONLY=1))
        monkeypatch.setattr(module, "_core", backend)
        monkeypatch.setattr(module, "_HAS_CORE", True)
        energies = [2, -4, 10, -4, 1]
        cluster = SuperCluster(energies, min_pts=3)
        assert cluster.extract() == expected
        assert cluster.filter_energies() == [energies[i] for i in expected]

    @pytest.mark.parametrize("value", [float("nan"), float("-inf"), float("inf")])
    def test_nonfinite_energy_rejected(self, value):
        with pytest.raises(ValueError, match="finite energies"):
            SuperCluster([0, value])

    @pytest.mark.parametrize("min_pts", [0, -1, False])
    def test_minimum_must_be_positive(self, min_pts):
        with pytest.raises(ValueError, match="min_pts"):
            SuperCluster([0, 1], min_pts=min_pts)

    def test_caching(self):
        sc = SuperCluster([-10.0, -9.0, -8.0])
        indices1 = sc.extract()
        indices2 = sc.extract()
        assert indices1 == indices2

    def test_aggressive_filter_returns_full_ensemble(self):
        """When filter is too aggressive (<min_pts), fall back to full ensemble."""
        # All very spread out — filter should be aggressive
        energies = [-100.0, 0.0, 100.0]
        sc = SuperCluster(energies, min_pts=4)  # min_pts > n
        indices = sc.extract()
        # Should return all indices (full ensemble fallback)
        assert sorted(indices) == [0, 1, 2]

    def test_reproducibility_two_instances(self):
        """Two SuperCluster instances on identical data produce identical results."""
        energies = [-10.0, -8.0, -12.0, -9.0, -11.0, 5.0, 6.0, 7.0]
        sc1 = SuperCluster(energies, min_pts=3)
        sc2 = SuperCluster(energies, min_pts=3)
        assert sc1.extract() == sc2.extract()


# ── Integration with run_shannon_thermo_stack ───────────────────────────────

class TestShannonThermoStackSuperCluster:
    def test_use_super_cluster_flag(self):
        energies = [-10.0, -12.0, -8.0, -11.0, -9.0]
        result = run_shannon_thermo_stack(
            energies, base_deltaG=-10.0, use_super_cluster=True)
        assert isinstance(result, FullThermoResult)
        assert math.isfinite(result.deltaG)
        assert result.shannonEntropy >= 0.0

    def test_super_cluster_report_mentions_filter(self):
        energies = list(range(20))  # 20 values for super-cluster to filter
        result = run_shannon_thermo_stack(
            energies, base_deltaG=0.0, use_super_cluster=True)
        assert "SuperCluster" in result.report

    def test_without_super_cluster_no_mention(self):
        energies = [-10.0, -12.0, -8.0]
        result = run_shannon_thermo_stack(
            energies, base_deltaG=-10.0, use_super_cluster=False)
        assert "SuperCluster" not in result.report

    def test_small_ensemble_skips_filter(self):
        # <= 4 energies should skip super-cluster
        energies = [-10.0, -9.0]
        result = run_shannon_thermo_stack(
            energies, base_deltaG=-10.0, use_super_cluster=True)
        assert "SuperCluster" not in result.report


# ── Integration with BindingPopulation ──────────────────────────────────────

class TestBindingPopulationSuperCluster:
    def _make_mode(self, energies):
        m = BindingMode()
        m._poses = [Pose(i, e) for i, e in enumerate(energies)]
        return m

    def test_compute_super_cluster_thermodynamics(self):
        pop = BindingPopulation()
        pop.add_mode(self._make_mode([-10.0, -9.5, -10.2]))
        pop.add_mode(self._make_mode([-8.0, -7.5]))
        result = pop.compute_super_cluster_thermodynamics()
        assert math.isfinite(result.free_energy)

    def test_empty_population(self):
        pop = BindingPopulation()
        result = pop.compute_super_cluster_thermodynamics()
        assert result.free_energy == float('inf')

    def test_super_cluster_vs_global(self):
        pop = BindingPopulation()
        pop.add_mode(self._make_mode([-10.0 + 0.1 * i for i in range(20)]))
        pop.add_mode(self._make_mode([5.0, 10.0, 15.0]))  # outliers
        global_thermo = pop.compute_global_thermodynamics()
        sc_thermo = pop.compute_super_cluster_thermodynamics()
        # Both should be finite
        assert math.isfinite(global_thermo.free_energy)
        assert math.isfinite(sc_thermo.free_energy)


# ── Docking config parser recognizes SUPCLU ─────────────────────────────────

class TestDockingSuperClusterConfig:
    def test_supclu_flag_parsed(self, tmp_path):
        cfg = tmp_path / "test.inp"
        cfg.write_text("PDBNAM receptor.pdb\nSUPCLU\n")
        from flexaidds.docking import Docking
        d = Docking(str(cfg))
        assert d._config.get("SUPCLU") is True

    def test_supclu_absent(self, tmp_path):
        cfg = tmp_path / "test.inp"
        cfg.write_text("PDBNAM receptor.pdb\n")
        from flexaidds.docking import Docking
        d = Docking(str(cfg))
        assert "SUPCLU" not in d._config
