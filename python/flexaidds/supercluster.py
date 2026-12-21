"""Super-cluster extraction for fast Shannon entropy collapse.

Provides a ``SuperCluster`` class that wraps the C++ FastOPTICS
``SUPER_CLUSTER_ONLY`` mode, falling back to a pure-Python density
filter when the C++ extension is not available.
"""

from __future__ import annotations

import math
from operator import index
from typing import List, Optional

try:
    from . import _core
    _HAS_CORE = _core is not None
except ImportError:
    _core = None
    _HAS_CORE = False


class SuperCluster:
    """Fast super-cluster extraction for Shannon entropy collapse.

    Wraps the lightweight FastOPTICS ``SUPER_CLUSTER_ONLY`` mode to
    identify the dominant energy basin from a conformational ensemble.

    Args:
        energies: List of pose energies (kcal/mol).
        min_pts:  Positive minimum neighbourhood size for OPTICS (default 4).
                  An undersized selection restores the full ensemble.

    Example:
        >>> sc = SuperCluster(energies, min_pts=4)
        >>> filtered = sc.filter_energies()
        >>> print(f"Kept {len(filtered)}/{len(energies)} poses")
    """

    def __init__(self, energies: List[float], min_pts: int = 4) -> None:
        self._energies = list(energies)
        if not all(math.isfinite(e) for e in self._energies):
            raise ValueError("SuperCluster requires finite energies")
        self._min_pts = index(min_pts)
        if isinstance(min_pts, bool) or self._min_pts < 1:
            raise ValueError("min_pts must be a positive integer")
        self._indices: Optional[List[int]] = None

    def extract(self) -> List[int]:
        """Extract super-cluster point indices.

        Returns:
            Original input indices in input order. If the selected component
            has fewer than min_pts members, return the full ensemble.
        """
        if self._indices is not None:
            return self._indices

        if self.n_total <= self._min_pts:
            self._indices = list(range(self.n_total))
            return self._indices

        if _HAS_CORE:
            try:
                selected = self._extract_cpp()
            except (AttributeError, RuntimeError):
                selected = self._extract_python()
        else:
            selected = self._extract_python()

        # OPTICS minPts controls core distance. It cannot guarantee the size
        # of the component selected by the subsequent flood fill.
        self._indices = (selected if len(selected) >= self._min_pts
                         else list(range(self.n_total)))
        return self._indices

    def filter_energies(self) -> List[float]:
        """Return only energies belonging to the super-cluster."""
        indices = self.extract()
        return [self._energies[i] for i in indices]

    @property
    def n_total(self) -> int:
        """Total number of input energies."""
        return len(self._energies)

    @property
    def n_selected(self) -> int:
        """Number of poses in the super-cluster."""
        return len(self.extract())

    def _extract_cpp(self) -> List[int]:
        """Delegate to C++ FastOPTICSLight via _core bindings."""
        # Native reachability ties use point indices. Canonicalize this
        # one-dimensional input so a permutation cannot pick another basin.
        order = sorted(range(self.n_total), key=self._energies.__getitem__)
        points = [_core.Point([self._energies[i]]) for i in order]
        foptics = _core.FastOPTICSLight(points, self._min_pts)
        sc = foptics.extract_super_cluster(_core.ClusterMode.SUPER_CLUSTER_ONLY)
        return sorted(order[i] for i in sc)

    def _extract_python(self) -> List[int]:
        """Pure-Python fallback: keep poses within 0.8 std of the median energy."""
        n = len(self._energies)
        sorted_e = sorted(self._energies)
        median = sorted_e[n // 2]

        mean = math.fsum(sorted_e) / n
        var = math.fsum((e - mean) ** 2 for e in sorted_e) / n
        std = math.sqrt(var) if var > 0 else 1.0

        cutoff = 0.8 * std
        return [i for i, e in enumerate(self._energies) if abs(e - median) <= cutoff]

    def __repr__(self) -> str:
        return (f"<SuperCluster n_selected={self.n_selected}/"
                f"{self.n_total} min_pts={self._min_pts}>")
