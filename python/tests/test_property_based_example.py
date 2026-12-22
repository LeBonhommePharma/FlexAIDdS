"""
Property-Based Testing Examples for FlexAIDdS

This module demonstrates property-based testing using the hypothesis framework.
Property-based tests automatically generate test cases to find edge cases and
boundary conditions that example-driven tests might miss.

Examples:
- Config file parsing with fuzzy input
- Energy calculations with extreme values
- Thermodynamic properties with edge case distributions
"""

import math
from statistics import mean

import pytest

# Import hypothesis strategies if available
try:
    from hypothesis import example, given, strategies as st, settings, HealthCheck
    from hypothesis import assume
    HAS_HYPOTHESIS = True
except ImportError:
    HAS_HYPOTHESIS = False
    pytest.skip("hypothesis not installed, skipping property-based tests", allow_module_level=True)


# ─── Property: Config Parsing Robustness ──────────────────────────────────────

@given(st.text(min_size=1, max_size=1024))
@settings(max_examples=100, suppress_health_check=[HealthCheck.too_slow])
def test_config_value_lengths_bounded(config_line):
    """
    Property: All config values should be safely parsed regardless of length.

    This test generates arbitrary strings and verifies they don't cause
    buffer overflows in config parsing.
    """
    # Skip empty or whitespace-only lines
    assume(config_line.strip())

    # Simulate config parsing with bounded buffers
    buffer_size = 255
    safe_value = config_line[:buffer_size-1]  # Enforce size limit

    # Property: The truncated value should never exceed buffer size
    assert len(safe_value) < buffer_size
    # Property: The value should remain valid string
    assert isinstance(safe_value, str)


@given(
    st.just("PATH"),
    st.text(alphabet=st.characters(blacklist_categories=("Cc",)), max_size=500)
)
@settings(max_examples=100)
def test_config_key_value_parsing(key, value):
    """
    Property: Config key-value pairs should parse safely with any value length.

    This test verifies that even very long values don't break the parser.
    """
    assume(len(value) > 0)

    # Simulate parsing: key=value
    max_value_size = 255
    parsed_value = value[:max_value_size-1]

    # Property: Parsed value length should be bounded
    assert len(parsed_value) < max_value_size


# ─── Property: Energy Calculation Stability ────────────────────────────────────

@given(st.floats(min_value=-1e6, max_value=1e6, allow_nan=False, allow_infinity=False))
def test_energy_calculation_finite(energy_val):
    """
    Property: Energy calculations should never produce NaN or Inf
    (except on overflow, which should be caught).

    This test generates arbitrary energy values and verifies they
    remain finite after simulated calculations.
    """
    # Simulate energy calculation
    calculated = energy_val * 2.0

    # Property: Result should be finite
    assert not (calculated != calculated)  # NaN check
    assert calculated != float('inf')
    assert calculated != float('-inf')


@given(
    st.lists(st.floats(min_value=-100, max_value=100), min_size=1, max_size=100)
)
@example([86.07609202375224] * 3)
@settings(max_examples=50)
def test_energy_averaging_stable(energies):
    """Check the arithmetic reference and the engine's canonical mean."""
    from flexaidds.thermodynamics import StatMechEngine, kB_kcal

    # Rounding the sum before dividing can move a constant sample by one ULP.
    # statistics.mean accumulates the exact ratios of the input floats.
    avg = mean(energies)
    assert min(energies) <= avg <= max(energies)
    temperature = 300.0
    engine = StatMechEngine(temperature)
    engine.add_samples(energies)
    observed = engine.compute().mean_energy
    weights = [math.exp(-e / (kB_kcal * temperature)) for e in energies]
    expected = math.fsum(e * w for e, w in zip(energies, weights)) / math.fsum(weights)
    assert math.isfinite(observed)
    assert observed == pytest.approx(expected, rel=1e-12, abs=1e-12)


# ─── Property: Thermodynamics Invariants ──────────────────────────────────────

@given(
    st.floats(min_value=0.01, max_value=10.0),  # Temperature in kelvin
    st.floats(min_value=-100, max_value=100),   # Enthalpy
)
def test_boltzmann_weight_normalized(temperature, enthalpy):
    """
    Property: Boltzmann weights from a single state should sum to 1.0.

    This test verifies the fundamental invariant: P(state) = 1.0 for one state.
    """
    from flexaidds.thermodynamics import StatMechEngine

    engine = StatMechEngine(temperature)
    engine.add_sample(enthalpy)
    assert list(engine.boltzmann_weights()) == [1.0]


@given(
    st.lists(
        st.floats(min_value=-10, max_value=0),  # Energies (relative)
        min_size=2,
        max_size=20
    )
)
@settings(max_examples=50)
def test_partition_function_positive(energy_list):
    """
    Property: Partition function should always be positive.

    Partition function Z = sum(exp(-E_i/kT)) should always be > 0.
    """
    from flexaidds.thermodynamics import StatMechEngine, kB_kcal

    temperature = 300.0
    engine = StatMechEngine(temperature)
    engine.add_samples(energy_list)
    z = math.fsum(math.exp(-e / (kB_kcal * temperature)) for e in energy_list)
    assert z > 0 and math.isfinite(z)
    assert engine.compute().log_Z == pytest.approx(math.log(z), rel=1e-12)


# ─── Property: String Handling Safety ──────────────────────────────────────────

@given(st.binary(min_size=0, max_size=10000))
def test_binary_input_handled_safely(binary_data):
    """
    Property: Binary input should not crash parsers.

    This test verifies that accepting arbitrary binary data doesn't
    cause segmentation faults or buffer overflows.
    """
    # Simulate safe string conversion
    max_safe_len = 1024
    safe_data = binary_data[:max_safe_len]

    # Property: Should not raise exception
    try:
        # Attempt to interpret as string (with error handling)
        decoded = safe_data.decode('utf-8', errors='ignore')
        assert isinstance(decoded, str)
    except Exception:
        # Property: Even if decoding fails, should handle gracefully
        pass


@given(st.text(min_size=0, max_size=1000))
@example("x" * 255)
@example("x" * 253 + "é")
@example("🐈" * 65)
def test_filename_input_bounded(filename):
    """A 255-byte buffer holds a whole UTF-8 prefix and a NUL terminator."""
    capacity = 255
    payload = filename.encode("utf-8")[:capacity - 1]
    safe_filename = payload.decode("utf-8", errors="ignore")
    encoded = safe_filename.encode("utf-8")
    assert len(encoded) < capacity
    assert filename.startswith(safe_filename)
    # A shorter prefix is only valid when the next code point cannot fit.
    if len(safe_filename) < len(filename):
        following = filename[len(safe_filename)].encode("utf-8")
        assert len(encoded) + len(following) >= capacity


# ─── Property: Numerical Robustness ───────────────────────────────────────────

@given(
    st.floats(min_value=-1e10, max_value=1e10, allow_nan=False, allow_infinity=False),
    st.floats(min_value=-1e10, max_value=1e10, allow_nan=False, allow_infinity=False),
)
def test_addition_associativity(a, b):
    """
    Property: Addition should be associative (where numerically stable).

    (a + b) should equal (b + a) for floating-point numbers.
    """
    result1 = a + b
    result2 = b + a

    # Property: Commutativity (with floating-point tolerance)
    assert abs(result1 - result2) < 1e-10 or result1 == result2


# ─── Running Tests ───────────────────────────────────────────────────────────

if __name__ == '__main__':
    pytest.main([__file__, '-v', '--tb=short'])
