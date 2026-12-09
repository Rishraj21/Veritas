import math
import pytest

from veritas.control import (
    frequency_response, frequency_sweep, negative_feedback, poles,
    routh_hurwitz, simulate_response, state_space, transfer_function, zeros,
)


def test_first_order_poles_step_and_frequency_response():
    system = transfer_function([2], [1, 2])
    assert system.numerator == (2.0,)
    assert poles(system) == (complex(-2, 0),)
    assert zeros(system) == ()
    assert routh_hurwitz(system)["stability"] == "stable"
    response = simulate_response(system, 1, 0.002)
    assert response.time[-1] == 1
    assert response.output[-1] == pytest.approx(1 - math.exp(-2), abs=2e-10)
    dc = frequency_response(system, 0)
    assert dc.magnitude == pytest.approx(1)
    assert dc.phase_rad == pytest.approx(0)
    at_pole_distance = frequency_response(system, 2)
    assert at_pole_distance.magnitude == pytest.approx(1 / math.sqrt(2))
    assert at_pole_distance.phase_rad == pytest.approx(-math.pi / 4)


def test_second_order_complex_poles_step_and_state_space():
    system = transfer_function([25], [1, 4, 25])
    p = poles(system)
    assert p[0].real == pytest.approx(-2)
    assert p[0].imag == pytest.approx(math.sqrt(21))
    assert p[1] == p[0].conjugate()
    assert routh_hurwitz(system)["stability"] == "stable"
    model = state_space(system)
    assert model["A"] == ((0.0, 1.0), (-25.0, -4.0))
    assert model["B"] == (0.0, 1.0)
    assert model["C"] == (25.0, 0.0)
    response = simulate_response(system, 1, 0.001)
    expected = 1 - math.exp(-2) * (
        math.cos(math.sqrt(21)) + 2 / math.sqrt(21) * math.sin(math.sqrt(21))
    )
    assert response.output[-1] == pytest.approx(expected, abs=2e-10)


def test_repeated_roots_zeros_and_direct_feedthrough_impulse():
    repeated = transfer_function([1, 2, 1], [1, 2, 1])
    assert zeros(repeated) == (complex(-1, 0), complex(-1, 0))
    assert repeated.D == 1
    impulse = simulate_response(repeated, 0.1, 0.01, kind="impulse")
    assert impulse.impulse_weight == 1
    assert impulse.output[0] == pytest.approx(0)
    assert impulse.step_size == pytest.approx(0.01)


def test_negative_feedback_and_routh_edge_cases():
    plant = transfer_function([1], [1, 2, 1])
    closed = negative_feedback(plant, 3)
    assert closed.denominator == (1.0, 2.0, 4.0)
    assert closed.numerator == (1.0,)
    assert routh_hurwitz(closed)["asymptotically_stable"]
    assert routh_hurwitz(transfer_function([1], [1, 0]))["stability"] == "marginal"
    assert routh_hurwitz(transfer_function([1], [1, -1]))["stability"] == "unstable"
    assert routh_hurwitz(transfer_function([1], [1, 0, 4]))["stability"] == "marginal"
    assert routh_hurwitz(transfer_function([1], [1, -1, 4]))["stability"] == "unstable"


def test_frequency_sweep_and_impulse_response():
    system = transfer_function([2], [1, 2])
    sweep = frequency_sweep(system, 0.1, 100, 5)
    assert len(sweep) == 5
    assert sweep[0].omega_rad_s == pytest.approx(0.1)
    assert sweep[-1].omega_rad_s == pytest.approx(100)
    impulse = simulate_response(system, 1, 0.001, kind="impulse")
    assert impulse.output[0] == pytest.approx(2)
    assert impulse.output[-1] == pytest.approx(2 * math.exp(-2), abs=2e-10)


def test_invalid_models_and_limits():
    bad = [
        lambda: transfer_function([], [1, 1]),
        lambda: transfer_function([0, 0], [1, 1]),
        lambda: transfer_function([1, 0, 0], [1, 1]),
        lambda: transfer_function([1], [0, 0]),
        lambda: transfer_function([1], [1]),
        lambda: transfer_function([1], [1, 1, 1, 1]),
        lambda: frequency_response(transfer_function([1], [1, 0]), 0),
        lambda: frequency_response(transfer_function([1], [1, 1]), -1),
        lambda: frequency_sweep(transfer_function([1], [1, 1]), 0, 1),
        lambda: frequency_sweep(transfer_function([1], [1, 1]), 1, 2, 2001),
        lambda: simulate_response(transfer_function([1], [1, 1]), 1, 0),
        lambda: simulate_response(transfer_function([1], [1, 1]), 1, 1e-8),
        lambda: simulate_response(transfer_function([1], [1, 1]), 1, 0.1, kind="ramp"),
    ]
    for fn in bad:
        with pytest.raises((ValueError, ZeroDivisionError)):
            fn()
    with pytest.raises(ValueError):
        negative_feedback(transfer_function([1], [1, 1]), float("nan"))
