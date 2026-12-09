import pytest
from veritas.control import (
    state_space_model, controllability_matrix, observability_matrix,
    controllability_rank, observability_rank, structural_analysis,
)


def test_second_order_canonical_oscillator_is_controllable_and_observable():
    model = state_space_model([[0, 1], [-4, -3]], [[0], [1]], [[1, 0]], 0)
    assert controllability_matrix(model) == ((0.0, 1.0), (1.0, -3.0))
    assert observability_matrix(model) == ((1.0, 0.0), (0.0, 1.0))
    result = structural_analysis(model)
    assert result["controllable"] and result["observable"]
    assert result["controllability_rank"] == result["observability_rank"] == 2


def test_uncontrollable_and_unobservable_modes_are_detected():
    uncontrollable = state_space_model([[0, 0], [0, -2]], [[0], [1]], [[1, 0]], 0)
    assert controllability_rank(uncontrollable) == 1
    assert observability_rank(uncontrollable) == 1
    unobservable = state_space_model([[0, 0], [0, -2]], [[1], [0]], [[1, 0]], 0)
    assert controllability_rank(unobservable) == 1
    assert observability_rank(unobservable) == 1


def test_single_state_and_tolerance():
    model = state_space_model([[-2]], [[1]], [[3]], 4)
    assert controllability_rank(model) == observability_rank(model) == 1
    assert structural_analysis(model)["observable"]


def test_rejects_invalid_dimensions_and_nonfinite_values():
    bad = [
        lambda: state_space_model([], [[1]], [[1]]),
        lambda: state_space_model([[1, 2]], [[1]], [[1]]),
        lambda: state_space_model([[1, 2], [3, 4]], [[1]], [[1, 0]]),
        lambda: state_space_model([[1, 2], [3, 4]], [[1], [2]], [[1]]),
        lambda: state_space_model([[1]], [[1, 2]], [[1]]),
        lambda: state_space_model([[1]], [[1]], [[1]], float("nan")),
        lambda: state_space_model([[1]], [[1]], [[1]]) if False else state_space_model([[1]], [[1]], [[1]], 0),
    ]
    for fn in bad[:-1]:
        with pytest.raises(ValueError):
            fn()
    with pytest.raises(ValueError):
        controllability_rank(state_space_model([[1]], [[1]], [[1]]), 0)
