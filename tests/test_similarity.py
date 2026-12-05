import json
from pathlib import Path

import pytest

from veritas.fluids import similarity


CASES = json.loads(Path(__file__).with_name("similarity_cases.json").read_text())


@pytest.mark.parametrize("name,args,expected", CASES["groups"])
def test_groups(name, args, expected):
    assert getattr(similarity, name)(*args) == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize("name,args", CASES["invalid"])
def test_invalid_group(name, args):
    with pytest.raises(ValueError):
        getattr(similarity, name)(*args)


@pytest.mark.parametrize("matrix,rank,basis", CASES["pi"])
def test_buckingham_pi(matrix, rank, basis):
    assert similarity.buckingham_pi(matrix) == {"rank": rank, "basis": basis}
    assert len(basis) == len(matrix[0]) - rank
    for vector in basis:
        assert all(sum(x * y for x, y in zip(row, vector)) == 0 for row in matrix)


@pytest.mark.parametrize("matrix", [[], [[]], [[1], [1, 2]], [[0.5]], [[True]], [[65]], [[0]] * 8])
def test_invalid_matrix(matrix):
    with pytest.raises(ValueError):
        similarity.buckingham_pi(matrix)


def test_scale_model_preserves_selected_group():
    # A quarter-scale model in a second fluid with half the kinematic viscosity.
    speed = 3 * similarity.reynolds_speed_ratio(0.25, 0.5)
    assert similarity.reynolds(800, speed, 1, 0.0004) == similarity.reynolds(1000, 3, 4, 0.001)
    speed = 3 * similarity.froude_speed_ratio(0.25, 1)
    assert similarity.froude(speed, 1, 10) == similarity.froude(3, 4, 10)
