"""Validated SISO state-space models and structural tests (up to six states)."""
from dataclasses import dataclass
from math import isfinite
from ..math._validation import finite

_MAX_STATES = 6


def _matrix(values, name):
    try:
        rows = tuple(tuple(finite(v, f"{name} entry") for v in row) for row in values)
    except TypeError as exc:
        raise ValueError(f"{name} must be a rectangular numeric matrix") from exc
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError(f"{name} must be a nonempty rectangular matrix")
    return rows


@dataclass(frozen=True)
class StateSpaceModel:
    A: tuple
    B: tuple
    C: tuple
    D: float
    states: int


def state_space_model(A, B, C, D=0.0):
    """Create a continuous-time SISO model x'=Ax+Bu, y=Cx+Du.

    Supports 1–6 states. B must be n×1 and C must be 1×n.
    """
    a, b, c = _matrix(A, "A"), _matrix(B, "B"), _matrix(C, "C")
    n = len(a)
    if n > _MAX_STATES or len(a[0]) != n:
        raise ValueError("A must be square with 1 to 6 states")
    if len(b) != n or len(b[0]) != 1:
        raise ValueError("B must have shape n×1")
    if len(c) != 1 or len(c[0]) != n:
        raise ValueError("C must have shape 1×n")
    return StateSpaceModel(a, tuple(row[0] for row in b), c[0],
                           finite(D, "D"), n)


def _matmul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(len(b)))
                       for j in range(len(b[0]))) for i in range(len(a)))


def _rank(matrix, tolerance):
    a = [list(row) for row in matrix]
    rows, cols = len(a), len(a[0])
    scale = max((abs(v) for row in a for v in row), default=0.0)
    if scale == 0:
        return 0
    threshold = tolerance * max(rows, cols) * scale
    rank = 0
    for col in range(cols):
        pivot = max(range(rank, rows), key=lambda r: abs(a[r][col]), default=rank)
        if rank >= rows or abs(a[pivot][col]) <= threshold:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        value = a[rank][col]
        for j in range(col, cols):
            a[rank][j] /= value
        for i in range(rows):
            if i == rank:
                continue
            factor = a[i][col]
            for j in range(col, cols):
                a[i][j] -= factor * a[rank][j]
        rank += 1
        if rank == rows:
            break
    return rank


def controllability_matrix(system):
    """Return [B, AB, ..., A^(n-1)B] as an n×n matrix."""
    columns = []
    current = tuple((v,) for v in system.B)
    for _ in range(system.states):
        columns.append(tuple(row[0] for row in current))
        current = _matmul(system.A, current)
    return tuple(tuple(columns[j][i] for j in range(system.states))
                 for i in range(system.states))


def observability_matrix(system):
    """Return [C; CA; ...; CA^(n-1)] as an n×n matrix."""
    rows = []
    current = (system.C,)
    for _ in range(system.states):
        rows.append(current[0])
        current = _matmul(current, system.A)
    return tuple(rows)


def controllability_rank(system, tolerance=1e-10):
    tol = finite(tolerance, "tolerance")
    if tol <= 0:
        raise ValueError("tolerance must be positive")
    return _rank(controllability_matrix(system), tol)


def observability_rank(system, tolerance=1e-10):
    tol = finite(tolerance, "tolerance")
    if tol <= 0:
        raise ValueError("tolerance must be positive")
    return _rank(observability_matrix(system), tol)


def structural_analysis(system, tolerance=1e-10):
    """Return controllability/observability matrices, ranks and binary tests."""
    cr, ore = controllability_rank(system, tolerance), observability_rank(system, tolerance)
    return {
        "controllability_matrix": controllability_matrix(system),
        "observability_matrix": observability_matrix(system),
        "controllability_rank": cr,
        "observability_rank": ore,
        "controllable": cr == system.states,
        "observable": ore == system.states,
        "tolerance": tolerance,
    }
