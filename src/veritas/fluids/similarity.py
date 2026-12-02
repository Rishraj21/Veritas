"""Fluid similarity groups in SI and exact Buckingham Pi analysis."""
from fractions import Fraction
from math import lcm, sqrt

from . import _nonnegative
from ..math._validation import finite, positive


def reynolds(rho, speed, length, mu):
    return finite(positive(rho, "density") * _nonnegative(speed, "speed")
                  * positive(length, "length") / positive(mu, "dynamic viscosity"))


def froude(speed, length, gravity=9.80665):
    return finite(_nonnegative(speed, "speed") / sqrt(positive(gravity, "gravity"))
                  / sqrt(positive(length, "length")))


def mach(speed, sound_speed):
    return finite(_nonnegative(speed, "speed") / positive(sound_speed, "sound speed"))


def weber(rho, speed, length, surface_tension):
    speed = _nonnegative(speed, "speed")
    return finite(positive(rho, "density") * speed * speed * positive(length, "length")
                  / positive(surface_tension, "surface tension"))


def euler(delta_p, rho, speed):
    """Signed pressure difference divided by rho U²."""
    speed = positive(speed, "speed")
    return finite(finite(delta_p, "pressure difference") / positive(rho, "density") / speed / speed)


def strouhal(frequency, length, speed):
    """Frequency in cycles per second."""
    return finite(_nonnegative(frequency, "frequency") * positive(length, "length")
                  / positive(speed, "speed"))


def cavitation(pressure, vapor_pressure, rho, speed):
    """Both pressures absolute, in Pa. The result may be negative."""
    delta_p = _nonnegative(pressure, "pressure") - _nonnegative(vapor_pressure, "vapor pressure")
    return finite(2 * euler(delta_p, rho, speed))


def reynolds_speed_ratio(length_ratio, viscosity_ratio):
    """U_model/U_prototype at equal Re, given L and kinematic viscosity ratios."""
    return finite(positive(viscosity_ratio, "kinematic viscosity ratio")
                  / positive(length_ratio, "length ratio"))


def froude_speed_ratio(length_ratio, gravity_ratio=1):
    """U_model/U_prototype at equal Fr, given L and gravity ratios."""
    return finite(sqrt(positive(length_ratio, "length ratio")) * sqrt(positive(gravity_ratio, "gravity ratio")))


def buckingham_pi(matrix):
    """Rows are base dimensions, columns are variables. Return rank and an integer basis."""
    if not isinstance(matrix, (tuple, list)) or not 1 <= len(matrix) <= 7:
        raise ValueError("Supply 1–7 dimension rows")
    if not all(isinstance(row, (tuple, list)) for row in matrix):
        raise ValueError("Supply a rectangular matrix")
    width = len(matrix[0])
    if not 1 <= width <= 32 or any(len(row) != width for row in matrix):
        raise ValueError("Supply 1–32 variable columns of equal height")
    if any(type(x) is not int or abs(x) > 64 for row in matrix for x in row):
        raise ValueError("Exponents must be integers between -64 and 64")
    rows = [list(map(Fraction, row)) for row in matrix]
    pivots = []
    for column in range(width):
        rank = len(pivots)
        pivot = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        divisor = rows[rank][column]
        rows[rank] = [x / divisor for x in rows[rank]]
        for i, row in enumerate(rows):
            if i != rank and row[column]:
                factor = row[column]
                rows[i] = [x - factor * y for x, y in zip(row, rows[rank])]
        pivots.append(column)

    basis = []
    for free in range(width):
        if free in pivots:
            continue
        vector = [Fraction(0)] * width
        vector[free] = Fraction(1)
        for row, pivot in zip(rows, pivots):
            vector[pivot] = -row[free]
        scale = lcm(*(x.denominator for x in vector))
        basis.append([int(scale * x) for x in vector])
    return {"rank": len(pivots), "basis": basis}
