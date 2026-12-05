"""First-order propagation with independent or correlated inputs."""
from math import fsum, hypot, sqrt
from sys import float_info

from ._validation import finite
from itertools import zip_longest


def independent_uncertainty(sensitivities, standard_uncertainties):
    """Root sum of squares with constant auxiliary storage, in output units."""
    missing = object()
    combined = 0.0
    for coefficient, uncertainty in zip_longest(sensitivities, standard_uncertainties, fillvalue=missing):
        if coefficient is missing or uncertainty is missing:
            raise ValueError("Supply one standard uncertainty per sensitivity")
        u = finite(uncertainty)
        if u < 0:
            raise ValueError("Standard uncertainties must be nonnegative")
        combined = hypot(combined, finite(coefficient) * u)
    return finite(combined)


def correlated_uncertainty(sensitivities, covariance):
    """Compute sqrt(J Σ Jᵀ) using a pivoted correlation-matrix factorization."""
    j = [finite(x) for x in sensitivities]
    cov = [[finite(x) for x in row] for row in covariance]
    n = len(j)
    if len(cov) != n or any(len(row) != n for row in cov):
        raise ValueError("Supply a square covariance matrix matching the sensitivities")
    if any(cov[i][i] < 0 for i in range(n)):
        raise ValueError("Negative input variance")
    sigma = [sqrt(cov[i][i]) for i in range(n)]
    tol = 32 * max(1, n) * float_info.epsilon
    corr = [[0.0] * n for _ in range(n)]
    for i in range(n):
        corr[i][i] = float(sigma[i] > 0)
        for k in range(i):
            a, b = cov[i][k], cov[k][i]
            if sigma[i] == 0 or sigma[k] == 0:
                if a != 0 or b != 0:
                    raise ValueError("A zero-variance input must have zero covariance")
                continue
            # Divide by the larger scale first to avoid intermediate overflow.
            big, small = max(sigma[i], sigma[k]), min(sigma[i], sigma[k])
            a, b = finite(a / big / small), finite(b / big / small)
            if abs(a-b) > tol or max(abs(a), abs(b)) > 1 + tol:
                raise ValueError("Invalid or asymmetric input correlations")
            corr[i][k] = corr[k][i] = (a + b) / 2
    weights = [finite(a*b) for a, b in zip(j, sigma)]
    order = list(range(n))
    result = 0.0
    while order:
        p = max(order, key=lambda i: corr[i][i])
        pivot = corr[p][p]
        if pivot <= 0:
            if any(abs(corr[i][k]) > tol for i in order for k in order):
                raise ValueError("Covariance matrix is not positive semidefinite")
            break
        order.remove(p)
        root = sqrt(pivot)
        column = [corr[i][p] / root for i in order]
        component = fsum([weights[p]*root] + [weights[i]*v for i, v in zip(order, column)])
        result = hypot(result, component)
        for a, i in enumerate(order):
            for b in range(a+1):
                k = order[b]
                corr[k][i] = corr[i][k] = corr[i][k] - column[a]*column[b]
    return finite(result)
