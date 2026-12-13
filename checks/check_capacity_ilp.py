"""Finite checks of the two-point energy, its posterior, and the matrix charges.

The energy here is optimized on the finite support, not its convex hull.
This does not implement the geometric covering theorem or the ILP algorithm.
"""
from itertools import combinations
from math import pi

import numpy as np


def kernel(points):
    diff = points[:, None, :] - points[None, :, :]
    return np.exp(-pi * np.sum(diff**2, axis=2))


def minimum(points):
    """Enumerate KKT supports of the simplex-constrained quadratic problem."""
    gram = kernel(points)
    n = len(gram)
    for j in range(n, 0, -1):
        for support in combinations(range(n), j):
            ids = np.array(support)
            weights = np.zeros(n)
            weights[ids] = np.linalg.solve(gram[np.ix_(ids, ids)], np.ones(j))
            if weights.min() < -1e-10 or (gram @ weights).min() < 1 - 1e-10:
                continue
            weights /= weights.sum()
            return weights, weights @ gram @ weights
    raise ArithmeticError("No valid active set")


def stretch(points, matrix):
    _, d = points.shape
    weights, energy = minimum(points)
    diff = points[:, None, :] - points[None, :, :]
    pair = weights[:, None] * kernel(points) * weights[None, :] / energy
    moment = 2 * pi * np.einsum("ij,ijr,ijs->rs", pair, diff, diff)
    assert np.linalg.eigvalsh(moment).max() <= 1 + 1e-10

    def log_weight(t):
        return -np.log(minimum(points @ (np.eye(d) + t * matrix))[1])

    derivative = (log_weight(1e-5) - log_weight(-1e-5)) * 5e4
    exact = np.sum(moment * matrix)
    assert abs(derivative - exact) < 1e-6
    for step in [2**-16, 1e-4, 1e-3, 0.01, 0.05]:
        assert log_weight(step) - log_weight(0) <= step * exact + 512 * step**2


def posterior(points, rng):
    weights = rng.uniform(size=len(points))
    weights /= weights.sum()
    z = rng.normal(size=points.shape[1]) / 3
    centers = (points[:, None, :] + points[None, :, :]) / 2
    pair = kernel(points) * weights[:, None] * weights[None, :]
    pair *= np.exp(-4 * pi * np.sum((centers - z)**2, axis=-1))
    marginal = weights * np.exp(-2 * pi * np.sum((points - z)**2, axis=1))
    np.testing.assert_allclose(pair, np.outer(marginal, marginal), rtol=1e-10, atol=1e-90)


def determinant_charge(d, rng):
    """Use noncommuting rank-one terms on nested subspaces."""
    basis = np.linalg.qr(rng.normal(size=(d, d)))[0]
    mass = rng.uniform(size=d)
    mass /= mass.sum()
    directions = [basis[:, :j] @ rng.normal(size=j) for j in range(1, d+1)]
    b = sum(w * np.outer(v, v) / (v @ v) for v, w in zip(directions, mass))
    q = 2**-16 / (d+1)**4
    dual = np.linalg.inv(np.eye(d) + q*b)
    for j, w in enumerate(mass, start=1):
        columns = dual @ basis[:, :j]
        loss = -0.5 * np.linalg.slogdet(columns.T @ columns)[1]
        assert loss + 1e-13 >= q*w/2


def main():
    rng = np.random.default_rng(20261213)
    for d in range(1, 6):
        for _ in range(32):
            x = rng.normal(size=(7, d)) * (0.5 + 2 * rng.uniform())
            b = rng.normal(size=(d, d))
            matrix = b @ b.T
            stretch(x, matrix / np.trace(matrix))
    print("Gaussian capacity, 160 optimization cases")

    for _ in range(150):
        x = rng.normal(size=(8, 3))
        x[:, 0] = rng.integers(-2, 3, size=8)
        children = sum(1/minimum(x[x[:, 0] == a, 1:])[1] for a in np.unique(x[:, 0]))
        theta = sum(np.exp(-pi*a*a) for a in range(-10, 11))
        assert children * minimum(x)[1] <= theta + 1e-10
    print("Gaussian capacity, 150 branch sums")

    for d in range(1, 11):
        for _ in range(12):
            posterior(rng.normal(size=(9, d)) / 2, rng)
            determinant_charge(d, rng)
    print("120 posterior identities and 660 nested determinant bounds")


if __name__ == "__main__":
    main()
