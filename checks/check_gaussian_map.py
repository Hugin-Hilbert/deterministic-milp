"""Checks of the one-axis quantizer and tensor derivative, not an ILP test."""
import math
import numpy as np
from scipy.special import eval_hermitenorm, gammaln

rho, kappa = 0.5, 1 / 64
degree = 12
xs, ws = np.polynomial.legendre.leggauss(64)
bins = np.arange(-12, 13)
moments = []
for z in bins:
    row = np.zeros(degree + 1)
    for pm in (-1, 1):
        x = z + pm * (xs + 1) / 2
        h = np.polynomial.hermite_e.hermevander(x, degree)
        h /= np.sqrt([math.factorial(j) for j in range(degree + 1)])
        q = np.maximum(0, 1 - np.abs(x-z))
        row += ((ws / 2) * q * np.exp(-x*x/2) / np.sqrt(2*np.pi)) @ h
    moments.append(row)
q = np.array(moments)
p = q[:, 0]
gamma = np.full_like(p, 1.0)
nz = bins != 0
gamma[nz] = kappa * bins[nz] * p[nz] / q[nz, 1]
assert np.all((0 <= gamma) & (gamma <= 1))
r = (q + q[::-1]) / 2 + gamma[:, None] * (q - q[::-1]) / 2
assert np.allclose(r[:, 1], p * kappa * bins, atol=2e-15)
A = (rho ** np.arange(degree + 1))[:, None] * (r.T @ (q / p[:, None]))
identity = np.eye(degree + 1)
assert np.allclose(A[:, 0], identity[:, 0], atol=2e-13)
assert np.allclose(A[0], identity[0], atol=2e-13)
assert np.allclose(A[1], rho * kappa * identity[1], atol=2e-13)
D = np.diag(np.sqrt(np.arange(1, degree + 1)), 1)
B = D @ A - rho * kappa * A @ D
assert np.max(np.abs(B[0])) < 2e-13
assert np.max(np.abs(B[:, 0])) < 2e-13
assert np.linalg.norm(A[1:,1:],2) < rho
assert np.linalg.norm(B[:,1:] / np.sqrt(np.arange(1, degree+1)),2) < 2
rng = np.random.default_rng(159)
count = 0
for d in range(1,5):
    deg = 4
    X = np.eye(deg)
    M = A[:deg,:deg]
    D0 = D[:deg,:deg]
    F = M
    for _ in range(d-1):
        F = np.kron(F,M)
    partial = []
    for j in range(d):
        a = np.array([[1.]])
        for i in range(d):
            a = np.kron(a,D0 if i==j else X)
        partial.append(a)
    for _ in range(15):
        y = rng.normal(size=(deg**d,3))
        n = np.linalg.norm(np.stack([(a@y).flatten() for a in partial]),2)
        y /= n
        v = np.linalg.norm(np.stack([(a@F@y).flatten() for a in partial]),2)
        assert v <= 3
        count += 1
print('Gaussian bins:',len(p),'Hermite degree:',degree,'tensor tests:',count)


def check_gram():
    """Compare bivariate integration with the independent Hermite method."""
    bins = np.arange(-5, 6)
    nodes, weights = np.polynomial.legendre.leggauss(32)
    x = (np.arange(-7, 7)[:, None] + (nodes[None, :] + 1)/2).ravel()
    q = np.tile(weights/2, 14)
    w = q * np.exp(-x**2/2) / np.sqrt(2*np.pi)
    hat = np.maximum(0, 1-np.abs(x[None, :] - bins[:, None]))
    derivative = np.where(hat > 0, np.sign(bins[:, None]-x[None, :]), 0)
    means = hat @ (w*x) / (hat @ w)
    odds = np.zeros(len(means))
    odds[bins != 0] = kappa*bins[bins != 0]/means[bins != 0]

    def flip(a):
        return (a + a[::-1] + odds[:, None]*(a - a[::-1]))/2

    basis = flip(hat), rho*flip(derivative)
    corr = rho**2
    dist = x[:, None]**2 + x[None, :]**2 - 2*corr*x[:, None]*x[None, :]
    density = np.exp(-dist/(2*(1-corr**2)))/(2*np.pi*np.sqrt(1-corr**2))
    mass = q[:, None]*density*q[None, :]
    grams = [[a @ mass @ b.T for b in basis] for a in basis]

    degrees = np.arange(49)
    hb = eval_hermitenorm(degrees[:, None], x[None, :])
    hb *= np.exp(-gammaln(degrees + 1)/2)[:, None]
    h = ((basis[0]*w) @ hb.T)*(rho**degrees)[None, :]
    hh = [h[:, :-1], h[:, 1:] * np.sqrt(degrees[1:])]
    for i in range(2):
        for j in range(2):
            assert np.max(np.abs(grams[i][j] - hh[i] @ hh[j].T)) < 2e-13

    rng = np.random.default_rng(20261213)
    for d in range(1, 9):
        z = rng.integers(0, len(bins), size=(20, d))

        def block(i, j):
            return np.prod([
                grams[int(i == t)][int(j == t)][z[:, t, None], z[None, :, t]]
                for t in range(d)
            ], axis=0)

        tensor = np.block([[block(i, j) for j in range(d)] for i in range(d)])
        assert np.linalg.eigvalsh(tensor).min() > -2e-13
    print("4 x 121 Gram entries and 8 tensor checks")


check_gram()
