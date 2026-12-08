"""Numerical check of the exact identities in the paper, in double precision.

G is the quantum dilogarithm (4.1) and F the integral (5.1).  For several
alpha the script prints the errors in
  * both difference equations for F            (Lemma 5.1)
  * the formula for det Psi                    (Lemma 5.2)
  * the reflection symmetry                    (Proposition 6.2)
  * the unitarity of alpha^(-1/2) Psi(0)       (Corollary 6.3)
  * C_n(alpha) = Psi(0) D^T Psi(y)^(-1)        (proof of Proposition 8.1)

Usage: python3 identities.py       (needs numpy; takes about a minute)
"""
import numpy as np

T0 = np.log((1 + 5 ** 0.5) / 2) / (2 * np.pi)
NODES, WEIGHTS = np.polynomial.legendre.leggauss(60)


def e(x):
    return np.exp(2j * np.pi * x)


def quadrature(a, b, pieces):
    edges = np.linspace(a, b, pieces + 1)
    half = (edges[1] - edges[0]) / 2
    mid = (edges[1:] + edges[:-1]) / 2
    return (mid[:, None] + half * NODES).ravel(), np.tile(WEIGHTS * half, pieces)


def G(w, alpha):
    """Move w to the middle of the strip by G(w-alpha) = (1-e(w)) G(w)."""
    w, factor = w.copy(), np.ones_like(w)
    while (right := w.real > -0.25 * (1 + alpha)).any():
        factor[right] /= 1 - e(w[right])
        w[right] -= alpha
    while (left := w.real < -0.75 * (1 + alpha)).any():
        w[left] += alpha
        factor[left] *= 1 - e(w[left])
    t, weight = quadrature(-90, 90, 60)
    u = t + 0.8j
    kernel = weight / (4 * np.sinh(alpha * u) * np.sinh(u) * u)
    return factor * np.exp(np.exp(2 * np.outer(w + (1 + alpha) / 2, u)) @ kernel)


def F(xs, alpha):
    direction, values = np.exp(1j * np.pi / 4), []
    for x in xs:
        size = 3.6 * alpha ** 0.5 + 0.2
        r, weight = quadrature(-size, size, 20)
        w = -max(0.0, x) / 2 + 1j * T0 + r * direction    # line parallel to Gamma
        values.append(direction * (e((x * w + w * w) / alpha) * G(w, alpha) * weight).sum())
    return np.array(values)


def Psi(x, alpha):
    return F([x, x + 1, x + alpha, x + alpha + 1], alpha).reshape(2, 2)


def product(phases):
    result = np.eye(2, dtype=complex)
    for phase in phases:
        result = result @ np.array([[1, e(phase)], [1, 0]])
    return result


if __name__ == "__main__":
    largest = 0
    for alpha in (0.77, 5 ** 0.5 / 2 - 0.5, 2 ** 0.5 - 1, 0.3):
        c, x = (1 + alpha) / 2, 0.17 * alpha
        f = F([x, x + alpha, x + 2 * alpha, x + 1, x + 2], alpha)
        errors = {
            "first equation": abs(f[0] - f[1] - e(x + alpha) * f[2]),
            "second equation": abs(f[0] - f[3] - e((x + 1) / alpha) * f[4]),
        }
        det = (-1j * alpha * e(-(1 + alpha ** 2) / (4 * alpha))
               * e(-(x * x + (1 + alpha) * x) / (2 * alpha)))
        errors["determinant"] = abs(np.linalg.det(Psi(x, alpha)) - det)
        xs = np.linspace(-alpha, 2 * alpha, 7)
        omega = F(1 + alpha - xs, alpha).conj() / (e((xs - c) ** 2 / (2 * alpha)) * F(xs, alpha))
        errors["reflection"] = max(abs(omega - omega[0]).max(), abs(abs(omega[0]) - 1))
        U = Psi(0, alpha) / alpha ** 0.5
        errors["unitarity"] = abs(U @ U.conj().T - np.eye(2)).max()
        errors["C_n identity"] = 0
        for n in range(1, 8):
            m = round(n * alpha)
            D = product([(j - m) / alpha for j in range(1, m + 1)])
            y = n * alpha - m
            rhs = Psi(0, alpha) @ D.T @ np.linalg.inv(Psi(y, alpha))
            lhs = product([j * alpha for j in range(1, n + 1)])
            errors["C_n identity"] = max(errors["C_n identity"], abs(lhs - rhs).max())
        print(f"alpha = {alpha:.6f}")
        for name, error in errors.items():
            print(f"  {name:16s} error {error:.1e}")
        largest = max(largest, *errors.values())
    print("largest error:", f"{largest:.1e}")
    assert largest < 1e-9
