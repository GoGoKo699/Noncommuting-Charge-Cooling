#!/usr/bin/env python3
"""Finite checks of the thermal direction, channel and crossover. NumPy only."""

from math import comb, erfc, exp, pi, sqrt

import numpy as np

from check_diamond_prefactor import signed_coefficients


def close(actual, expected, tol=2e-11):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=tol)


def exchange(n, reverse=False):
    """Build the unitary from raising-operator kernels, without CG tables."""
    eye = np.eye(2)
    up, down = eye[:, :1], eye[:, 1:]
    raise_one = up @ down.T
    bath = np.zeros((1, 1))
    for _ in range(n):
        bath = np.kron(bath, eye) + np.kron(np.eye(len(bath)), raise_one)
    total = np.kron(eye, bath) + np.kron(raise_one, np.eye(len(bath)))
    dim = len(bath)
    highs = {}
    for k in range(n // 2 + 1):
        # In this magnetic sector, ker J+ consists of highest weights.
        ids = [i for i in range(dim) if i.bit_count() == k]
        _, singular, vh = np.linalg.svd(bath[:, ids], full_matrices=False)
        highs[n / 2 - k] = np.eye(dim)[:, ids] @ vh[singular < 1e-10].T

    result = np.zeros_like(total)
    empty = np.zeros((dim, 0))
    for k in range((n + 1) // 2 + 1):
        spin = (n + 1) / 2 - k
        first = np.kron(up, highs.get(spin - .5, empty))
        neighbor = highs.get(spin + .5, empty)
        second = np.kron(down, neighbor)
        if neighbor.shape[1]:
            # Add a target-up component so the total raising operator
            # annihilates every column. Keep the bath label order unchanged.
            partner = np.kron(up, bath.T @ neighbor)
            action = total @ partner
            coeff = (action * (total @ second)).sum(axis=0)
            second -= partner * (coeff / (action**2).sum(axis=0))
            second /= np.linalg.norm(second, axis=0)
        basis = np.column_stack((first, second))
        close(total @ basis, 0)
        a, b = first.shape[1], second.shape[1]
        pairs = min(a, b)
        left = np.arange(pairs) + (a - pairs if reverse else 0)
        right = np.arange(pairs) + a
        perm = np.arange(a + b)
        perm[left], perm[right] = right, left
        for step in range(int(2 * spin) + 1):
            result += basis[:, perm] @ basis.T
            if step < 2 * spin:
                norm = sqrt((step + 1) * (2 * spin - step))
                basis = total.T @ basis / norm

    close(result @ result.T, np.eye(2 * dim))
    # Real U commuting with J+ and J- commutes with all three generators.
    for generator in (total, total.T):
        close(generator @ result, result @ generator)
    return result.reshape(2, dim, 2, dim)


def channel(unitary, n, p):
    """Down failure and signed coherence by direct partial trace."""
    q = (1 + p) / 2
    weights = np.array([q**(n - i.bit_count()) * (1 - q)**i.bit_count()
                        for i in range(2**n)])
    up = unitary[0, :, 0, :]
    down = unitary[1, :, 1, :]
    return (np.sum(down**2 * weights), np.sum(up * down * weights))


def check_exchange():
    for n in range(2, 7):
        unitary = exchange(n)
        for p in (0., 1 / sqrt(n), .5):
            delta, c = signed_coefficients(n, (1 + p) / 2)
            close(channel(unitary, n, p), (delta[0], c[0]))
    # Different overlaps of unmatched labels give different finite channels.
    close(channel(exchange(4), 4, .5), (.3575, .20875))
    close(channel(exchange(4, reverse=True), 4, .5), (.295, .115))
    print("PASS raising-operator exchange, n=2..6, including label control")


def check_thermal(t, wt):
    for n in (5, 10):
        for p in (0., 1 / sqrt(n), .65):
            q = (1 + p) / 2
            for k in range(n // 2 + 1):
                two_j = n - 2 * k
                density = (1 - p*p)**(n/2 + two_j/2 + 1) / (1 - p*t)**(two_j+2)
                # Integrating over azimuth kills the off-diagonals.
                for r in range(two_j + 1):
                    prob = (comb(two_j, r) * ((1-t)/2)**r
                            * ((1+t)/2)**(two_j-r))
                    actual = (two_j + 1) * np.dot(wt / 2, density * prob)
                    expected = (2*q)**(n-k-r) * (2*(1-q))**(k+r)
                    np.testing.assert_allclose(actual, expected, rtol=2e-11, atol=1e-13)
    print("PASS thermal spin sectors versus Gibbs weights")


def check_abelian():
    # At lambda=1 sum the exact rank shortages, scaled by sqrt(n).
    n = 1024
    q = (1 + 1 / sqrt(n)) / 2
    limit = 2 * exp(-.5) / sqrt(2*pi) - erfc(1 / sqrt(2))
    weights = [comb(n, k) * q**k * (1-q)**(n-k) for k in range(n//2+1)]
    finite = sqrt(n) * sum(w * (n-2*k+1)/(n-k+1) for k, w in enumerate(weights))
    close(limit, .166630941175373)
    print(f"U(1) at a=1  scaled error: n={n} {finite:.6f}, limit {limit:.6f}")


def check_profile(t, wt):
    x = (t + 1) / 2
    for a in (0., 1., 2., 4.):
        f = np.dot(wt / 2, x*x * np.exp(-a*a * (1-x*x) / 2))
        # Direct spherical integration of the shifted normal, radius <= a+14.
        radius = (a + 14) * x[:, None]
        density = radius**2 * np.exp(-(radius**2 + a*a - 2*a*radius*t)/2)
        angular = density @ (wt * (1 - t*t) / 2) / sqrt(2*pi)
        close(np.dot(wt * (a + 14) / 2, angular), f)
        # Normalized Choi difference from the predicted limiting channel.
        choi = (f / 2) * np.array([[1, 0, 0, -1], [0, -1, 0, 0],
                                   [0, 0, -1, 0], [-1, 0, 0, 1]])
        close(np.linalg.eigvalsh(choi), [-f/2, -f/2, 0, f])
        delta, c = signed_coefficients(1024, (1 + a / 32) / 2)
        print(f"a={a:g}  F={f:.9f}  n=1024 exchange: delta={delta[0]:.6f}, c={c[0]:.6f}")
    print("PASS Gaussian angles and Bell spectrum")


if __name__ == "__main__":
    nodes, weights = np.polynomial.legendre.leggauss(96)
    check_exchange()
    check_thermal(nodes, weights)
    check_abelian()
    check_profile(nodes, weights)
