#!/usr/bin/env python3
"""Numerical checks of complete-channel constructions.

Requires NumPy and the bundled check_channel_and_finite module. No download or
external solver. Tests the signed Clebsch-Gordan expressions against explicit
physical matrices, then checks large-spin limits and finite-size sign brackets.
Floating-point tests are not the proof of the asymptotic theorem.
"""
import math

import numpy as np

from check_channel_and_finite import (
    abelian_delta, assert_conserves, bath_basis, channel, coupled, mult,
)


def direct_rotation(n, t):
    """Physical invariant unitary with matched-pair rotations."""
    dim = 2**(n+1)
    unitary = np.zeros((dim, dim))
    for j2, copies in coupled(bath_basis(n)).items():
        a, b = mult(n, j2-1), mult(n, j2+1)
        block = np.eye(a+b)
        for i in range(min(a, b)):
            block[i, i] = block[a+i, a+i] = t
            block[i, a+i] = -math.sqrt(1-t*t)
            block[a+i, i] = math.sqrt(1-t*t)
        for m2 in range(-j2, j2+1, 2):
            basis = np.column_stack([states[m2] for _, _, states in copies])
            unitary += basis @ block @ basis.T
    return unitary


def signed_coefficients(n, q):
    """Return quadratic coefficients [constant, linear, quadratic] in t.

    Sum exact signed conditional CG identities over all bath spin/weight
    sectors, including small j with absent branches omitted. The only
    approximation is floating-point evaluation of the finite sums.
    """
    beta = (1-q)/q
    delta, coh = np.zeros(3), np.zeros(3)
    weight_sum = 0.
    for j2 in range(n % 2, n+1, 2):
        g, gm, gp = mult(n, j2), mult(n, j2-2), mult(n, j2+2)
        minus, plus = min(g, gm)/g, min(g, gp)/g
        overlap = min(minus, plus)
        residual = 1-max(minus, plus)
        difference = abs(minus-plus)
        r = np.arange(j2+1, dtype=float)

        u = (r+1)/(j2+1)
        v = (j2-r)/(j2+1)
        x = (j2+1-r)/(j2+1)
        y = r/(j2+1)
        low = v*r/(j2-1)*minus if gm and j2 > 1 else np.zeros_like(r)
        high = u*(j2+1-r)/(j2+3)*plus
        leak = low+high

        # A2 = (1-plus)+plus*t^2, D2 = (1-minus)+minus*t^2,
        # AD = residual+difference*t+overlap*t^2, for nested matched labels.
        d0 = leak + u*u*(1-plus) + v*v*(1-minus) + 2*u*v*residual
        d1 = 2*u*v*difference
        d2 = -leak + u*u*plus + v*v*minus + 2*u*v*overlap
        c0 = -leak + x*u*(1-plus) + y*v*(1-minus) + (x*v+y*u)*residual
        c1 = (x*v+y*u)*difference
        c2 = leak + x*u*plus + y*v*minus + (x*v+y*u)*overlap

        top = (n+j2)//2
        # Initial sector weights safely evaluated even for large n.
        log_top = math.log(g) + top*math.log(q) + (n-top)*math.log1p(-q)
        weights = np.exp(log_top + r*math.log(beta))
        weight_sum += np.sum(weights)
        delta += np.array([weights @ d0, weights @ d1, weights @ d2])
        coh += np.array([weights @ c0, weights @ c1, weights @ c2])
    assert abs(weight_sum-1) < 1e-9, (n, q, weight_sum)
    return delta, coh


def eval_quad(coeff, t):
    return float(coeff @ np.array([1., t, t*t]))


def zero_coherence_abelian(n):
    """Exchange maximally, retaining down suffix versus up prefix."""
    d = 2**n
    unitary = np.eye(2*d)
    for k in range(n+2):
        down = [d+i for i in range(d) if n-i.bit_count() == k]
        up = [i for i in range(d) if n-i.bit_count() == k-1]
        count = min(len(down), len(up))
        if count == 0:
            continue
        # Down residuals are the last labels, up residuals the first.
        for a, b in zip(down[:count], up[-count:]):
            unitary[a, a] = unitary[b, b] = 0.
            unitary[a, b] = unitary[b, a] = 1.
    return unitary


def direct_tests():
    err = 0.
    for n in range(1, 8):
        abelian = zero_coherence_abelian(n)
        assert_conserves(abelian, n, full=False)
        qs = (.51, .6, .7, .8, .9)
        terms = {q: signed_coefficients(n, q) for q in qs}
        for t in (-.7, -.1, 0., .1, .7):
            unitary = direct_rotation(n, t)
            assert_conserves(unitary, n)
            for q in qs:
                d, c, _ = channel(unitary, n, q)
                dp, cp = terms[q]
                err = max(err, abs(d-eval_quad(dp, t)), abs(c-eval_quad(cp, t)))
        for q in qs:
            d, c, _ = channel(abelian, n, q)
            assert abs(d-abelian_delta(n, q)) < 1e-12
            assert abs(c) < 1e-12
    assert err < 1e-12
    print("PASS direct rotations versus signed formula, n=1..7, 5 q, 5 t;")
    print(f"     maximum absolute discrepancy {err:.3e}.")
    print("PASS zero-coherence Abelian permutations, n=1..7, 5 q.")


def bisect_zero(coeff, lo, hi):
    """Numerical root within a sign bracket; analytic existence is separate."""
    assert eval_quad(coeff, lo) < 0 < eval_quad(coeff, hi)
    for _ in range(60):
        mid = (lo+hi)/2
        if eval_quad(coeff, mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def large_spin_tests():
    print("q      n      target nδ       adjusted nδ      n*c at t=k*/n")
    # At q=.6 convergence is slower. For the finite numerical illustration
    # use a wider bracket there; the theorem uses a bounded bracket for each
    # fixed q in the asymptotic regime.
    for q in (.6, .7, .75, .8, .9):
        beta, mu = (1-q)/q, q-.5
        sharp = 2*(1-q)/(2*q-1)**2
        bare = 1/(2*mu)-sharp
        kstar = -bare/(1-beta)
        for n in (128, 512, 2048) if q > .6 else (2048,):
            d, c = signed_coefficients(n, q)
            lo, hi = (kstar-1)/n, (kstar+1)/n
            if q == .6:
                lo, hi = (kstar-5)/n, (kstar+5)/n
            root = bisect_zero(c, lo, hi)
            assert abs(eval_quad(c, root)) < 1e-13
            scaled_delta = n*eval_quad(d, root)
            corrected = n*eval_quad(c, kstar/n)
            print(f"{q:.2f} {n:5d} {sharp:15.8f} {scaled_delta:16.8f} {corrected:17.8f}")
            if n == 2048 and q > .6:
                assert abs(scaled_delta-sharp) < .012
                assert abs(corrected) < .006
                assert abs(n*c[0]-bare) < .004
                assert abs(c[1]-(1-beta)) < .008
            elif q == .6:
                assert abs(scaled_delta-sharp) < 1.2
                assert abs(corrected) < .7
    print("PASS finite sign brackets, numerical coherence roots, and scaling checks.")
    print("These finite floating-point observations do not replace the proof.")


if __name__ == "__main__":
    direct_tests()
    large_spin_tests()
