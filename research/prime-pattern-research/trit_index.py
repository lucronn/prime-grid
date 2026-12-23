"""Finite Dirichlet and changed-index checks for trit_index.md."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

import numpy as np

from binary_rank import timed
from character import jacobi
from dirichlet_lift import convolution, stretch
from inverse_block import certify, fibonacci_replay
from overlap_check import factor
from primitive import divisors
from structure import primes_through
from torsion_controls import candidates
from word_sigma import C, HIGH_BITS, SMALL
from zero_quadratics import matches, roots


SIGNS = roots(C, 6)
MAX_POWER = 36


def dirichlet():
    limit = 4096
    primes = primes_through(isqrt(limit))
    units = [int(gcd(n, prod(SIGNS)) == 1) for n in range(limit+1)]
    inputs = [n for n in range(1, limit+1) if units[n]]
    parts = {n: factor(n, primes) for n in inputs}
    mu = [0]*(limit+1)
    for n in inputs:
        if all(e == 1 for _, e in parts[n]):
            mu[n] = (-1)**len(parts[n])
    cubes = stretch(units, 3)
    tau = convolution(units, units)
    joint = [1]*(limit+1)
    corrected = joint.copy()
    for a in SIGNS:
        chi = [jacobi(a, n) if units[n] else 0 for n in range(limit+1)]
        trit = convolution(tau, chi)
        clean = convolution(mu, chi)
        assert trit == convolution(cubes, clean)
        for n in inputs:
            joint[n] = joint[n]*trit[n] % 3
            corrected[n] = corrected[n]*clean[n] % 3
    extra = lost = 0
    for n, row in parts.items():
        exact = all(matches(p, SIGNS) for p, _ in row)
        assert corrected[n] == int(exact)
        if joint[n] and not exact:
            assert any(e >= 3 for p, e in row)
            extra += 1
        if not joint[n] and exact:
            assert any(e >= 4 for p, e in row)
            lost += 1
    print("unit indices, convolution identities, cube extras, lost", len(inputs),
          len(inputs)*len(SIGNS), extra, lost)


def multiply_linear(poly, term, degree=1):
    poly[degree:] = (poly[degree:]+term*poly[:-degree]) % 3


def geometric(poly, step):
    """Multiply by 1/(1−x^step) in the truncated local series."""
    for residue in range(step):
        line = poly[residue::step]
        line[:] = np.cumsum(line) % 3


def half_filter(signs):
    """Compute (1+x)^[all negative] using only signed Walsh factors."""
    size = 2*MAX_POWER+1
    precision = 3**4
    assert precision >= size
    result = np.zeros(size, dtype=np.int64)
    result[0] = 1
    for mask in product((0, 1), repeat=4):
        chi = prod(s for s, selected in zip(signs, mask) if selected)
        parity = (-1)**sum(mask)
        # L(chi) has local factor (1−chi*x)^(-1).
        step = 1
        while step < size:
            numerator = -parity if step == 1 else parity
            exponent = numerator*pow(16*step, -1, precision) % precision
            degree = step
            while degree < size and exponent:
                exponent, count = divmod(exponent, 3)
                for _ in range(count):
                    multiply_linear(result, -chi, degree)
                degree *= 3
            step *= 2
    assert result[1] == int(all(s == -1 for s in signs)) and not any(result[2:])
    return result


def local_tests():
    halves = {row: half_filter(row) for row in product((-1, 1), repeat=4)}
    stats = Counter()
    for signs in product((-1, 1), repeat=8):
        allowed = int(all(s == -1 for s in signs))
        base = np.zeros(12*MAX_POWER+1, dtype=np.int64)
        base[0] = 1
        for s in signs:
            multiply_linear(base, -s)
        geometric(base, 1)
        central = base.copy()
        multiply_linear(central, prod(signs))
        fourth = central.copy()
        geometric(fourth, 8)
        parity_fourth = central.copy()
        multiply_linear(parity_fourth, -1, 16)
        geometric(parity_fourth, 24)
        multiply_linear(central, -1, 8)
        geometric(central, 24)
        ninth = base.copy()
        multiply_linear(ninth, -1, 10)
        geometric(ninth, 18)
        square = np.convolve(halves[signs[:4]], halves[signs[4:]]) % 3
        geometric(square, 4)
        for e in range(1, MAX_POWER+1):
            parity = int(e % 2 == 0 or allowed)
            assert base[8*e] == allowed
            assert fourth[4*e] == e*allowed % 3
            assert parity_fourth[4*e]**2 % 3 == parity
            assert central[12*e] == ninth[9*e] == square[2*e] == parity
            value = prod(sum(s**j*(e-j+1) for j in range(e+1)) for s in signs) % 3
            formula = prod(e//2+1 if s == -1 else int(e % 3 == 0) for s in signs) % 3
            assert value == formula
            stats["powers"] += 1
            stats["initial extra"] += bool(value) and not allowed
            stats["initial loss"] += allowed and not value
            stats["fourth loss"] += allowed and not fourth[4*e]
    print("local", dict(stats))


def divisor_tests(n, shifts):
    """Shared divisor set. Compute tau and mu by counting and inversion."""
    ds = divisors(n)
    tau = {}
    mu = {}
    for d in ds:
        proper = [t for t in tau if d % t == 0]
        tau[d] = 1+len(proper)
        mu[d] = (1 if d == 1 else 0)-sum(mu[t] for t in proper)
    initial = corrected = 1
    for a in shifts:
        values = [jacobi(a, d) for d in ds]
        initial *= sum(x*tau[n//d] for d, x in zip(ds, values))
        corrected *= sum(x*mu[n//d] for d, x in zip(ds, values))
    return initial % 3, corrected % 3


def mixtures():
    # This grid has fixed characters, independently of the target congruences.
    primes = primes_through(5000)
    good = [p for p in primes if p > 17 and matches(p, SIGNS)]
    bad = [p for p in primes if p > 17 and not matches(p, SIGNS)]
    assert good and bad
    stats = Counter()
    for exps in product(range(5), repeat=3):
        row = [(p, e) for p, e in zip([good[0], *bad[:2]], exps) if e]
        original = exact = parity = 1
        for p, e in row:
            signs = [jacobi(a, p) for a in SIGNS]
            coefficient = [1]+[0]*(9*e)
            for s in signs:
                for j in range(8, 0, -1):
                    coefficient[j] -= s*coefficient[j-1]
            for j in range(1, len(coefficient)):
                coefficient[j] += coefficient[j-1]
            original *= prod(sum(s**j*(e-j+1) for j in range(e+1)) for s in signs)
            exact *= coefficient[8*e]
            parity *= sum(coefficient[j]-(coefficient[j-10] if j >= 10 else 0)
                          for j in range(9*e, -1, -18))
        assert exact % 3 == int(all(matches(p, SIGNS) for p, e in row))
        assert parity % 3 == int(all(matches(p, SIGNS) or e % 2 == 0 for p, e in row))
        stats["cases"] += 1
        stats["initial"] += bool(original % 3)
        stats["exact"] += exact % 3
        stats["parity"] += parity % 3
    print("mixed", good[0], bad[:2], dict(stats))


def compare():
    times = Counter()
    with timed(times, "setup"):
        blocks = candidates()
    with timed(times, "TF97 setup"):
        trial = primes_through(97)
    with timed(times, "factored setup"):
        primes = primes_through(isqrt(150_000))
    labels = {n for _, row in blocks for n in row if factor(n, primes) == [(n, 1)]}
    for method in ("uniform", "TF17", "TF97", "divisors", "factored"):
        stats = Counter()
        for _, row in blocks:
            hit = False
            for n in row:
                with timed(times, method):
                    if method == "uniform":
                        keep = True
                    elif method == "TF97":
                        keep = all(n % p or n == p for p in trial)
                    elif any(n % p == 0 for p in SMALL[:6]):
                        keep = n in SMALL[:6]
                        stats["trial exits"] += 1
                    elif method == "TF17":
                        keep = True
                    elif method == "divisors":
                        initial, exact = divisor_tests(n, roots(n, 6))
                        stats["initial disagreements"] += bool(initial) != bool(exact)
                        keep = bool(exact)
                    else:
                        shifts = roots(n, 6)
                        keep = all(matches(p, shifts) for p, e in factor(n, primes))
                    if keep and not hit:
                        stats["tests"] += 1
                        hit = certify(n)
                        assert hit == (n in labels)
                        if hit:
                            assert fibonacci_replay(n)
                            stats["replays"] += 1
                stats["missed"] += not keep and n in labels
                stats["false"] += keep and n not in labels
        assert stats["missed"] == 0 and stats["replays"] == 6
        elapsed = times["setup"]+times[method]+times[method+" setup"]
        print(method, dict(stats), "ms", elapsed*1000)


if __name__ == "__main__":
    dirichlet()
    local_tests()
    mixtures()
    compare()
    for power in (1, 2, 4, 8, 9, 12):
        precision = 1
        while 25*precision <= power*HIGH_BITS:
            precision *= 3
        print("index, max literal bytes, precision", power, (power*HIGH_BITS+7)//8,
              precision)

