"""Replay the character obstruction and prime valuations for the common Gaussian orbit."""

from math import gcd, lcm, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_gaussian_shared import aggregate, coordinates, double, label, norm, plus, recurrence, start, width_check
from grid_pell_six import primes_through


def angular_profile(r, indices, scale, primes):
    """Quartic projections of a product of oriented Gaussian labels."""
    result = []
    for q in primes:
        g = 2
        while pow(g, (q - 1) // 2, q) == 1:
            g += 1
        root = pow(g, (q - 1) // 4, q)
        assert root * root % q == q - 1
        for unit in (root, -root):
            residue = 1
            for t in indices:
                a, b = coordinates(r, t)
                residue = residue * (1 + scale * (a + unit * b)) % q
            assert residue
            result.append(pow(residue, (q - 1) // 4, q))
    return result


def collision():
    r, s, w = 6, 373, 323323
    width_check(r, s, w)
    scale = w << s
    left = [0, 2, 4, 6, 12, 15, 20, 21, 25, 33, 40, 42, 43, 55]
    right = [1, 5, 17, 23, 24, 26, 28, 30, 34, 41, 48, 52, 54, 58]
    assert len(left) == len(right) and not set(left).intersection(right)
    factors = [901] + [1 + (15 << (3 * r + 2 + j)) ** 2 for j in range(r)]
    assert prod(factors) == norm(r)
    primes = sorted({int(p) for n in factors for p, _ in fmpz(n).factor()})
    assert all(p % 4 == 1 and fmpz(p).is_prime() for p in primes)
    assert angular_profile(r, left, scale, primes) == angular_profile(r, right, scale, primes)
    print("Rational primes in C, matched orientations", len(primes), 2 * len(primes))
    for group in (left, right):
        labels = {i: fmpz(label(r, i, scale)) for i in group}
        hits = [i for i, n in labels.items() if pow(fmpz(3), (n - 1) // 2, n) == n - 1]
        joint = aggregate(r, s, w, prod(labels.values()))
        assert hits == ([20] if group == left else [])
        assert joint == prod(labels[t] for t in hits)
        assert joint % 15 == pow(2, len(hits), 15)
        assert gcd(int(prod(labels.values()) % norm(r)), norm(r)) == 1
        print("Size, prime positions, gcd mod 15", len(group), hits, int(joint % 15))
    x, z = start(w * norm(r), 15)
    assert recurrence(x, z, s, 15) == 1


def rational_checks():
    """Screen all q through 65,536 together. Check point counts by enumeration."""
    d = lcm(*(j for j in range(1, 128, 2) if gcd(j, 15) == 1))
    moduli = np.array(primes_through(65536)[3:], dtype=np.int64)
    assert len(moduli) == 6539 and moduli[0] == 7
    # Modular products in the shared formulas stay below 2^36 here.
    p, q = (1, 0), (4, 1)
    for bit in bin(d)[2:]:
        mid = plus(p, q, moduli)
        if bit == "0":
            p, q = double(p, moduli), mid
        else:
            p, q = mid, double(q, moduli)
    for s in range(4, 8):
        f = 1 << s
        v = recurrence(*p, s, moduli)
        hits = list(map(int, moduli[v == 0]))
        positive = []
        for prime in hits:
            assert recurrence(*start(d, prime), s, prime) == 0
            assert prime % (2 * f) == 1 and prime >= (f - 1) ** 2
            x = np.arange(prime, dtype=np.int64)
            roots = np.bincount((x * x) % prime, minlength=prime)
            size = 1 + int(roots[(x ** 3 - 225 * x) % prime].sum())
            assert size % (f * f) == 0
            sign = -1 if (size // (f * f)) % 2 else 1
            assert all(pow(a, (prime - 1) // 2, prime) == sign % prime for a in (3, 5))
            if sign == 1:
                positive.append(prime)
        print("s, all prime hits, square cases", s, hits, positive)


def target():
    r, s = 23, 117691511
    w = fmpz.primorial_ui(1 << 25) // 30
    assert w % 15 == 2 and pow(2, s, 15) * int(w % 15) % 15 == 1
    c = fmpz(norm(r))
    rough = c
    while (common := rough.gcd(w)) > 1:
        rough //= common
    smooth = c // rough
    factors = [fmpz(1 + (15 << (71 + j)) ** 2) for j in range(r)]
    residuals = [p // p.gcd(smooth) for p in factors]
    assert prod(residuals) == rough and rough.bit_length() == 3407
    caps = [1 if p.is_prime() else (p.bit_length() - 1) // 25 for p in residuals]
    assert sum(caps) == 103
    dimension = 488
    assert 2 ** dimension > (dimension + 1) * 5 ** (2 * sum(caps))
    print("Distinct rough prime bounds", caps, sum(caps))
    print("Upper bound on independent additive statistics", dimension - 1)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    collision()
    rational_checks()
    target()
    print("CPU seconds", process_time() - start_time)
