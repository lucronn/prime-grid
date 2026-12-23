"""Common-denominator rotations of the signed norm chart, including inverse ownership."""

from collections import Counter
from math import gcd, isqrt, prod
from random import Random

import numpy as np
from flint import fmpz_poly

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle import addresses
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact import (
    centered, evaluate, parameters, relation, rows_at, solve, unit_root, words,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow import simple_roots


SPLIT = (7, 13, 19, 31, 37, 43, 61, 67, 73, 79, 97, 103)
BINARY = ((1, 2), (2, 1), (4, 1), (8, 1), (16, 5), (32, 3), (64, 3), (128, 5))


def multiply(z, t):
    x, y = z
    a, b = t
    return a*x-3*b*y, b*x+a*y


def conjugate(z):
    return z[0], -z[1]


def norm(z):
    return z[0]**2+3*z[1]**2


def prime_pair(p):
    for y in range(1, isqrt(p//3)+1):
        x = isqrt(p-3*y*y)
        if x*x+3*y*y == p:
            return x, y
    raise AssertionError("no split representation")


def normalize(z, d):
    a, b = z
    assert b % 4 == 0 and norm(z) == d*d and d % 2
    return (a, b) if (a-d) % 4 == 0 else (-a, -b)


def generators(pair):
    d = norm(pair)
    rot = normalize(multiply(pair, pair), d)
    return d, ((d, 0), rot, conjugate(rot))


def apply(z, xy):
    x, y = xy
    a, b = z
    return a*x-3*(b//2)*y, 2*b*x+a*y


def inverse_keys(label, source, bits, d, rotations):
    modulus = 1 << bits
    y = unit_root(label, source, bits+2)
    inverse = pow(d, -1, modulus)
    return [(apply(conjugate(z), (source, y))[0]*inverse) % modulus for z in rotations]


def check_first_owners(factors, bits, d, x, y):
    """Reconstruct selected forward products from the mixed-radix inverse enumeration."""
    modulus = 1 << bits
    classes = modulus//2
    first = np.full(classes, len(x), dtype=np.int64)
    np.minimum.at(first, (x % modulus) >> 1, np.arange(len(x)))
    assert np.all(first < len(x))
    assert np.array_equal(x[first] % modulus, 2*np.arange(classes)+1)
    indices = first.copy()
    a, b = np.ones(classes, dtype=np.int64), np.zeros(classes, dtype=np.int64)
    stride = len(x)
    for _, choices in reversed(factors):
        stride //= len(choices)
        digit, indices = np.divmod(indices, stride)
        step = np.asarray(choices, dtype=np.int64)[digit]
        u, v = multiply((a, b), (step[:, 0], step[:, 1]))
        a, b = u % (2*modulus), v % (2*modulus)
    assert stride == 1 and np.all(b % 4 == 0)
    forward = apply((a, b), (x[first] % modulus, y[first] % modulus))
    assert np.all(forward[0] % modulus == d % modulus)
    assert np.all(forward[1] % modulus == d*unit_root(-1, 1, bits+2) % modulus)
    print("first owners returning to signed source", classes)


def coverage(factors, bits):
    """Apply the selected rotations to a single source through the signed low chart."""
    modulus = 1 << bits
    x = np.array([1], dtype=np.int64)
    y = np.array([unit_root(-1, 1, bits+2) % modulus], dtype=np.int64)
    d = 1
    for den, choices in factors:
        d *= den
        inv = pow(den, -1, modulus)
        points = [apply(conjugate(z), (x, y)) for z in choices]
        x, y = (np.concatenate(axis)*inv % modulus for axis in zip(*points))
    assert d**8 < 1 << 517
    assert np.all((x & 1) == 1) and np.all((y & 3) == 1)
    assert np.all((4*x*x+3*y*y+1) % modulus == 0)
    for b in range(2, bits+1):
        count = np.bincount((x >> 1) % (1 << (b-1)), minlength=1 << (b-1))
        missing = int(np.count_nonzero(count == 0))
        if missing:
            print("orientations, denominator, bits fully covered, next missing, next max",
                  len(x), d, b-1, missing, int(count.max()))
            check_first_owners(factors, b-1, d, x, y)
            return b-1
    raise AssertionError("increase the tested quotient")


def menu(primes):
    """All numerator choices, with repeated orientations deduplicated."""
    choices = {(1, 0)}
    for p in primes:
        _, steps = generators(prime_pair(p))
        choices = {multiply(z, v) for z in choices for v in steps}
    assert len(choices) == prod(2*e+1 for e in Counter(primes).values())
    return sorted(choices)


def divide(z, pair):
    x, y = multiply(z, conjugate(pair))
    p = norm(pair)
    if x % p or y % p:
        return None
    return x//p, y//p


def recover(x, y, primes):
    """Remove the known split wheel content, normalizing the unit by the signed chart."""
    z = (2*x, y)
    for p in primes:
        pair = prime_pair(p)
        for _ in range(2):
            quotient = divide(z, pair)
            if quotient is None:
                quotient = divide(z, conjugate(pair))
            assert quotient is not None
            z = quotient
    if z[1] % 4 == 3:
        z = -z[0], -z[1]
    assert z[0] % 2 == 0 and z[1] % 4 == 1
    return z[0]//2, z[1]


def owners(label, bits, denominator, rotations):
    inverse = inverse_keys(label, 1, bits, denominator, rotations)
    table = {}
    for key, z in zip(inverse, rotations):
        table.setdefault(key, z)
    assert len(table) == 1 << (bits-1)
    return table


def small():
    stats = Counter()
    for primes, bits in (((7,), 2), ((7, 13), 3), ((7, 7, 13), 3)):
        den = prod(primes)
        rotations = menu(primes)
        for label in range(7, 20000, 24):
            if gcd(label, den) != 1 or (label+1) % (8 << bits):
                continue
            table = owners(label, bits, den, rotations)
            count = 0
            for x in range(1, isqrt(label//4)+1, 2):
                y = isqrt((label-4*x*x)//3)
                if 4*x*x+3*y*y != label:
                    continue
                y = y if y % 4 == 1 else -y
                count += 1
                hits = 0
                for z in rotations:
                    a, c = apply(z, (x, y))
                    if (a-den) % (1 << bits):
                        continue
                    assert 4*a*a+3*c*c == den*den*label and c % 4 == den % 4
                    assert recover(a, c, primes) == (x, y)
                    hits += 1
                    if z == table[x % (1 << bits)]:
                        stats["accepted"] += 1
                        stats["negative transformed"] += a < 0
                        stats["imprimitive"] += gcd(x, y) > 1
                assert hits
                stats["duplicate visits"] += hits-1
            stats["physical"] += count
            stats["multiple records"] += count > 1
    assert stats["physical"] == stats["accepted"]
    assert all(stats[key] for key in ("negative transformed", "imprimitive",
                                      "multiple records", "duplicate visits"))
    print("small inverse", dict(stats))


def scaled_probe(k, d, b, wheel, primes, base, lows, highs, shifts, source, split, table, stats):
    den = prod(split)
    bits = len(table).bit_length()
    modulus = 1 << (4*b)
    weights, index, margin = parameters(k, d, b, 2, lows[-1].bit_length())
    assert margin > 0
    root = unit_root(base, source, 4*b)
    rows = rows_at(root, source, d, b, prod(primes), 2)
    coeff, spare, _ = relation(rows, weights, 4*b, index)
    height = sum(w*abs(v) for w, v in zip(weights, coeff))
    assert 2*height*den*den < modulus
    stats["min remaining bits"] = min(stats.get("min remaining bits", spare),
                                      4*b-(height*den*den).bit_length())
    result = []
    for slot, (low, high, shift) in enumerate(zip(lows, highs, shifts)):
        label = base+(wheel << (d+1))*shift
        assert prod(primes)*(label-base) == (8 << (2*k))*high-(2 << d)*low
        alpha, beta, gamma, delta = evaluate(coeff, low)
        y = unit_root(label, source, 4*b)
        phase = source*(alpha+beta*source)+(gamma+delta*source)*y
        target = centered(den*den*phase, modulus)
        stats["slot visits"] += 1
        if abs(target) > den*den*height:
            continue
        stats["quartics"] += 1
        a = fmpz_poly([-target, den*alpha, beta])
        c = fmpz_poly([den*gamma, delta])
        poly = 3*a*a-fmpz_poly([den*den*label, 0, -4])*c*c
        assert poly and poly.degree() <= 4
        for root_x, _ in poly.roots():
            x = int(root_x)
            residual = den*den*label-4*x*x
            if residual <= 0 or (x-den*source) % (1 << b):
                continue
            y = isqrt(residual//3)
            if 3*y*y != residual:
                continue
            y = y if y % 4 == den % 4 else -y
            if a(x)+c(x)*y:
                continue
            u, v = recover(x, y, split)
            if u <= 0 or apply(table[u % (1 << bits)], (u, v)) != (x, y):
                continue
            assert 4*u*u+3*v*v == label
            stats["wrong scale"] += target != centered(phase, modulus)
            stats["wrong sign"] += a(x)-c(x)*y != 0
            result.append((slot, u, abs(v), gcd(u, v) == 1))
    return sorted(result)


def panels():
    for k, primitive in ((384, True), (512, False)):
        d = k-4
        b = (2*d-1)//3
        split = (7, 7, 13)
        wheel, den = 3*7*13, prod(split)
        primes, bits = (67, 71), 3
        shared = 2 << d
        limit = 1 << (2*k)
        step = shared*wheel
        highs, small_offsets, shifts = addresses(step, 8*limit, 64, primes, (1, 1))
        lows = [u//shared for u in small_offsets]
        rng = Random(106*k+wheel)
        target = 1 if primitive else 3
        while True:
            x = rng.randrange(4 << (k-4), 5 << (k-4), 2)+1
            if not x % 3:
                continue
            value = ((1 << d)-1-4*x*x)*pow(3, -1, shared) % shared
            y = rng.choice(simple_roots(1, 0, -value, d+1)) % (1 << d)+(rng.randrange(4) << d)
            if (gcd(x, y) == 1) == primitive and gcd(4*x*x+3*y*y, den) == 1:
                break
        base = 4*x*x+3*y*y-step*shifts[target]
        assert 0 < base and base+step*shifts[-1] < limit and base % 24 == 7
        table = owners(base, bits, den, menu(split))
        signed = y if y % 4 == 1 else -y
        z = table[x % (1 << bits)]
        source = apply(z, (x, signed))[0]*pow(den, -1, 1 << b) % (1 << b)
        stats = Counter()
        oracle_stats = Counter()
        for key in (source, (source+(1 << bits)) % (1 << b)):
            assert key % (1 << bits) == 1
            actual = scaled_probe(k, d, b, wheel, primes, base, lows, highs, shifts,
                                  key, split, table, stats)
            oracle = []
            originals = inverse_keys(base, key, b, den, table.values())
            assert len(set(originals)) == len(table)
            for child in originals:
                oracle.extend(solve(k, d, b, wheel, primes, base, lows, highs,
                                    shifts, child, oracle_stats))
            assert actual == sorted(oracle) and words(actual) == words(oracle)
            if key == source:
                assert (target, x, y, primitive) in actual
            stats["records"] += len(actual)
            stats["primitive"] += sum(v[-1] for v in actual)
        print("k, scaled groups, unscaled groups", k, 2, oracle_stats["reductions"], dict(stats))


if __name__ == "__main__":
    binary = []
    for i, pair in enumerate(BINARY):
        d, steps = generators(pair)
        binary.append((d, steps[:2] if not i else steps[1:]))
    assert coverage(binary, 11) == 9
    for n, bits in ((11, 15), (12, 17)):
        assert coverage([generators(prime_pair(p)) for p in SPLIT[:n]], 21) == bits
    small()
    panels()
