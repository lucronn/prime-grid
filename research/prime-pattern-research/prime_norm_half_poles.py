"""Translation-orbit, degree and disk checks for the two signed norm kernels."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod

from prime_norm_half_jump import first, second


PRIME = 1009
SLOTS = [(3+15*i, weight) for i, weight in enumerate((1, 0, 3, -5)) if weight]


def centers(k, extended):
    z = 2**(2*k-2)
    if not extended:
        return [-z]
    roots = [a for a in range(PRIME) if (a*a-a+1) % PRIME == 0]
    assert len(roots) == 2
    return [(z//2)*a % PRIME for a in roots]


def differences(horizontal, vertical):
    terms = Counter()
    for source, dx, dy in ((horizontal, 1, 0), (vertical, 0, 1)):
        for (a, b), weight in source.items():
            terms[a+dx, b+dy] += weight
            terms[a, b] -= weight
    return terms


def orbit(extended):
    k = 7
    z = 2**(2*k-2)
    poles = centers(k, extended)
    shifts = differences({(0, 0): 1, (1, 0): 3}, {(0, -1): -2, (1, 0): 5})
    source = {(0, 0): 1}
    dropped = {key: w for key, w in shifts.items() if key != (2, 0)}
    axes = [(offset, a, pole) for offset, (a, _), pole in product(shifts, SLOTS, poles)]
    assert all((32*(a+pole)+31) % PRIME for _, a, pole in axes)
    # At a point on just one factor, divide the cleared numerator by all
    # other factors. This evaluates the local coefficient independently of
    # any formula for partial fractions.
    by_second = {}
    for s in range(PRIME):
        by_second[second(s) % PRIME] = s
    residues = {name: Counter() for name in ("source", "difference", "dropped")}
    for target in axes:
        (dx, dy), a, pole = target
        for r in range(PRIME):
            rhs = (a+pole-first(r+dx)) % PRIME
            if rhs not in by_second:
                continue
            s = by_second[rhs]-dy
            factors = {((x, y), b, p): (first(r+x)+second(s+y)-b-p) % PRIME
                       for (x, y), b, p in axes}
            if sum(value == 0 for value in factors.values()) == 1:
                break
        else:
            raise AssertionError("No isolated point")
        assert factors[target] == 0
        normalizer = pow(prod(v for v in factors.values() if v), -1, PRIME)
        by_shift = Counter()
        for x, y in shifts:
            for b, weight in SLOTS:
                error = first(r+x)+second(s+y)-b
                numerator = (z//2)*(error+z//2) if extended else z
                remaining = prod(v for (off, label, _), v in factors.items()
                                 if off != (x, y) or label != b)
                by_shift[x, y] += weight*numerator*remaining
        for name, coefficients in zip(residues, (source, shifts, dropped), strict=True):
            value = sum(w*by_shift[key] for key, w in coefficients.items())
            residues[name][a, pole] += value*normalizer % PRIME
    for name, values in residues.items():
        assert all((value % PRIME == 0) == (name == "difference") for value in values.values())
    print("quadratic, factors, orbits", extended, len(axes), len(residues["source"]))


def kernel(k, s, extended):
    z = 2**(2*k-2)
    total = Fraction(0)
    for a, weight in SLOTS:
        e = second(s)-a
        if extended:
            value = Fraction((z//2)*(e+z//2), e*e-e*(z//2)+(z//2)**2)
        else:
            value = Fraction(z, z+e)
        total += weight*value
    return total


def interpolate(xs, ys, argument):
    return sum(y*Fraction(prod(argument-t for t in xs if t != x), prod(x-t for t in xs if t != x))
               for x, y in zip(xs, ys, strict=True))


def grid():
    for k, extended in product((7, 8), (False, True)):
        half = 2**(k-4)
        xs = range(-half, half)
        values = [kernel(k, x, extended) for x in xs]
        size = len(xs)-(4 if extended else 2)*len(SLOTS)
        assert any(interpolate(xs[:size], values[:size], x) != y
                   for x, y in zip(xs[size:], values[size:], strict=True))
        assert all(interpolate(xs, values, x) == y for x, y in zip(xs, values, strict=True))
        assert interpolate(xs, values, half) != kernel(k, half, extended)
        print("quadratic, grid width and insufficient interpolation size", extended, len(xs), size)


def evaluate(pair, quadratic, linear):
    """Evaluate a polynomial on a+bω with ω²=ω−1."""
    a, b = pair
    return quadratic*(a*a-b*b)+linear*a, quadratic*(2*a*b+b*b)+linear*b


def lift(quadratic, linear, rhs, bits):
    # Both coordinate derivatives are 1 modulo two. The two error digits
    # give the unique correction in the extension at each step.
    a = b = 0
    for j in range(bits):
        real, imaginary = evaluate((a, b), quadratic, linear)
        a += (real-rhs[0]) & (1 << j)
        b += (imaginary-rhs[1]) & (1 << j)
    actual = evaluate((a, b), quadratic, linear)
    assert all((u-v) % 2**bits == 0 for u, v in zip(actual, rhs, strict=True))
    return a, b


def valuation(pair):
    mask = pair[0] | pair[1]
    assert mask
    return (mask & -mask).bit_length()-1


def disks():
    stats = Counter()
    for k in (7, 8, 9):
        z = 2**(2*k-2)
        width = 2**(k-3)
        rs, ss = range(-width, width), range(-width//2, width//2)
        representatives = {second(s) % width: s for s in ss}
        assert len(representatives) == width
        for r, (a, _) in product(rs, SLOTS):
            s = representatives[(a-first(r)) % width]
            e = first(r)+second(s)-a
            for real, imag in ((-z, 0), (0, z//2), (z//2, -z//2)):
                order = valuation((e-real, -imag))
                assert k-3 <= order < 2*k
                for point, axis, coeffs, other in ((r, rs, (2, 1), second(s)),
                                                    (s, ss, (24, 9), first(r))):
                    x, y = lift(*coeffs, (a+real-other, imag), 2*k)
                    assert valuation((x-point, y)) == order
                    assert all((point-t) % 2**(order+1) for t in axis if t != point)
                    stats["pole distances"] += 1
                stats["extension"] += bool(imag)
                stats["exact hit"] += e == 0
    assert stats["exact hit"] and stats["extension"]
    print("disks", dict(stats))


def physical():
    k = 166_096_420
    assert 2+23 < k-4
    assert 365.25*86400*320*10**9*8 < 2**67
    print("degree above 2^, dense years above 2^", k-6, k-73)


if __name__ == "__main__":
    for variant in (False, True):
        orbit(variant)
    grid()
    disks()
    physical()
