"""Transported endpoint reflections and exact signed window controls."""

from collections import Counter
from fractions import Fraction
from random import Random

from prime_norm_window_bilateral import POLYS, WHEEL, psi, shift_code
from prime_norm_window_joint import value
from prime_norm_window_pairing import rotate


def p(z):
    return 16*z*z+25*z+9


def q(u):
    return 18*u*u+u


def inverse_table(poly, modulus):
    inverse = [None]*modulus
    for i in range(modulus):
        j = poly(i) % modulus
        assert inverse[j] is None
        inverse[j] = i
    return inverse


def raw_box(size):
    width = 8*size
    first = 0
    for x in range(width):
        count = (61*size-1-x)//width-(-61*size-x)//width
        if count % 2:
            first ^= 1 << (value(2*x, 0) % width)
    result = 0
    for v in range(width):
        count = (29*size-1-v)//width-(-29*size-v)//width
        if count % 2:
            result ^= rotate(first, psi(v), width)
    return result


def inside(z, modulus):
    return (z+modulus//4) % modulus < modulus//2


def reflection():
    stats = Counter()
    for total in (64, 4096):
        length = (total-10)//18
        for size in (total, total//2):
            modulus = size//2
            ip = inverse_table(p, modulus)
            iq = inverse_table(q, modulus)
            lifted = inverse_table(p, size)
            raw = raw_box(size)
            residues = range(size) if total == 64 else range(13, size, 61)
            for target in residues:
                answer = raw >> (8*target+6) & 1
                endpoint = lifted[(target+size//4) % size]
                extra = (endpoint+size//8) % size < size//4
                z = [ip[(target-q(i)) % modulus] for i in range(modulus)]
                partner = [iq[(target-p(-1-x)) % modulus] for x in z]
                direct = crossings = singles = alternate = 0
                for u in range(1, length+1):
                    v = partner[u]
                    assert partner[v] == u and (v ^ u) & 1
                    hit = inside(z[u], modulus)
                    assert inside(z[v], modulus) == hit
                    assert inside(z[(v+modulus//2) % modulus], modulus) != hit
                    direct ^= hit
                    if 1 <= v <= length:
                        stats["paired"] += 1
                    else:
                        crossings ^= hit
                        mirror = (v+modulus//2) % modulus
                        if 1 <= mirror <= length:
                            singles ^= u % 2
                            stats["opposite"] += 1
                        else:
                            singles ^= hit
                            stats["single"] += 1
                        if v == modulus//2:
                            alternate ^= 1
                assert answer == (extra ^ direct) == (extra ^ crossings) == (extra ^ singles)
                if alternate:
                    opposite = lifted[(target-size//4) % size]
                    flipped = (opposite+size//8) % size < size//4
                    assert (flipped ^ extra) == inside(z[modulus//2], modulus)
                stats["extra pairs"] += alternate
                stats["bad endpoint"] += extra
                stats["targets"] += 1
    assert stats["bad endpoint"] and stats["extra pairs"]
    print("reflection", dict(stats))


def valuation(number):
    assert number
    return (number & -number).bit_length()-1


def slopes():
    modulus = 1 << 13
    rng = Random(259)
    ip = inverse_table(p, modulus)
    iq = inverse_table(q, modulus)
    stats = Counter()
    for _ in range(1024):
        target, center = rng.randrange(modulus), rng.randrange(modulus)
        points = rng.sample(range(modulus), 3)
        derivatives = []
        for u in points:
            z = ip[(target-q(u)) % modulus]
            v = iq[(target-p(center-z)) % modulus]
            dz = -(36*u+1)*pow(32*z+25, -1, modulus) % modulus
            dv = (36*u+1+(32*center+50)*dz)*pow(36*v+1, -1, modulus) % modulus
            derivatives.append((dz, dv))
        i, j, k = points
        a, b, c = [d[1] for d in derivatives]
        if valuation(i-j) < 10:
            assert valuation(a-b) == 3+valuation(i-j)
            stats["secants"] += 1
        for z_weight, v_weight in ((2, 1), (0, 1), (4, 3)):
            f, g, h = [z_weight*dz+v_weight*dv for dz, dv in derivatives]
            gap = (i-j)*(i-k)*(j-k)
            if valuation(gap) < 9:
                numerator = f*(j-k)-g*(i-k)+h*(i-j)
                assert valuation(numerator) == 4+valuation(gap)
                stats["divided differences"] += 1
    print("slopes", dict(stats))


def weighted_runs():
    stats = Counter()
    for degree, poly in ((1, 3), (2, 7), (3, 11), (4, 19)):
        n = (1 << degree)-1
        weights = [1]
        for _ in range(n-1):
            weights.append(shift_code(weights[-1], 1, poly))
        assert shift_code(weights[-1], 1, poly) == 1
        for period in (4, 8, 9):
            for pattern in range(1 << period):
                bits = [(pattern >> j) & 1 for j in range(period)]
                sums = []
                for i in range(period):
                    word = 0
                    for j, weight in enumerate(weights):
                        word ^= weight*bits[(i+j) % period]
                    sums.append(word)
                changes = 0
                for i, word in enumerate(sums):
                    delta = bits[i] ^ bits[(i+n) % period]
                    assert delta == word ^ shift_code(sums[(i+1) % period], 1, poly)
                    changes += delta
                nonzero = sum(bool(word) for word in sums)
                assert degree*changes <= (degree+1)*nonzero
                stats["equality"] += changes > 0 and degree*changes == (degree+1)*nonzero
                stats["patterns"] += 1
    print("runs", dict(stats))


def affine_ranks():
    stats = Counter()
    for w, n in enumerate((65535, 65528)):
        d = 1 << 1429
        half = 1 << 1428
        for z in (0, 3, 15, 16385, d-7):
            for v in (0, 33, d-5):
                kappa = WHEEL*pow(32*z+25, -1, d) % d
                other = (kappa+(half >> valuation(n))) % d
                assert other % 32 == kappa % 32
                def overlap(step):
                    shift = n*step % d
                    return abs(shift-half)
                assert overlap(kappa)+overlap(other) == half
                high = 1 << 1500
                for center in (-1, 0, 9):
                    eta = (32*center+50)*kappa*pow(36*v+1, -1, d) % d
                    for j in (0, 1, n//2, n-1, n):
                        x = z+high*j*kappa
                        y = v+high*j*eta
                        assert (p(x)-p(z)-high*WHEEL*j) % (high*d) == 0
                        assert (q(y)-q(v)-(32*center+50)*(x-z)) % (high*d) == 0
                        stats["rank lifts"] += 1
                stats["half overlaps"] += 1
        fraction = Fraction(2**w, 9)
        degree = 16 if not w else 13
        print("survivor lower limits", w, (1-fraction)/4,
              degree*(1-fraction)/(2*(degree+1)))
    print("affine", dict(stats))


if __name__ == "__main__":
    reflection()
    slopes()
    weighted_runs()
    affine_ranks()

