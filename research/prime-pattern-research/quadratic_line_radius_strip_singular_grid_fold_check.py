"""Signed seed lifts and dyadic orientations for the folded 32nd bit."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_quartet_check import (
    BASES, certify, is_prime, primes, search, signed,
)


P = 2**32
B = 2**25
TAGS = (1, 5, 13, 17, 25, 29)


def lucas_prime(n):
    # Check the complete trace criterion at the coarser 28-bit seed modulus.
    x, y = 1, 0
    for bit in bin((n+1)//4)[2:]:
        x, y = (x*x+3*y*y) % n, 2*x*y % n
        if bit == "1":
            x, y = (2*x+3*y) % n, (x+2*y) % n
    modulus = 8*B
    assert x == 0 and (n+1) % modulus == 0 and n < modulus**3//4
    a, b = divmod((n+1)//modulus+modulus//2, modulus)
    disc = (b-modulus//2)**2+4*a
    assert not a or isqrt(disc)**2 != disc


def seeds(d, trial):
    center = 2**(d+2)
    bound = isqrt(center-1)
    result = []
    stats = Counter()
    # Give each sign pair the representative congruent to one modulo 4B.
    for i in range(-((bound+1)//(4*B)), (bound-1)//(4*B)+1):
        w = 1+4*B*i
        if w % 3 == 0:
            continue
        n = center-w*w
        assert 0 < n < 2**69 and n % (8*B) == 8*B-1
        if is_prime(n):
            lucas_prime(n)
            marked = True
            stats["prime"] += 1
        else:
            marked, how = certify(n, trial)
            stats[how] += 1
            stats["extra"] += marked
        if marked:
            result.append(w)
    print("Base, seeds, marks, methods", d, sum(stats.values())-stats["extra"],
          len(result), dict(stats))
    return result


def residue(w, d, exponent):
    # Raise a root of T^2-wT+2^d in the small quotient modulo 36.
    c = pow(2, d, 36)
    a, b = 1, 0
    for bit in bin(exponent)[2:]:
        a, b = (a*a-c*b*b) % 36, (2*a*b+w*b*b) % 36
        if bit == "1":
            a, b = -c*b % 36, (a+w*b) % 36
    return signed(2*a+w*b)


def orientation(w, d, q):
    # Normalize by the inverse odd exponent, then strip four binary digits.
    value = pow(w, 2*q*pow(d, -1, P//8), P)
    j = 0
    for bit in range(4):
        power = pow(value, 8 >> bit, P)
        assert power in (1, 1+P//2)
        if power != 1:
            j += 1 << bit
            value = value*pow(9, -(B << bit), P) % P
    assert value == 1 and pow(9, B*d*j, P) == pow(w, 2*q, P)
    return j//8


def check():
    trial = list(primes(2**23))
    stock = {d: seeds(d, trial) for d in BASES}
    counts = Counter()
    for q in search():
        odd = set()
        for d in BASES:
            inverse = {residue(y, q, d): y for y in TAGS}
            assert len(inverse) == 6
            for w in stock[d]:
                source = inverse[residue(w, d, q)]
                odd ^= {(orientation(w, d, q), source)}
        print("q, lower and upper sources", q,
              [sorted(y for side, y in odd if side == i) for i in (0, 1)])
        counts.update(side for side, _ in odd)
    print("Total lower and upper", counts[0], counts[1])
    assert counts[0] == counts[1] == 17


if __name__ == "__main__":
    check()
