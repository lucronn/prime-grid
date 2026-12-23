"""Quantitative joint-symbol bounds, marked self lifts and small prime witnesses."""

from itertools import count
from math import gcd, prod

import gmpy2 as mp
from flint import arb, ctx, fmpz

from gfn_symbol_height import AXES, LIMIT
from structure import primes_through


HALF = 2**23
CAPS = {"full": 65070000, "half": 115400000}
MODULUS = 105 * 2**16


def interval(x_bits, cost_bits):
    """cost_bits bounds degree exponent plus relative interval-width loss."""
    margin = x_bits // 2 - cost_bits - 28 - 80
    count_bits = x_bits - cost_bits - 28 - 1
    assert margin > 1 and count_bits > 100
    return margin, count_bits


def bounds():
    primes = primes_through(LIMIT)
    primorial = prod(primes)
    assert (len(primes), primorial.bit_length()) == (6796, 98099)
    assert 2**25 * 3 * (primorial // 2) < 2**98125
    log_two = arb(2).log()
    low = arb(3256033567 << 8).log() * HALF / log_two
    high = arb(3536515888 << 8).log() * HALF / log_two
    # Adding one to the power changes its log2 by less than 0.1 bit.
    assert 332192806 < low < high < arb("333192838.9")
    assert 199999 * log_two > 2**16 and 333192840 * log_two < 2**28
    fixed = 98102 + 23 * len(primes)
    assert fixed == 254410
    assert (40 * 2**24 + 1) * HALF < 2**53
    print("First margin and count exponent", interval(200000, 98125))
    for mode, cap in CAPS.items():
        rank = 2**22 if mode == "full" else 2**21
        max_extra = (cap - 49) // 24
        degree_plus_high = fixed + 24 * rank + cap
        log_rd = degree_plus_high + 49050 + 1 + 27 + max_extra * 2**30
        forbidden = max_extra * 2**53 + 333192839 + 98099
        assert max_extra < 5000000 and forbidden < 2**76
        assert log_rd < 2**53
        bracket = (1 / (2 * arb.pi()) + arb(3) / 2**16) * log_rd * log_two
        bracket += 2**28 / (8 * arb.pi()) + 1 / (4 * arb.pi()) + arb(6) / 2**16
        assert bracket < 2**51 and 2 * arb(2).sqrt() * bracket + 2 + 2**76 < 2**80
        print(mode, "max extra, degree+h, log2 rd cap, margin/count",
              max_extra, degree_plus_high, log_rd,
              interval(332192806 - 200001, degree_plus_high + 2))

    for mode, extras, low_bits in [
        ("full", 1000000, HALF), ("half", 1000000, 10 * HALF),
        ("half", 3814564, HALF), ("half", 3717086, 3 * HALF),
        ("half", 2 * 1653815, HALF), ("half", 2 * 1653855, 4 * HALF),
        ("half", HALF // 2 - 1, HALF), ("half", HALF // 4, 4 * HALF),
    ]:
        room = CAPS[mode] - 24 * extras
        print(mode, "extras, room, low, high remaining", extras, room, low_bits, room - low_bits)
    assert 24 * (HALF - 1) > (332192806 - 200001) // 2
    # A second plan uses lower 2-power characters on every literal numerator.
    extras = 2 * (HALF - 1)
    assert extras * 2**53 + 333192839 + 98099 < 2**78
    assert 165987706 + 49050 + 28 + extras * 2**30 < 2**55
    bracket = (1 / (2 * arb.pi()) + arb(3) / 2**16) * 2**55
    bracket += 2**28 / (8 * arb.pi()) + 1 / (4 * arb.pi()) + arb(6) / 2**16
    assert 2 * arb(2).sqrt() * bracket + 2 + 2**78 < 2**80
    print("Half, paired six-bit, endpoint allowance", CAPS["half"] - 6 * extras)


def folded_lift(j, order, base, modulus):
    """Lift 1-z^j, where z maps to B^(-2), using only primitive odd j."""
    if j % 2 == 0:
        left = folded_lift(j // 2, order, base, modulus)
        right = folded_lift((j + order) // 2, order, base, modulus)
        return left * right % modulus
    if j > order // 2:
        return -pow(base, -2 * j, modulus) * folded_lift(order - j, order, base, modulus) % modulus
    return (pow(base, 2 * j, modulus) - 1) * pow(base, -2 * j, modulus) % modulus


def self_lifts():
    rows = 0
    for a in range(3, 9):
        order = 2**(a - 1)
        for base in range(2, 17, 2):
            n = base**order + 1
            for j in range(1, order):
                k = min(j, order - j)
                difference = pow(base, 2 * k, n) - 1
                assert gcd(difference, n) == 1
                centered = difference * pow(base, -2 * k, n) if j == k else -difference
                direct = (1 - base * pow(base, -1 - 2 * j, n)) % n
                assert direct == centered % n == folded_lift(j, order, base, n)
                rows += 1
    print("Centered and factored lifts", rows)


def projected_mark(q, base):
    rough = q - 1
    for p in AXES:
        while rough % p == 0:
            rough //= p
    image = int(mp.powmod(base, rough, q))
    if pow(image, 4, q) != q - 1:
        return None
    beta = pow(image, pow(rough, -1, 8), q)
    assert pow(beta, rough, q) == image
    return pow(beta, -1, q)


def symbols(q, zeta, values):
    roots = {pow(zeta, j, q): j for j in range(8)}
    assert len(roots) == 8
    return tuple(roots.get(int(mp.powmod(v, (q - 1) // 8, q))) for v in values)


def row(q, base, zeta):
    uniformizers = tuple(1 - pow(zeta, j, q) for j in range(1, 8))
    unit = 1 + zeta + pow(zeta, -1, q)
    return symbols(q, zeta, AXES + uniformizers + (unit, zeta, base**2 - 1))


def discrepancy(target, first, second):
    return tuple(None if None in (t, u, v) else (u + v - t) % 8
                 for t, u, v in zip(target, first, second, strict=True))


def replay(shift, q1, gap):
    base = 35 << shift
    n = base**4 + 1
    q2, rem = divmod(n + gap, q1)
    assert not rem and gap and q1 != q2 and gcd(n, q1 * q2) == 1
    assert (abs(gap) << 14) <= n and gap % MODULUS == 0
    assert (n + gap) >> (n.bit_length() - 12) == n >> (n.bit_length() - 12) == 2930
    primes = (n, q1, q2)
    assert all(fmpz(q).is_prime() for q in primes)
    for q, smooth in ((q1, 8), (q2, 24)):
        assert (q - 1) % smooth == 0 and gcd((q - 1) // smooth, 210) == 1
    marks = tuple(projected_mark(q, base) for q in primes)
    assert marks[0] == pow(base, -1, n)
    assert all(z * base % q != 1 for q, z in zip(primes[1:], marks[1:], strict=True))
    rows = [row(q, base, z) for q, z in zip(primes, marks, strict=True)]
    errors = discrepancy(*rows)
    assert not any(errors[:4]) and None not in errors
    assert (not any(errors[4:11])) == (not any((errors[4], errors[11], errors[12])))
    print("Shift, q1, q2 bits, gap, gap mod 3W", shift, q1, q2.bit_length(), gap, gap % (3 * MODULUS))
    print("Rows", *rows)
    print("Aggregate errors", errors)
    anchors = list(range(2, 65, 2))
    comparisons = [symbols(q, z, [base - c for c in anchors] + [1 - c * z for c in anchors])
                   for q, z in zip(primes, marks, strict=True)]
    diffs = discrepancy(*comparisons)
    flags = list(zip(diffs[:32], diffs[32:], strict=True))
    print("Undefined pairs, rational, algebraic, joint matches",
          sum(None in pair for pair in flags), diffs[:32].count(0), diffs[32:].count(0),
          [c for c, pair in zip(anchors, flags, strict=True) if pair == (0, 0)])
    literal = [symbols(q, z, [1 - base * pow(z, g, q) for g in (3, 5, 7)] +
                       [pow(base, g, q) - base for g in (3, 5, 7)])
               for q, z in zip(primes, marks, strict=True)]
    print("Literal self errors", discrepancy(*literal))
    if q1 == 1049:
        assert gap % (3 * MODULUS) == 0 and q2 == 402649448965019689
        assert discrepancy(*literal) == (1, 1, 6, 0, 6, 4)
        assert flags[3] == flags[14] == (0, 0)
    return errors


def fresh():
    base = 35 << 12
    n = base**4 + 1
    for q1 in count(9, 16):
        if (4 * q1 - n) % 9 or q1 % 5 < 2 or q1 % 7 < 2:
            continue
        if mp.jacobi(base, q1) == -1 and fmpz(q1).is_prime():
            break
    first = row(q1, base, projected_mark(q1, base))
    target = row(n, base, pow(base, -1, n))
    required = [(a - b) % 8 for a, b in zip(target, first, strict=True)]
    step = 3 * MODULUS
    residue = n * pow(q1, -1, step) % step
    assert residue % 9 == 4
    q2 = n // q1 - (n // q1 - residue) % step
    probable = passes = rational = units = 0
    for position in range(1, 350001):
        gap = q1 * q2 - n
        if (-gap << 14) > n:
            break
        if mp.is_prime(q2):
            probable += 1
            z = projected_mark(q2, base)
            if z is not None:
                passes += 1
                if all(mp.powmod(p, (q2 - 1) // 8, q2) == pow(z, required[i], q2)
                       for i, p in enumerate(AXES)):
                    rational += 1
                    complete = row(q2, base, z)
                    if complete[:-1] == tuple(required[:-1]):
                        units += 1
                        if complete[-1] == required[-1] and fmpz(q2).is_prime():
                            print("New q1, q2, positions, probable, smooth, rational, units",
                                  q1, q2, position, probable, passes, rational, units)
                            assert replay(12, q1, gap) == (0,) * 14
                            return
        q2 -= step
    print("No fresh match", q1, position, probable, passes, rational, units)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with ctx.workprec(160):
        bounds()
    self_lifts()
    for shift, gap in [(12, -3255663775580160), (100, -1973622442229760), (168, -4136981695365120)]:
        errors = replay(shift, 6857, gap)
        assert (errors[4:11] == (0,) * 7) == (shift != 100)
        assert errors[-1] != 0
    fresh()
    # The independent search went beyond the frozen parent cutoff.
    assert replay(12, 1049, -9114962122506240) == (0,) * 14
