"""High-fiber translations and XOR tests on the ordinary norm parity."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from random import Random

import numpy as np
from flint import fmpz

from prime_cube_compact import LOG_HI, LOG_LO
from prime_norm_merge import examples
from prime_norm_wheel import progression


MAPS = ((4, 1, 0), (12, 3, 7), (32, 5, 1), (0, 1, 0))


def image(poly, t, q):
    a, b, c = poly
    return ((a*t + b)*t + c) % q


def inverse_slopes(poly, stride, K, Q):
    """The high-cycle order in each output fiber, ignoring the additive origin."""
    a, b, _ = poly
    odd = stride // gcd(stride, K*Q)
    lows = np.argsort(image(poly, np.arange(K), K))
    return np.array([pow(int((b + 2*a*x)*odd), -1, Q) for x in lows])


def piece(poly, stride, origin, size, K, Q):
    q = K*Q
    params = (origin + stride*np.arange(size)) % q
    output = np.zeros(q, dtype=bool)
    output[image(poly, params, q)] = True
    return output.reshape(Q, K)


def shift(values, steps):
    Q, K = values.shape
    return values[(np.arange(Q)[:, None] + steps) % Q, np.arange(K)]


def difference(values, steps):
    result = values.copy()
    for step in steps:
        result ^= shift(result, step)
    return result


def corners(steps):
    sums = [np.zeros_like(steps[0])]
    for step in steps:
        sums.extend([total + step for total in sums])
    return sums


def centered(x, Q):
    return (x + Q//2) % Q - Q//2


def base_tests(rng):
    stats = Counter()
    for e in range(5, 11):
        K, Q = 1 << ((e+1)//2), 1 << (e//2)
        q = K*Q
        for poly, stride in product(MAPS, (1, 3, 4, 8, q//2)):
            g = gcd(stride, q)
            period = q // g
            inv = inverse_slopes(poly, stride, K, Q)
            for sample in range(64):
                size = (1, period)[sample] if sample < 2 else rng.randint(1, period)
                start = rng.randrange(q)
                data = piece(poly, stride, start, size, K, Q)
                steps = np.array([rng.randrange(Q) for _ in range(K)])
                change = (data ^ shift(data, steps)).sum(axis=0)
                stats["pieces"] += 1
                stats["wraps"] += start + (size-1)*stride >= q
                if g > K:
                    assert change.sum() <= 2*period
                    stats["short cycles"] += 1
                    continue
                # Each fiber in one cycle is one interval in its own high order.
                lengths = data.sum(axis=0)
                local = abs(centered(inv*steps, Q))
                expected = 2*np.minimum(np.minimum(lengths, Q-lengths), local)
                assert np.array_equal(expected, change)
                wrong = 2*np.minimum(np.minimum(lengths, Q-lengths), abs(centered(steps, Q)))
                stats["wrong phase"] += int((change != wrong).sum())
                stats["fiber comparisons"] += K
        for d in (2, 3, 4):
            orders = [(MAPS[i], (1, 3, 4, 8)[i]) for i in range(d)]
            for _ in range(16):
                values = np.ones((Q, K), dtype=bool)
                steps, bounds = [], []
                for poly, stride in orders:
                    g = gcd(stride, q)
                    inv = inverse_slopes(poly, stride, K, Q)
                    interval = piece(poly, stride, rng.randrange(q), rng.randint(1, q//g), K, Q)
                    values ^= interval
                    change = np.array([rng.choice((-1, 1)) for _ in range(K)])
                    move = (change * np.array([pow(int(x), -1, Q) for x in inv])) % Q
                    steps.append(move)
                    bounds.append(2*K)
                # An extra very short cycle pays for every point.
                values ^= piece(MAPS[-1], q//2, rng.randrange(q), 2, K, Q)
                mixed = difference(values, steps)
                assert mixed.sum() <= (1 << (d-1))*sum(bounds) + (1 << d)*2
                padded = values.copy()
                outside = padded.ravel()[11*q//16:]
                outside[:] = [rng.randrange(2) for _ in outside]
                exact = np.zeros_like(values)
                for disp in corners(steps):
                    exact ^= shift(padded, disp)
                assert np.array_equal(exact, difference(padded, steps))
                stats["missing direction"] += int((exact != difference(padded, steps[:-1])).sum())
                stats["mixtures"] += 1
    assert stats["wrong phase"] and stats["missing direction"]
    print("XOR controls", dict(stats))


def close_shift(slopes, Q, bits):
    """Common difference in a finite box. Only used on small periods."""
    side = 1 << bits
    seen = {}
    for j in range(side**len(slopes) + 1):
        key = tuple((j*s % Q)*side//Q for s in slopes)
        if key in seen:
            return j - seen[key]
        seen[key] = j
    raise AssertionError("box count")


def simultaneous():
    stats = Counter()
    for e in range(5, 13):
        K, Q = 1 << ((e+1)//2), 1 << (e//2)
        for dimension in range(1, min(4, e//2-1) + 1):
            bits = (e//2 - 1) // dimension
            refs = [(MAPS[i], 2*i+1) for i in range(dimension - 1)]
            inverses = [inverse_slopes(poly, stride, K, Q) for poly, stride in refs]
            moves = []
            for j in range(K):
                slopes = [1] + [int(v[j]) for v in inverses]
                delta = close_shift(slopes, Q, bits)
                assert 0 < delta < Q
                assert max(abs(centered(s*delta, Q)) for s in slopes) < Q//(1 << bits)
                moves.append(delta)
                stats["boxes"] += 1
            moves = np.array(moves)
            for (poly, stride), inv in zip(refs, inverses):
                seq = piece(poly, stride, K-1, K*Q//3, K, Q)
                changes = (seq ^ shift(seq, moves)).sum(axis=0)
                assert np.all(changes <= 2*abs(centered(moves*inv, Q)))
                stats["boundaries"] += K
        for step in range(1, Q):
            for sign in (-1, 1):
                width = (Q-1)//step
                vals = range(0 if sign == 1 else Q-1, Q if sign == 1 else -1, sign*step)
                assert len(vals) == width + 1
                hits = np.array(list(vals))
                assert np.all(np.diff(hits) == sign*step)
                stats["signed progressions"] += 1
    print("common shift", dict(stats))


def true_panels():
    stats = Counter()
    for F0, start, n in examples():
        e = max(3, (n-1).bit_length())
        K, Q = 1 << ((e+1)//2), 1 << (e//2)
        q = K*Q
        labels = [start + j*F0**2 for j in range(n)]
        parity = np.zeros(q, dtype=bool)
        primes = np.zeros(q, dtype=bool)
        parity[:n] = np.array(progression(start, F0**2, n)) % 2
        primes[:n] = [fmpz(z).is_prime() for z in labels]
        assert np.all(parity[primes])
        parity, primes = parity.reshape(Q, K), primes.reshape(Q, K)
        steps = [inverse_slopes(poly, 1, K, Q) for poly in MAPS[:2]]
        sums = corners(steps)
        prime_count = sum(shift(primes, disp).astype(int) for disp in sums)
        extra_count = sum(shift(parity & ~primes, disp).astype(int) for disp in sums)
        odd = difference(parity, steps)
        assert np.array_equal(odd, (prime_count + extra_count) % 2 == 1)
        assert extra_count.sum() == 4*(parity & ~primes).sum()
        single = primes & (prime_count == 1)
        assert np.all(odd[single & (extra_count == 0)])
        stats["panels"] += 1
        stats["prime starts"] += int(primes.sum())
        stats["isolated prime corners"] += int(single.sum())
        stats["with extra"] += int((single & (extra_count != 0)).sum())
        stats["cancelled by extra"] += int((single & ~odd).sum())
    print("actual rectangles", dict(stats))


def physical():
    e, k, slots, cap = 111070929, 55535465, 2**21-1, 95662144
    high = e-k
    tail = F(high, 27*(2**27-1))
    ratio = F("1.782") * (27*LOG_HI) * (1 + 1/(2*(27*LOG_LO)**2)) / (1-tail)
    assert 74183633 < 2**27 and ratio < 34
    assert 2*110560928 + e < 332192840-27
    assert (166096820 - 256) * LOG_LO > 115_000_000
    assert sum(gcd(j, 210) == 1 for j in range(210)) == 48
    reciprocal = F(48, 2**42) + F(48, 210*2**21)
    extra = (F(58, 115_000_000)*(reciprocal + F(1, 2**128))
             + F(1, 2**128) + F(1, 2**400)) * slots / F(".803")
    assert extra < F(".00000015")
    print("step ratio, extra marks", float(ratio), float(extra))
    for d in (1, 2, 10, 16, 17):
        bits = 1024 if d == 1 else 192*(1 << d)
        precision = 2048 if d == 1 else bits+128
        assert 0 < bits < precision < high
        alpha = 1 - F(68*((1 << d)-1), bits) / LOG_LO
        assert alpha > 0
        # R=2^power intervals. Choose the largest excluded power without large inputs.
        edge = F(4*d, 1 << min(precision - bits, 200))
        allowance = (alpha/2 - 6*(2**d-1)*extra)/(6*slots) - edge
        exponent = e - k - precision - bits - d - 1
        power = exponent + allowance.numerator.bit_length() - allowance.denominator.bit_length()
        jump = lambda b: 2**max(b, 0) * F(1, 2**max(-b, 0))
        if jump(power-exponent) >= allowance:
            power -= 1
        assert jump(power-exponent) < allowance <= jump(power + 1 - exponent)
        upper = (6*slots*(edge + jump(power-exponent)) + 6*(2**d-1)*extra)/alpha
        assert upper < F(1, 2)
        print("orders, multiplier bits, excluded exponent, six-read upper", d, bits, power, float(upper))
    b, v = 100, 59
    orders = (high-1)//(b+v) - 1
    assert (orders+1)*(b+v) < high <= (orders+2)*(b+v)
    alpha = 1 - 68/(b*LOG_LO)
    upper = (6*slots*F(4+4*cap, 1 << v) + 6*extra)/alpha
    assert upper < F(1, 2)
    print("common translation, orders, intervals, six-read upper", orders, cap, float(upper))


if __name__ == "__main__":
    base_tests(Random(20261219))
    simultaneous()
    true_panels()
    physical()

