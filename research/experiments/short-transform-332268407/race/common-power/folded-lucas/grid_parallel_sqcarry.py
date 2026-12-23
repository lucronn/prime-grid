"""Kummer carries and per-prime density forecasts on the balanced grid."""
from hashlib import sha256
from math import comb, isqrt, lcm, log1p, sqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_parallel_sqbalance import exact, screened
from grid_parallel_sqceiling import floors
from grid_parallel_sqcomplement import SURVIVORS, survivor_flags
from grid_parallel_sqgaps import SURVIVORS as OLD_COUNT, survivor_flags as old_flags
from grid_parallel_sqholdout import DIGEST, FILE
from grid_parallel_sqprimitive import HEIGHT, LAST
from grid_strip_holdout import small_primes


def threes(n):
    assert n > 0
    count = 0
    while n % 3 == 0:
        n //= 3
        count += 1
    return count


def profile(p):
    """Return D, the two order valuations and the prime-to-three denominator."""
    a, b = 81*pow(16, -1, p) % p, 256
    factors = [int(q) for q, _ in fmpz(p-1).factor()]
    period = p-1
    for q in factors:
        while period % q == 0:
            part = period//q
            if pow(a, part, p) != 1 or pow(b, part, p) != 1:
                break
            period = part
    if pow(-4*pow(9, -1, p), period, p) != 1:
        return None

    e = threes(period)
    other = period//3**e

    def order3(z):
        value = pow(z, 2*other, p)
        exponent = 0
        while value != 1:
            assert exponent < e
            value = value**3 % p
            exponent += 1
        return exponent

    left, right = order3(16), order3(81)
    assert max(left, right) == e
    denominator = other
    for q in factors:
        if q > 3 and other % q == 0:
            denominator = denominator//q*(q+1)
    return period, left, right, denominator


def hit_denominator(left, right, other, g):
    """Conditional density 1/denominator, with zero as an impossible hit."""
    if g == 0:
        return other*3**right if left <= right else 0
    if right == 0:
        return other if g >= left else 0
    if g == left-right:
        return other*2*3**(right-1)
    return 0


def joint_check():
    """Exhaust a complete common period and compare joint strike histograms."""
    tests = []
    for p in small_primes(1000):
        if p % 12 == 1:
            result = profile(p)
            if result and 360 % result[0] == 0:
                tests.append((p, result))
    assert len(tests) < 63
    v, r = np.indices((720, 720))
    x, y = 2*v+1, 2*r+1
    keep = ((x+y) % 4 == 0) & (np.gcd(np.gcd(x, y), 360) == 1)
    v, r = v[keep], r[keep]
    cell = (v % 9)*8 + r % 8
    sizes = np.bincount(cell)
    assert len(sizes) == 72 and sizes.min() > 0
    masks = np.zeros(len(cell), dtype=np.int64)
    depth = [min(2, threes(2*(i//8)+1)) for i in range(72)]
    for i, (p, result) in enumerate(tests):
        two = np.array([pow(2, 4*j+2, p) for j in range(720)])
        three = np.array([pow(3, 4*j+2, p) for j in range(720)])
        hit = (1+two[v]*three[r]) % p == 0
        masks[hit] |= 1 << i
        labels = np.bincount(cell[hit], minlength=72)
        for j, g in enumerate(depth):
            den = hit_denominator(*result[1:], g)
            if den:
                assert den*labels[j] == sizes[j]
            else:
                assert labels[j] == 0
    support, code = np.unique(masks, return_inverse=True)
    table = np.bincount(len(support)*cell+code, minlength=len(support)*72).reshape(72, -1)
    for i, g in enumerate(depth):
        assert np.array_equal(table[i], table[depth.index(g)])
    print("Joint period primes, pairs, cells, distinct masks", [p for p, _ in tests], len(cell),
          len(sizes), len(support))
    # Check actual digits and integer binomials, independently of the order formula.
    for j in range(720):
        m = 2**(4*j+2)
        n = 3**(4*j+2)
        assert threes(comb(m, 2)) == 1+threes(2*j+1)
        assert comb(n, 2) % 8 == 4
        assert m % 27 == pow(2, 4*(j % 9)+2, 27)
        assert n % 128 == pow(3, 4*(j % 8)+2, 128)


def primes_in_band(lower, upper):
    """Independent segmented sieve of the interval, taking p = 1 mod 12."""
    bits = bytearray([1])*(upper-lower)
    for p in small_primes(isqrt(upper)):
        first = max(p*p, (lower//p+1)*p)
        if first <= upper:
            bits[first-lower-1::p] = bytes((upper-first)//p+1)
    return [p for p in range(12*((lower-1)//12+1)+1, upper+1, 12) if bits[p-lower-1]]


def forecast(lower, upper):
    """Independence approximation across primes. No fitted coefficients."""
    start = process_time()
    primes = primes_in_band(lower, upper)
    log_survival = [0.0]*17
    compatible = 0
    joint_period = 1
    for p in primes:
        result = profile(p)
        if result:
            compatible += 1
            joint_period = lcm(joint_period, result[0])
            for g in range(len(log_survival)):
                den = hit_denominator(*result[1:], g)
                if den:
                    log_survival[g] += log1p(-1/den)
    print("Trial interval, eligible, compatible, joint period bits, CPU", lower, upper,
          len(primes), compatible, joint_period.bit_length(), round(process_time()-start, 4))
    print("Predicted loss by g", np.round(-np.expm1(log_survival), 8).tolist())
    return np.array(log_survival)


def top_quarter(counts, score):
    """Inclusion weights under uniform tie-breaking at the top-quarter cutoff."""
    take = int(sum(counts))//4
    weights = np.zeros(len(score))
    for level in sorted(set(score), reverse=True):
        members = score == level
        size = int(counts[members].sum())
        if size:
            weights[members] = min(take/size, 1)
            take -= min(size, take)
        if not take:
            break
    assert take == 0
    return weights


def assessment(counts, marks, weights):
    size, hits = int(sum(counts)), int(sum(marks))
    selected = float(counts @ weights)
    actual = float(marks @ weights)
    expected = hits*selected/size
    variance = hits*(size-hits)/(size*(size-1))*float(counts @ (weights-selected/size)**2)
    return np.array([size, hits, selected, actual, expected, variance])


def report(values):
    total, hits, chosen, actual, expected, variance = values
    print("Total, hits, picks, hits with tie averaging, null mean, SD, z, lift",
          int(total), int(hits), round(chosen), round(actual, 4), round(expected, 4),
          round(sqrt(variance), 4), round((actual-expected)/sqrt(variance), 3),
          round(actual/expected, 8))


def reduced(first, last, score):
    wheel = fmpz.primorial_ui(100)
    control = fmpz.primorial_ui(100_000)
    totals = np.zeros(6)
    after = np.zeros(6)
    strike = np.zeros(6)
    for height in range(first, last+1, 2):
        row = screened(height, wheel)
        g = np.array([threes(2*v+1) for r, v, n in row])
        counts = np.bincount(g, minlength=17)
        weights = top_quarter(counts, score)
        kept = {r for r, v, n in screened(height, control)}
        survivors = np.bincount([threes(2*v+1) for r, v, n in row if r in kept], minlength=17)
        assert sum(survivors) == len(kept)
        post_weights = top_quarter(survivors, score)
        truth = np.array([bool(exact(*item)) for item in row])
        assert all(item[0] in kept for item, prime in zip(row, truth) if prime)
        marks = np.bincount(g[truth], minlength=17)
        totals += assessment(counts, marks, weights)
        strike += assessment(counts, survivors, weights)
        after += assessment(survivors, marks, post_weights)
    print("Heights", first, last, "primes before screening, survival, primes after screening")
    report(totals)
    report(strike)
    report(after)


def histogram(r):
    x = 2*(HEIGHT-r-2*floors(r))+1
    assert np.all(x == 2*(HEIGHT-r-2*((9_404_233*r)//32_153_285))+1)
    counts = np.zeros(17, dtype=np.int64)
    for g in range(len(counts)):
        following = x[x % 3 == 0]//3
        counts[g] = len(x)-len(following)
        x = following
        if not len(x):
            break
    assert not len(x)
    return counts


def populations(flags):
    counts = np.zeros(17, dtype=np.int64)
    step = 1 << 20
    for begin in range(0, LAST, step):
        counts += histogram(np.flatnonzero(flags[begin:begin+step])+begin+1)
    return counts


def target():
    upper = 33_000_000
    score = forecast(32_000_000, upper)
    old = populations(old_flags())
    assert old.sum() == OLD_COUNT
    weights = top_quarter(old, score)
    evidence = FILE.read_bytes()
    assert sha256(evidence).hexdigest() == DIGEST
    pairs = np.frombuffer(evidence, dtype="<u4").reshape(-1, 2)
    assert np.all(pairs[1:, 1] >= pairs[:-1, 1]) and pairs[0, 1] > 32_000_000
    lost = histogram(pairs[pairs[:, 1] <= upper, 0].astype(np.int64))
    print("Old counts, known exclusions", old.tolist(), lost.tolist())
    print("Inclusion weights", np.round(weights, 5).tolist())
    print("Survival through 33 million")
    report(assessment(old, old-lost, weights))
    remaining = old-histogram(pairs[:, 0].astype(np.int64))
    oracle = np.divide(remaining, old, out=np.zeros(17), where=old > 0)
    best = assessment(old, remaining, top_quarter(old, oracle))
    print("Best in hindsight through 70 million, expected, lift",
          round(best[3], 4), round(best[4], 4), round(best[3]/best[4], 8))
    flags = survivor_flags()
    start = process_time()
    counts = populations(flags)
    assert counts.sum() == SURVIVORS
    print("Frozen counts, CPU", counts.tolist(), round(process_time()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 144
    ctx.threads = 1
    started = process_time()
    joint_check()
    ranking = forecast(100, 100_000)
    reduced(41, 301, ranking)
    reduced(303, 411, ranking)
    target()
    print("CPU seconds", round(process_time()-started, 4))
