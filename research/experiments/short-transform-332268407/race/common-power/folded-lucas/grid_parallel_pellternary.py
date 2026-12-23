"""A fixed binary exponent and a ternary first-prime indicator from two Bernoulli numbers."""

from collections import Counter
from hashlib import sha256
from itertools import pairwise
from math import exp, expm1, gcd, log, prod
from random import Random
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import arb, ctx, fmpq, fmpz

from grid_parallel_pellcode import MODULUS, T, decode, nearest
from grid_strip_holdout import small_primes

S = 332_192_932
RADIX = 1 << 24
LIMIT = 65_536
DEEP_LIMIT = 262_144
CHECKPOINTS = {
    4093: (
        298,
        81_403_358,
        15_121_469,
        "6ae4c40d09a5df52a47db0d71dbc481fb03ee72f35bee24d85318ea4f92c415c",
    ),
    65521: (
        3413,
        99_005_100,
        11_618_844,
        "ab8b525cd958120d8b1a808007bcdf10e979a1c1a1884a7c4326385e99816c56",
    ),
    262139: (
        11952,
        106_630_511,
        10_329_678,
        "561a0bac8c4a79b8b43f6e02d63c2e441a83bea6d962d736176d1bfc69597eb3",
    ),
}


def screen(limit=LIMIT):
    """Mark all j in one period p-1 per prime. The first bit corresponds to j=1."""
    if limit not in (LIMIT, DEEP_LIMIT):
        raise ValueError("Choose a verified grid cutoff")
    live = np.ones(T, dtype=bool)
    active = incidences = 0
    powers = np.array([3**i for i in range(32)], dtype=np.int64)
    start = process_time()
    for p in small_primes(limit):
        if p <= 3:
            continue
        period = p - 1
        # Start at j=1 with the full multiplier and double the covered length.
        residues = np.empty(period, dtype=np.int64)
        used = min(32, period)
        scale = pow(2, S, p)
        residues[:used] = (powers[:used] % p) * (3 * scale) % p
        step = pow(3, used, p)
        while used < period:
            width = min(used, period - used)
            residues[used : used + width] = residues[:width] * step % p
            used += width
            step = step * step % p
        assert int(residues[-1]) == scale
        bad = np.flatnonzero(residues == p - 1)
        # Independently count strikes in one period, including primes with no hits.
        order = period
        for prime, multiplicity in fmpz(period).factor():
            for _ in range(multiplicity):
                shorter = order // int(prime)
                if pow(3, shorter, p) != 1:
                    break
                order = shorter
        count = period // order if pow(-scale, order, p) == 1 else 0
        assert len(bad) == count
        if len(bad):
            active += 1
            stride = order
            offset = int(bad[0])
            assert np.array_equal(bad, np.arange(offset, period, stride))
            assert scale * pow(3, offset + 1, p) % p == p - 1 and pow(3, stride, p) == 1
            live[offset::stride] = False
            incidences += (T - 1 - offset) // stride + 1
        if p in CHECKPOINTS:
            digest = sha256(np.packbits(live, bitorder="little")).hexdigest()
            totals = (active, incidences, int(live.sum()), digest)
            assert totals == CHECKPOINTS[p]
            print(
                "Cutoff, active primes, incidences, survivors, digest, CPU s",
                p,
                *totals,
                process_time() - start,
            )
    assert not live[-1] and int(live.sum()) < RADIX
    assert (1 + pow(2, S, 157) * pow(3, T, 157)) % 157 == 0
    first = int(live.argmax()) + 1
    last = T - int(live[::-1].argmax())
    assert (first, last) == (9, 67_108_856)
    print("Endpoint survivors", first, last)
    return live


def model(live, limit=LIMIT):
    """Conditional independent rough-density reference at each surviving size."""
    boost = prod(p / (p - 1) for p in small_primes(limit))
    # j*p/q stays at least 1/q from an integer. The error is smaller for every j.
    p, q = 630_138_897, 397_573_379
    assert gcd(p, q) == 1 and T < q and T * p < 2**63
    assert abs(arb(3).log() / arb(2).log() - arb(p) / q) * T * q < 1
    goal = log(2)
    hazard = odds = square_odds = 0.0
    lower_hazard = lower_odds = lower_square_odds = 0.0
    steps = tests = 0
    block = 1 << 19
    for offset in range(0, T, block):
        j = offset + np.flatnonzero(live[offset : offset + block]) + 1
        bits = S + j * np.log2(3.0)
        rate = boost / (bits * log(2))
        weights = -np.log1p(-rate)
        amounts = rate / (1 - rate)
        odds += float(amounts.sum())
        square_odds += float(amounts @ amounts)
        lower = 0.9 * rate
        lower_hazard -= float(np.log1p(-lower).sum())
        lower_amounts = lower / (1 - lower)
        lower_odds += float(lower_amounts.sum())
        lower_square_odds += float(lower_amounts @ lower_amounts)
        costs = S - 1 + (j * p) // q
        total = float(weights.sum())
        if hazard < goal <= hazard + total:
            k = int(np.searchsorted(np.cumsum(weights), goal - hazard)) + 1
            prefix = steps + int(costs[:k].sum())
            print("50% reference tests, last j, binary squares", tests + k, int(j[k - 1]), prefix)
            print("Write years even at minimum width", prefix * S / (8 * 320e9 * 365 * 86400))
        tests += len(j)
        steps += int(costs.sum())
        hazard += total
    none = exp(-hazard)
    one = none * odds
    two = none * (odds**2 - square_odds) / 2
    print(
        "Boost, hazard, P(positive), P(one), P(two), P(one or two)",
        boost,
        hazard,
        -expm1(-hazard),
        one,
        two,
        one + two,
    )
    print("Relative hazard to reach 50%", goal / hazard)
    lower_one_two = exp(-lower_hazard) * (lower_odds + (lower_odds**2 - lower_square_odds) / 2)
    print("At 90% of each rate, P(positive), P(one or two)", -expm1(-lower_hazard), lower_one_two)
    assert lower_one_two < 0.5 < one + two


def witness(j):
    """For s=12 mod 20 the remaining class 2 mod 4 is divisible by 5."""
    if j % 4 == 2:
        return None
    return 41 if j % 4 == 1 else 5


def certificate_controls():
    assert S % 20 == 12 and fmpz(S // 4).is_prime() and S // 4 > T
    assert (1 + pow(2, S, 17)) % 17 == 0
    assert pow(3, 8, 41) == 1
    for j in range(1, 9):
        base = witness(j)
        if base is None:
            assert (1 + pow(2, S, 5) * pow(3, j, 5)) % 5 == 0
        else:
            assert pow(1 + pow(2, S, base) * pow(3, j, base), (base - 1) // 2, base) == base - 1
    assert (arb(T) * arb(3).log()) < S * arb(2).log()
    digits = [
        1
        + int(
            ((S * arb(2).log() + j * arb(3).log() + arb(0, arb(2) ** -100)) / arb(10).log())
            .floor()
            .unique_fmpz()
        )
        for j in (1, T)
    ]
    assert digits == [100_000_038, 132_019_102]
    print("Digit endpoints", digits)
    assert not fmpz((1 << 12) + 1).is_prime()
    groups = Counter()
    decisions = 0
    samples = []
    start = process_time()
    for s in range(92, 1025, 20):
        if not fmpz(s // 4).is_prime():
            continue
        hits = []
        for j in range(1, s // 5 + 1):
            n = (3**j << s) + 1
            base = witness(j)
            result = base is not None and gmp.powmod(base, (n - 1) // 2, n) == n - 1
            assert result == bool(fmpz(n).is_prime())
            if result:
                hits.append(j)
            decisions += 1
        groups[len(hits)] += 1
        samples.append((s, s // 5, hits))
    print(
        "Witness decisions, rows by prime count, CPU s",
        decisions,
        dict(groups),
        process_time() - start,
    )
    return samples


def first_from_rounded(z, t):
    """Return the first nonzero trit index, capped at the end of the row."""
    if not z:
        return t
    return min(t, int(gmp.remove(gmp.mpz(int(z)), 3)[1]))


def exact_controls():
    groups = Counter()
    bitmaps = packed = 0
    bernoulli = direct = 0.0
    for s in (6, 7, 9, 10, 11, 12, 13, 14, 15):
        assert not fmpz(1 + (1 << s)).is_prime()
        for t in range(1, 7):
            a = 3**t << s
            if a >= 100_000:
                break
            start = process_time()
            hits = [j for j in range(1, t + 1) if fmpz(1 + (3**j << s)).is_prime()]
            start_b = process_time()
            delta = fmpq.bernoulli(a // 2) - fmpq.bernoulli(a)
            z = nearest(delta / (1 << (s - 2)))
            first = first_from_rounded(z, t)
            count = int(-nearest(delta) % (1 << (s - 2)))
            end = process_time()
            bernoulli += end - start_b
            direct += start_b - start
            assert first == min([t, *hits]) and count == len(hits)
            assert first_from_rounded(nearest(delta) + count, t) == first
            if first < t:
                assert z // (3**first) % 3 == 1
            assert delta.numerator % ((1 << (s - 2)) * 3**t) == 0
            assert z * (1 << (s - 2)) == nearest(delta) + count
            assert delta - nearest(delta) == sum(fmpq(1, 1 + (3**j << s)) for j in hits)
            bitmap = sum(3 ** (t - j) for j in hits)
            if 3**t < 1 << s:
                assert nearest(a * delta) % (3**t) == bitmap
                bitmaps += 1
            if t <= 3:
                correction = weight(s, t, 4, 13)
                word = nearest((4 * a - correction) * delta) % 52
                assert word % 4 == count and word * pow(4, -1, 13) % 13 == bitmap % 13
                packed += 1
            groups[count] += 1
    assert groups == {0: 14, 1: 6, 2: 6, 3: 3}
    print("Exact bitmap and combined rounding controls", bitmaps, packed)
    print(
        "Exact Bernoulli rows by hit count, direct and rounding CPU s",
        dict(groups),
        direct,
        bernoulli,
    )


def cutoff_controls():
    """Form each finite difference directly and check every partial sum."""
    checked = 0
    for s, t in ((5, 2), (6, 2), (7, 1), (6, 3)):
        a = 3**t << s
        hits = [j for j in range(1, t + 1) if fmpz(1 + (3**j << s)).is_prime()]
        powers = [fmpz(i) ** (a // 2) for i in range(a + 1)]
        differences = [u - u * u for u in powers]
        partial = fmpq(0)
        for k in range(a + 1):
            partial += fmpq(differences[0], k + 1)
            included = [j for j in hits if (3**j << s) <= k]
            assert nearest(a * partial) % (3**t) == sum(3 ** (t - j) for j in included)
            if k >= 6 * max(s, t):
                scaled = nearest(partial / (1 << (s - 2)))
                assert first_from_rounded(scaled, t) == min([t, *included])
                assert -nearest(partial) % (1 << (s - 2)) == len(included)
            differences = [left - right for left, right in pairwise(differences)]
            checked += 1
        assert partial == fmpq.bernoulli(a // 2) - fmpq.bernoulli(a)
    print("Exact partial sums checked", checked)


def weight(s, t, radix, modulus):
    """Choose w=1 mod radix, w=radix*A mod modulus. Use W=radix*A-w."""
    residue = pow(2, s, modulus) * pow(3, t, modulus) % modulus
    w = 1 + radix * ((residue - pow(radix, -1, modulus)) % modulus)
    assert w % radix == 1 and (radix * residue - w) % modulus == 0
    return w


def locate(word, t=T):
    count = word % RADIX
    if count > 2:
        return count, None
    address = word * pow(RADIX, -1, MODULUS) % MODULUS
    hits = tuple(sorted(t - k for k in decode(address, count)))
    assert all(1 <= j <= t for j in hits)
    return count, hits


def packed_controls(samples):
    w = weight(S, T, RADIX, MODULUS)
    assert (RADIX * MODULUS).bit_length() == 116 and w.bit_length() <= 116
    assert ((8 * T + 4) // 5) + 1 + 24 + 26 - S < -224_000_000
    print("Full correction, packed width", w, (RADIX * MODULUS).bit_length())
    # In larger reduced rows supply the integer part and exact reciprocal sum separately.
    checked = 0
    for s, t, hits in samples:
        a = 3**t << s
        c = weight(s, t, RADIX, MODULUS)
        if c >= a or s < 150:
            continue
        coefficient = RADIX * a - c
        tail = sum((fmpq(1, 1 + (3**j << s)) for j in hits), fmpq(0))
        assert abs(coefficient * tail - RADIX * sum(3 ** (t - j) for j in hits)) < fmpq(1, 2)
        # Any integer part in the required binary class gives the same output.
        integer = (3**t + 17) * (1 << (s - 2)) - len(hits)
        word = int(nearest(coefficient * (integer + tail)) % (RADIX * MODULUS))
        count, recovered = locate(word, t)
        assert count == len(hits)
        if count <= 2:
            assert recovered == tuple(hits)
        checked += 1
    print("Reduced reciprocal controls", checked)
    rng = Random(2310)
    for i in range(512):
        hits = tuple(sorted(rng.sample(range(1, T + 1), i % 4)))
        count = len(hits)
        residue = sum(pow(3, T - j, MODULUS) for j in hits) % MODULUS
        word = (count * (w - RADIX * pow(2, S, MODULUS) * pow(3, T, MODULUS)) + RADIX * residue) % (
            RADIX * MODULUS
        )
        assert locate(word) == (count, hits if count <= 2 else None)
    print("Synthetic packed controls", 512)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    exact_controls()
    cutoff_controls()
    samples = certificate_controls()
    packed_controls(samples)
    model(screen())
