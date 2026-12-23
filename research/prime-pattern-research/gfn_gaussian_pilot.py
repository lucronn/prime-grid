"""Small Gaussian Mersenne pilot and conditional supply model. See the companion note."""

from collections import Counter
from fractions import Fraction
import math
import random
from statistics import median
from time import process_time_ns

import gmpy2 as gmp
import numpy as np

from mersenne import (FIRST, GAMMA, LEADER, LIMIT, RATE, TF_BITS, YEAR,
                      exponent_blocks, screened_probability)
from structure import primes_through


def sign(p):
    return -1 if p % 8 in (1, 7) else 1


def gaussian(p):
    return (1 << p) + sign(p) * (1 << ((p + 1) // 2)) + 1


def check_quartic(limit=1_000_000):
    """Test the supplementary law against both roots of -1 in each prime field."""
    primes = set(primes_through(limit))
    eligible = Counter()
    first = Counter()
    checked = set()
    for odd in range(1, math.isqrt(limit), 2):
        for b in range(2, math.isqrt(limit - odd * odd) + 1, 2):
            q = odd * odd + b * b
            if q not in primes:
                continue
            checked.add(q)
            a = odd if (odd + b) % 4 == 1 else -odd
            good = False
            for y in (b, -b):
                i = -a * pow(y, -1, q) % q
                numerator = a - 1 - y - y * y
                assert numerator % 4 == 0
                exponent = numerator // 4
                assert pow(1 + i, (q - 1) // 4, q) == pow(i, exponent % 4, q)
                good |= exponent % 4 == 0
            if good:
                eligible[q % 8] += 1
            p = (q - 1) // 4
            if p > 2 and p in primes:
                hit = (pow(2, p, q) + sign(p) * pow(2, (p + 1) // 2, q) + 1) % q == 0
                assert hit == good
                first[hit] += 1
            if q == 37:
                assert good and gaussian(3) % q
    assert checked == {q for q in primes if q % 4 == 1}
    print("quartic", len(checked), "eligible mod 8", dict(eligible), "h=1 hits", dict(first))


def label(p, n, primes):
    """Check the two-stage Proth decision, including the sign of the second term."""
    real, imag = 1, 0
    for _ in range(p):
        real, imag = real - imag, real + imag
    assert n == (real - 1) ** 2 + imag ** 2
    assert (gmp.jacobi(3, n) == -1) == (p % 8 in (5, 7))
    assert (gmp.jacobi(5, n) == -1) == (p % 8 in (3, 7))
    a = next(r for r in primes if r > 2 and gmp.jacobi(r, n) == -1)
    power = 1 << ((p - 1) // 2)
    z = gmp.powmod(a, power, n)
    w = gmp.powmod(z, power, n)
    proved = (w * z % n == n - 1) if sign(p) > 0 else (w == n - z)
    assert proved == (pow(a, (n - 1) // 2, n) == n - 1) == bool(gmp.is_prime(n))
    return proved, a


def conditional_test(n, selected, positives, hits):
    """Exact random ranking tail and central 95% conditional odds-ratio interval."""
    sizes = range(max(0, positives + selected - n), min(positives, selected) + 1)
    counts = [math.comb(selected, j) * math.comb(n - selected, positives - j)
              for j in sizes]
    tail = Fraction(sum(c for j, c in zip(sizes, counts) if j >= hits), sum(counts))

    def endpoint(lower):
        # Invert each inclusive noncentral hypergeometric tail at .025.
        lo, hi = -40.0, 40.0
        for _ in range(70):
            mid = (lo + hi) / 2
            weights = [c * math.exp(j * mid) for j, c in zip(sizes, counts)]
            mass = sum(w for j, w in zip(sizes, weights)
                       if (j >= hits if lower else j <= hits))
            if (mass / sum(weights) < .025) == lower:
                lo = mid
            else:
                hi = mid
        return math.exp((lo + hi) / 2)

    assert sizes.start < hits < sizes.stop - 1
    return float(tail), (endpoint(True), endpoint(False))


def pilot():
    primes = primes_through(1024)
    q_primes = set(primes_through(4 * 1024 * 16 + 1))
    for low, high in ((11, 257), (257, 1025)):
        rows = []
        for p in primes:
            if not low <= p < high:
                continue
            n = gaussian(p)
            factors = [q for h in range(1, 17)
                       if (q := 4 * h * p + 1) in q_primes and n % q == 0]
            assert all(q < n for q in factors)
            rows.append((p, n, bool(factors), p % 8 in (5, 7)))
        # All eligibility and ranking flags are fixed before any labels are computed.
        positives = []
        witnesses = Counter()
        survivors = selected = hits = 0
        for p, n, dropped, top in rows:
            proved, a = label(p, n, primes)
            witnesses[a] += 1
            if dropped:
                assert not proved
                continue
            survivors += 1
            selected += top
            if proved:
                positives.append(p)
                hits += top
        count = len(positives)
        tail, interval = conditional_test(survivors, selected, count, hits)
        print("band", low, high, "removed", len(rows) - survivors, "all", count, survivors,
              "selected", hits, selected, "lift", hits * survivors / (count * selected),
              "tail", tail, "OR interval", interval)
        print("positive p", positives, "witness counts", dict(witnesses))


def supply():
    """Price whole prefixes using the same nominal Mersenne step rate for both families."""
    totals = {name: Counter() for name in ("G", "M", "pair")}
    finished = set()
    for low, high in ((FIRST, LIMIT), (LIMIT + 1, 445_000_000)):
        for p in exponent_blocks(low, high):
            g = math.exp(GAMMA) * np.log2(4 * p) / p
            m = math.exp(GAMMA) * np.log2(np.where(p % 4 == 1, 6, 2) * p) / p
            g_loss, m_loss = -np.log1p(-g), -np.log1p(-m)
            conditional = screened_probability(p, TF_BITS)
            seconds = RATE * p * (p / LEADER) * np.log(p) / math.log(LEADER)
            for name, raw, loss in (("G", g, g_loss), ("M", m, m_loss),
                                    ("pair", g + m, g_loss + m_loss)):
                if name in finished:
                    continue
                row = totals[name]
                remaining = math.log(2) - row["loss"]
                k = len(p)
                if loss.sum() >= remaining:
                    k = int(np.searchsorted(np.cumsum(loss), remaining)) + 1
                    finished.add(name)
                kept = raw[:k] / conditional[:k]
                row["raw"] += k * (2 if name == "pair" else 1)
                row["expected"] += float(raw[:k].sum())
                row["loss"] += float(loss[:k].sum())
                row["survivors"] += float(kept.sum())
                row["years"] += float(np.dot(kept, seconds[:k])) / YEAR
                if name == "G":
                    row["base3"] += int(np.count_nonzero(p[:k] % 8 >= 5))
                if name == "pair":
                    row["G_years"] += float(np.dot(g[:k] / conditional[:k], seconds[:k])) / YEAR
                if name in finished:
                    assert row["loss"] >= math.log(2) > row["loss"] - loss[k - 1]
                    reserve = (1 if name == "G" else 2) * seconds[k - 1] / 86400
                    print("cross", name, int(p[k - 1]), dict(row),
                          "chance", -math.expm1(-row["loss"]), "extra days", float(reserve))
            if len(finished) == 3:
                break
        if high == LIMIT:
            assert totals["G"]["raw"] == totals["M"]["raw"] == 1_879_714
            for name, row in totals.items():
                print("fixed", name, dict(row), "chance", -math.expm1(-row["loss"]))
    assert len(finished) == 3
    baseline, pair = totals["M"]["years"], totals["pair"]["years"]
    print("paired speedup", baseline / pair, "fraction saved", 1 - pair / baseline,
          "G cost multiplier at parity", 1 + (baseline - pair) / totals["pair"]["G_years"])


def square_minus(x, n, top, low, p, u):
    t = x * x
    a = t >> p
    q, r = a >> u, a & low
    y = (t & top) + ((q + (r << 1)) << u) - q - r
    if y >= n:
        y -= n
    if y >= n:
        y -= n
    return y


def square_plus(x, n, top, low, p, u):
    t = x * x
    a = t >> p
    q, r = a >> u, a & low
    y = (t & top) + ((q - (r << 1)) << u) + q - r
    if y < 0:
        y += n
    if y >= n:
        y -= n
    if y >= n:
        y -= n
    return y


def square_mersenne(x, n, top, low, p, u):
    t = x * x
    y = (t & top) + (t >> p)
    return y - n if y >= n else y


def benchmark():
    rng = random.Random(51927)
    for threshold in (32768, 65536, 131072):
        for s, square in ((-1, square_minus), (1, square_plus)):
            p = int(gmp.next_prime(threshold))
            while sign(p) != s:
                p = int(gmp.next_prime(p))
            u = (p - 1) // 2
            top, low = gmp.bit_mask(p), gmp.bit_mask(u)
            n = gmp.mpz(gaussian(p))
            methods = ((square, n), (square_mersenne, top))
            for fn, modulus in methods:
                points = [gmp.mpz(0), gmp.mpz(1), modulus // 2, modulus - 2, modulus - 1]
                points.extend(gmp.mpz(rng.randrange(2, int(modulus))) for _ in range(5))
                for x in points:
                    assert fn(x, modulus, top, low, p, u) == x * x % modulus
            ratios = []
            for block in range(4):
                seed = gmp.mpz(rng.getrandbits(p - 1))
                elapsed = {}
                for fn, modulus in (methods if block % 2 == 0 else methods[::-1]):
                    x = seed
                    start = process_time_ns()
                    for _ in range(8):
                        x = fn(x, modulus, top, low, p, u)
                    elapsed[fn] = process_time_ns() - start
                ratios.append(elapsed[square] / elapsed[square_mersenne])
            print("G/M CPU ratio", p, s, median(ratios), min(ratios), max(ratios))


if __name__ == "__main__":
    check_quartic()
    pilot()
    supply()
    benchmark()
