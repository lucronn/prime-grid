"""A minus family with a common Lucas proof and a complete inverse table."""

from collections import Counter
from fractions import Fraction as Q
from math import ceil, gcd, isqrt, log, log1p

from binary_rank import lucas_trace, timed
from cf_sieve import PRIMORIAL, prime_quotients
from cycle_bit import SQUARE_SECONDS, WITNESSES
from overlap import SIEVE
from overlap_check import factor
from probe import LO, M, YEAR
from reciprocal import B, checksum, decode_circle
from structure import primes_through
from theta_block import RATE, Y, binomial, local_model
from theta_decode import Field


BITS = 2*M
S = 112_000_000
MAX_BITS = BITS+26
START_BITS = 123_192_776
TOY_K = (3, 8, 13, 18, 23)


def budget():
    assert 5*B-2 < Y and MAX_BITS+2 < 3*S
    assert BITS-28-S-PRIMORIAL >= START_BITS+4
    assert 3010299956639811*(BITS-1) > 99_999_999*10**16
    assert 3010299956639812*MAX_BITS < 100_000_008*10**16
    counts, _ = prime_quotients(SIEVE)
    a_lower = S+24*(counts[Y]-counts[Y//4])
    assert 2*a_lower > MAX_BITS
    # f^2 divides a uniformly chosen position for <=1/f^2+1/W of the starts.
    cut = 111_000_000
    assert cut-START_BITS < -200
    assert MAX_BITS-2*cut+counts[Y]+2-START_BITS < -200
    small = 2 / (Q(62, 1000)*Y*(START_BITS-384)*LO)
    risk = B*(small+Q(1, 2**191))
    assert risk < Q(631, 10**10)
    p_min, p_max = RATE*BITS/MAX_BITS, RATE*BITS/(BITS-1)
    adjusted = local_model(B, 2, p_min, p_max)-risk
    assert adjusted > Q(55, 100)
    print("prime count, log2 floor A, false-pass cap", counts[Y], a_lower, float(risk))
    print("p range, independent at lower rate, adjusted", float(p_min), float(p_max),
          binomial(B, 2, p_min), float(adjusted))
    trials = ceil(log(0.5)/log1p(-float(p_min)))
    for width in (Q(1, 4), Q(1, 2), 1):
        mixture = sum(binomial(B, 2, p_min*(1+sign*width)) for sign in (-1, 1))/2
        print("common rate half-width, independent mixture", float(width), mixture)
    products = 2*MAX_BITS-S
    proof = products*SQUARE_SECONDS
    for ratio in (1, Q(3, 2), 2, 3):
        remaining = (YEAR-75)*86400-2*ratio*proof
        print("relative cost, products, proof days, selection seconds, trials, median years",
              float(ratio), products, float(proof*ratio/86400), float(remaining), trials,
              float((trials+1)*proof*ratio/(YEAR*86400)))


def decompose(n):
    t = (n+1) & -(n+1)
    if n % 5 != 2 or t < 8 or 4*(n+1) >= t**3:
        raise ValueError("Outside the Lucas proof envelope")
    return t, (n+1)//t


def semiprime(n, t, odd):
    """The only possible composite after a trace pass has opposite signs."""
    difference = (odd+t//2) % t-t//2
    product = (odd-difference)//t
    if product <= abs(difference):
        return None
    discriminant = difference*difference+4*product
    root = isqrt(discriminant)
    if root*root != discriminant:
        return None
    p = (root-difference)//2*t+1
    q = (root+difference)//2*t-1
    assert p > 1 and q > 1 and p*q == n
    return p, q


def certify(n):
    t, odd = decompose(n)
    trace = lucas_trace(3, odd, n)
    for _ in range(t.bit_length()-3):
        trace = (trace*trace-2) % n
    return trace == 0 and semiprime(n, t, odd) is None


def fibonacci_replay(n):
    """Cassini doubling, then a square recurrence for 5 F_i^2."""
    t, odd = decompose(n)
    current, following, sign = 0, 1, 1
    for bit in bin(odd)[2:]:
        left = current*current % n
        right = following*following % n
        even = (2*right-3*left-2*sign) % n
        next_odd = (left+right) % n
        if bit == "1":
            current, following, sign = next_odd, (even+next_odd) % n, -1
        else:
            current, following, sign = even, next_odd, 1
    u = 5*current*current % n
    for _ in range(t.bit_length()-3):
        u = (u*u+4*sign*u) % n
        sign = 1
    if u != n-2:
        return False
    # Reconstruct possible roots without centering the difference.
    for difference in (odd % t, odd % t-t):
        product = (odd-difference)//t
        if product <= 0:
            continue
        root = isqrt(difference*difference+4*product)
        if root*root-difference*difference == 4*product:
            return False
    return True


def oriented(h):
    """One positive representative of each negative-inverse pair."""
    assert h % 6 == 0
    for d in range(1, h, 6):
        if gcd(d, h) == 1:
            e = h-pow(d, -1, h)
            yield d, e, (d*e+1)//h


def low_counts(h, limit, unitary=False):
    counts = Counter()
    for d, e, k in oriented(h):
        if k <= limit and (not unitary or gcd(d, e) == 1):
            counts[k] += 1
    return counts


def missing(h, k, unitary=False):
    n = h*k-1
    return sum(n % d == 0 and (not unitary or gcd(d, n//d) == 1)
               for d in range(1, k))


def small_steps():
    steps = sorted(3*2**s*w for s in (5, 6, 7, 9, 10, 11) for w in range(1, 80, 2)
                   if 3*2**s*w % 5 == 1 and 3*2**s*w < 150_000
                   and 4*23*3*2**s*w < 2**(3*s))
    used, selected = set(), []
    for h in steps:
        pool = {h*k-1 for k in TOY_K}
        if used.isdisjoint(pool):
            selected.append(h)
            used.update(pool)
    return selected, len(steps)-len(selected)


def compare():
    times, totals, tested, hits = (Counter() for _ in range(4))
    with timed(times, "common"):
        steps, dropped = small_steps()
    with timed(times, "decoder"):
        field = Field(4)
        z = field.generator(5)
    primes = primes_through(isqrt(max(steps)*23))
    for h in steps:
        with timed(times, "common"):
            pool = [h*k-1 for k in TOY_K]
        assert all(gcd(n, 30) == 1 for n in pool)
        for name in ("uniform", "TF23", "ordinary", "unitary", "first"):
            with timed(times, name):
                if name == "uniform":
                    chosen = pool
                elif name == "TF23":
                    chosen = [n for n in pool if all(n % p for p in WITNESSES if p > 5)]
                elif name == "first":
                    value = checksum(field, z, support)
                    decoded = decode_circle(field, z, 5, value)
                    chosen = [pool[decoded[0]]] if decoded else []
                else:
                    unitary = name == "unitary"
                    counts = low_counts(h, 23, unitary)
                    corrected = [counts[k]+missing(h, k, unitary) for k in TOY_K]
                    positions = tuple(i for i, v in enumerate(corrected) if v % 2)
                    if not unitary:
                        support = positions
                    chosen = [pool[i] for i in positions]
            with timed(times, name+" proof"):
                positives = {n for n in chosen if certify(n)}
                assert all(fibonacci_replay(n) for n in positives)
            if name == "uniform":
                truth = {n for n in pool if factor(n, primes) == [(n, 1)]}
                assert all(certify(n) == fibonacci_replay(n) for n in pool)
                totals["blocks with primes"] += bool(truth)
            if name in ("ordinary", "unitary"):
                for n, count in zip(pool, corrected):
                    parts = factor(n, primes)
                    expected = 1
                    for _, exponent in parts:
                        expected *= 2 if unitary else exponent+1
                    assert 2*count == expected
                if unitary:
                    assert set(chosen) == truth
                else:
                    totals["over capacity"] += len(support) > 2
                    totals["extra small terms"] += sum(missing(h, k)-1 for k in TOY_K)
            if name != "first":
                assert positives == truth
            if name == "first" and len(support) <= 2:
                assert decoded == support
            tested[name] += len(chosen)
            hits[name] += len(positives)
    print("retained blocks, dropped overlaps, census", len(steps), dropped, dict(totals))
    for name in tested:
        seconds = times["common"]+times[name]+times[name+" proof"]
        if name == "first":
            seconds += times["decoder"]+times["ordinary"]
        lift = hits[name]*tested["uniform"]/(hits["uniform"]*tested[name])
        print(name, "tested, primes, missed, lift, seconds", tested[name], hits[name],
              hits["uniform"]-hits[name], lift, seconds)


if __name__ == "__main__":
    budget()
    compare()
