"""Fixed-sign conditional stock at three physical cutoffs for the square grid."""

from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import gcd, isqrt
from random import Random

from flint import arb, ctx, fmpz
from gmpy2 import is_prime, jacobi, powmod

import gfn_family_square_sample_check as ranks
from gfn_family_square_screen import LIMIT, N, STEP, geometry, parts, screen
from gfn_family_square_supply import HIGH, LOW, VARIABLE

SEED = 20261223671
SEED40 = 20261223681
DRAWS = 1 << 20
BANDS = 52
START = LIMIT//STEP
STOPS = (442_688_211_600 << 21, 442_688_211_600 << 22, 1 << 61)
MAX_JOBS = 1_670_000
MAX_SHORTAGE = 2
HITS = (18_803, 19_046, 19_128)
HITS40 = (17_241, 17_522, 17_625)
DIGEST40 = "ee853abd14b11230572fc296d6e7a7bb382f682872e6035e77fe4a67bbb62eb0"
DIGEST = "27e18b3542eeefbe6c65f0a15136ee34ab49413901709501e449ea4c9876b0f4"


def harmonic(rows, columns, live, *, depth=32):
    seed = {32: SEED, 40: SEED40}[depth]
    start = (1 << depth)//STEP
    bands = BANDS-(depth-32)
    rng = Random(seed)
    counts = [0]*len(STOPS)
    stats = Counter()
    digest = sha256()
    assert STEP == 2**23 and START == 512 and start << bands == STOPS[-1]
    for _ in range(DRAWS):
        low = start << rng.randrange(bands)
        t = rng.randrange(low, 2*low)
        if rng.randrange(t) >= low:
            continue
        r = STEP*t+1
        if not is_prime(r):
            continue
        stats["passes"] += 1
        while True:
            i, j = divmod(rng.randrange(len(rows)*len(columns)), len(columns))
            if live[i] >> j & 1:
                break
        c = rows[i].key*columns[j]
        s, a = parts(c)
        required = 1-2*(t % 2)
        symbol = int(jacobi(a, r))
        factor = int(powmod(2, N*t, r)) if s % 2 else 1
        match = (symbol*factor-required) % r == 0
        stats["twice square"] += s % 2
        stats["sign reversals"] += (symbol == required) != match
        if stats["passes"] <= 128 or stats["passes"] % 128 == 0:
            assert fmpz(r).is_prime()
            assert match == (pow(c, N*t, r) == required % r)
            stats["cross-checks"] += 1
        digest.update(t.to_bytes(8, "little"))
        digest.update((i*len(columns)+j).to_bytes(4, "little"))
        digest.update(bytes([match]))
        if match:
            for k, stop in enumerate(STOPS):
                counts[k] += t < stop
    if depth == 32:
        assert tuple(counts) == HITS and digest.hexdigest() == DIGEST
    else:
        assert tuple(counts) == HITS40 and digest.hexdigest() == DIGEST40
    print("Harmonic diagnostics", dict(stats), digest.hexdigest())
    return tuple(counts)


def count_bound(hits):
    def penalty(u):
        return arb(u-hits)-hits*(arb(u)/hits).log()

    upper = hits+1
    while D(upper-hits)-hits*(D(upper)/hits).ln() < 27:
        upper += 1
    assert penalty(upper-1) < 27 < penalty(upper)
    return upper


def variance_rate(start=START):
    """Bound ordered covariance per live cell, including repeated (p,q) groups."""
    assert LOW < HIGH < 2*LOW and min(VARIABLE) >= 810_024_961
    limit = isqrt(HIGH//2)//min(VARIABLE)**2
    assert 5**8 <= limit < 5**9
    stop = max(32768, start)
    positions = [t for t in range(start, stop) if is_prime(1+STEP*t)]
    scale = 10**18
    covariance = F(0)
    for e in range(2, 9):
        # For a fixed odd part, a matching e-free kernel leaves only a choice
        # of the e-th power multiplier, one of which is the reference itself.
        alternatives = sum(1 for v in range(1, isqrt(limit)+1)
                           if gcd(v, 6) == 1 and v**e <= limit)-1
        phi = sum(gcd(i, e) == 1 for i in range(1, e+1))
        mass = sum(-(-scale//(t*t)) for t in positions if t % e == 0)
        bound = F(mass, scale) + F(1, e*(stop-e))
        covariance += phi*alternatives*bound
        print("Divisor, choices, mass ceiling", e, alternatives, float(bound))
    assert covariance < F(37, 1000)
    print("Odd root cap, progression passes, covariance per cell", limit, len(positions),
          float(covariance))
    if start == START:
        return F(287, 1000)
    assert start == 1 << 17 and covariance < F(143, 100000)
    return F(1, 4)+covariance


def bounds(counts, ranked, total, *, depth=32):
    assert DRAWS == ranks.DRAWS and BANDS == ranks.BANDS and SEED != ranks.SEED
    assert SEED40 != ranks.SEED40
    assert tuple(stop*STEP for stop in STOPS) == ranks.LIMITS
    assert 4*len(STOPS)*(-arb(27)).exp() < arb("1e-10")
    start = (1 << depth)//STEP
    bands = BANDS-(depth-32)
    variance = total*variance_rate(start)
    for stop, first, second in zip(STOPS, counts, ranked, strict=True):
        uppers, floors = [], []
        for hits in (first, second):
            u = count_bound(hits)
            loss = F(bands*u*start, DRAWS*(start-1))
            lower = total*(-arb(loss.numerator)/loss.denominator).exp()
            floor = int(lower.floor().unique_fmpz())
            independent_u, _, _, independent_floor = ranks.interval(hits, total, first=depth-23)
            assert u == independent_u and floor == independent_floor
            uppers.append(u)
            floors.append(floor)
        worst = min(floors)
        assert worst > MAX_JOBS
        gap = worst-MAX_JOBS
        shortage = variance/(4*gap)
        print("Cut, compatible hits, uppers, mean floors, worst floor, expected shortage upper",
              stop*STEP, (first, second), uppers, floors, worst, float(shortage))
        assert shortage <= MAX_SHORTAGE


def main(depth=32):
    rows, columns = geometry()
    live = screen(rows, columns)
    if depth == 40:
        from gfn_family_square_census import census
        from gfn_family_square_census_check import sample40
        live, flags = census(rows, columns, live)
        assert not flags
        rank_sampler = sample40
    else:
        rank_sampler = ranks.replay
    counts = harmonic(rows, columns, live, depth=depth)
    ranked = rank_sampler()
    with localcontext() as context, ctx.workprec(160):
        context.prec = 60
        bounds(counts, ranked, sum(map(int.bit_count, live)), depth=depth)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, choices=(32, 40), default=32)
    main(parser.parse_args().depth)
