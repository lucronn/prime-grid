"""Count, screen and conditionally price the shared-prime anchor grid."""

from collections import Counter
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import isqrt, log, prod, sqrt
from random import Random
from struct import pack

from gfn_aligned_supply import HIGH, LOW, N, fields


SIZE = 2400
SHIFT = 4096
PRIMES = tuple(fields()[:11])
LIVE = 4_669_775
AXIS_SHA = "4f6c8ad596234e9a0c06469e1fd40349126e3568e08bb62468d2e29eebd1573f"
BITMAP_SHA = "64a96b522c338633b9d97e7be7286c8e38225888e597bf38bc1b49c00340cb12"
SAMPLE_SHA = "5812056538b28086f16b3e3b6baee4447e6d2d9b17ef7975a3bb9cc994a8eb1d"


def largest_factors(limit):
    largest = [1]*(limit+1)
    for p in range(2, limit+1):
        if largest[p] == 1:
            for k in range(p, limit+1, p):
                largest[k] = p
    return largest


def residuals(indices, numerator, denominator, largest):
    for i, j in combinations(indices, 2):
        pair = PRIMES[i]*PRIMES[j]
        scale = 64*denominator*pair
        lo = -(-isqrt(LOW)*numerator//scale)
        hi = isqrt(HIGH)*numerator//scale
        assert 3 < lo <= hi < len(largest)
        for v in range(lo, hi+1):
            if v % 3 and largest[v] < v:
                yield pair*v, (i, j), v


def axes():
    """Use the smallest admissible cofactor per right anchor and field pair."""
    largest = largest_factors(12000)
    small = residuals(range(6, 11), 19, 20, largest)
    left = sorted(row for row in small if largest[row[2]] <= 109)[:SIZE]
    anchors = {}
    for value, pair, v in residuals(range(6), 20, 19, largest):
        p = largest[v]
        if p > 109 and largest[v//p] <= 109:
            anchors.setdefault((p, pair), (value, pair, v))
    right = sorted(anchors[key] for key in sorted(anchors)[:SIZE])
    for axis in (left, right):
        assert len(axis) == len({a for a, _, _ in axis}) == SIZE
    assert LOW <= SHIFT*left[0][0]*right[0][0] <= SHIFT*left[-1][0]*right[-1][0] <= HIGH
    digest = sha256(b"".join(a.to_bytes(16, "little") for a, _, _ in left+right))
    assert digest.hexdigest() == AXIS_SHA
    return left, right


def shallow(left, right, primes):
    """One column bitmap per power. Repeated hits remove a grid cell only once."""
    import numpy as np

    rows = [(1 << SIZE)-1]*SIZE
    hits = zeros = 0
    for p in primes:
        table = {}
        for j, (y, _, _) in enumerate(right):
            power = pow(SHIFT*y, N, p)
            if power:
                table[power] = table.get(power, 0) | (1 << j)
            else:
                zeros += 1
        for i, (x, _, _) in enumerate(left):
            power = pow(x, N, p)
            if not power:
                zeros += 1
                continue
            mask = table.get(-pow(power, -1, p) % p, 0)
            rows[i] &= ~mask
            hits += mask.bit_count()
    bits = b"".join(w.to_bytes(SIZE//8, "little") for w in rows)
    bitmap = np.unpackbits(np.frombuffer(bits, dtype="u1"), bitorder="little").reshape(SIZE, SIZE)
    assert (len(primes), hits, int(bitmap.sum())) == (96, 1_203_117, LIVE)
    assert sha256(bitmap).hexdigest() == BITMAP_SHA
    print("Positions, zero keys, hits, survivors, bitmap SHA", len(primes), zeros, hits, LIVE, BITMAP_SHA)
    return bitmap


def sample(left, right, bitmap, further):
    from gmpy2 import mpz, powmod

    ranks = iter(sorted(Random(20261221561).sample(range(LIVE), 2048)))
    rank = next(ranks)
    trace = sha256()
    offset = checks = 0
    strikes = Counter()
    for i, row in enumerate(bitmap):
        n = int(row.sum())
        if rank < offset+n:
            indices = row.nonzero()[0]
            while rank < offset+n:
                j = int(indices[rank-offset])
                base = mpz(SHIFT*left[i][0]*right[j][0])
                first = 0
                for p in further:
                    checks += 1
                    if powmod(base, N, p) == p-1:
                        assert pow(int(base), N, p) == p-1
                        first = p
                        strikes[p] += 1
                        break
                trace.update(pack("<IQ", i*SIZE+j, first))
                rank = next(ranks, LIVE)
        offset += n
    assert offset == rank == LIVE and trace.hexdigest() == SAMPLE_SHA
    assert (len(further), sum(strikes.values()), len(strikes), max(strikes.values())) == (1224, 199, 178, 3)
    fraction = (2048-sum(strikes.values()))/2048
    lower = fraction-sqrt(log(20)/4096)
    print("Further checks, survival, 95% lower, sample SHA", checks, fraction, lower, SAMPLE_SHA)
    assert lower > .80


def variance_bound(left, right, carry):
    """Count exceptional pairs even conditioning on all powers of two."""
    seeds = set(PRIMES)
    for axis in (left, right):
        small = {2}
        for _, _, v in axis:
            small.update(carry.grid.factors(v))
        seeds.update(small)
        print("Residuals, distinct prime factors, largest", len({v for _, _, v in axis}), len(small), max(small))
    assert len(seeds) == 207
    keys = [Counter() for _ in range(4)]
    assert max(v for _, _, v in left) < 5**6 and HIGH < 4*LOW
    for _, pair, x in left:
        factors = carry.grid.factors(x)  # odd primes only
        for h, table in enumerate(keys, 2):
            table[pair, prod(p**(e % h) for p, e in factors.items())] += 1
    collisions = [sum(k*(k-1)//2 for k in table.values()) for table in keys]
    assert collisions == [642, 76, 4, 0]
    # For 1 <= g <= 5, g-1 = sum_{h|g, h>=2} phi(h).
    excess = sum(phi*c for phi, c in zip((1, 2, 2, 4), collisions, strict=True))
    variance = D(LIVE)/4+D(2*excess*SIZE)/1023
    print("Seeds, odd exponent collisions, weighted excess, variance", len(seeds), collisions,
          excess, round(variance, 6))
    return variance


def proof_cost(left, right, bitmap):
    from flint import arb, ctx
    from gfn_aligned_price import PLAIN, RECOVERY, YEAR, carry, tariff, terminal_axis

    ctx.prec = 160
    log_two = arb(2).log()
    x = terminal_axis(left, True)
    y = terminal_axis(right, False)
    assert x[1]*y[1] < 2**554 and x[2]*y[2] < 2**407 and x[3]+y[3] < Fraction(1, 10**10)
    terminal = carry.pool.upward(D(10)+D(x[4]+y[4])/10**9)
    print("W and index bit limits, nonsquare union, terminal seconds", (x[1]*y[1]).bit_length(),
          (x[2]*y[2]).bit_length(), float(x[3]+y[3]), terminal)
    assert prod(fields()[:12]) > 2*N*(HIGH+2**24)**2 and LOW**41 > 2*3**4095
    for i in (0, -1):
        radix = SHIFT*left[i][0]*right[i][0]
        bits, digits = [int((N*arb(radix).log()/arb(base).log()).floor().unique_fmpz())+1
                        for base in (2, 10)]
        print("Physical endpoint, bits and digits", radix, bits, digits)
        assert digits >= 100_000_000 and bits <= carry.HEIGHT

    def step_caps(axis, multiplicities):
        result = []
        for (a, pair, v), count in zip(axis, multiplicities, strict=True):
            factors = list(carry.grid.factors(v))+[PRIMES[j] for j in pair]
            assert len(factors) <= 6
            w = prod(carry.grid.component(p, 37) for p in factors)
            assert w % 2 and pow(a, 16, w) == 0
            # For an arbitrary surviving list, charge each axis separately
            # with its most expensive occurrences up to the shallow counts.
            upper = int(((N*arb(a).log()-arb(w).log())/log_two).ceil().unique_fmpz())
            trailing = N*((v & -v).bit_length()-1)
            assert 0 <= trailing <= 13*N < upper
            result.append((upper-trailing, trailing, int(count)))
        assert sum(count for _, _, count in result) == LIVE
        return result

    caps = (step_caps(left, bitmap.sum(axis=1)), step_caps(right, bitmap.sum(axis=0)))
    mixed = sum(max(m for m, _, _ in side) for side in caps)
    maximum = PLAIN+sum(max(m+t for m, t, _ in side) for side in caps)
    minimum = PLAIN+sum(min(m+t for m, t, _ in side)-1 for side in caps)
    assert 316*carry.SPAN+carry.checks.PLAIN < minimum <= maximum < 318*carry.SPAN
    assert mixed < carry.MIXED and PLAIN > 2*carry.SPAN
    with redirect_stdout(None):
        fees = carry.prices()
        bill = tariff(4, fees)
    replay = carry.replay
    units = replay.ROWS+(mixed+replay.WIDTH-1)//replay.WIDTH
    confirmation = 8225+D("1.10")*(maximum*replay.SQUARE+units*replay.PRODUCT+3*terminal)
    delta = 3*(terminal-fees[-1])
    fixed = bill.fixed+(41+D("1.05")*RECOVERY.TERMINAL)*delta
    fixed += 164*(confirmation-carry.window_price(fees[-1]))
    bill = replace(bill, overhead=bill.overhead+delta, fixed=fixed)
    print("Step limits, maximum mixed, replay units and seconds", minimum, maximum, mixed, units, confirmation)
    print("Initial and retry overhead seconds, fixed years", bill.overhead, bill.retry, round(fixed/YEAR, 9))
    return caps, bill


def quota(bits, density, variance, *, packing_loss=D(0), sampling_risk=D(0)):
    from gfn_aligned_price import INFLATION, RECOVERY, TARGETS

    mean = D(".90")*32*LIVE/bits
    p = RECOVERY.models.prime_rate(density*bits/79)
    target = TARGETS[density][0]

    def at(jobs):
        assert jobs < mean
        missing = variance/(4*(mean-jobs))+packing_loss
        fill = 1-missing/jobs
        gross = fill*(1-(1-p)**jobs)
        retries = RECOVERY.capacities(jobs, RECOVERY.MASS)[0]+5000
        delivered, _ = RECOVERY.delivery(jobs, p, fill, gross, RECOVERY.MASS, (retries, retries), INFLATION)
        score = delivered-RECOVERY.RESIDUAL-D("1e-5")-D("1e-10")-sampling_risk
        return score, retries, missing

    jobs = int(D(1_608_880)/density)
    for _ in range(6):
        score, retries, missing = at(jobs)
        change = (target-score)/(p*(1-p)**jobs)
        if -1 < change <= 0:
            break
        jobs += int(change.to_integral_value(rounding="ROUND_CEILING"))
    prior = at(jobs-1)[0]
    assert prior < target <= score and at(jobs)[0] == score
    print("Density, mean, jobs, retries, expected shortage cap, adjacent scores", density,
          round(mean, 6), jobs, retries, round(missing, 6), round(prior, 15), round(score, 15))
    return jobs, retries


def charge(caps, jobs, mix, plain):
    """A relaxation of the heaviest possible shallow survivors, including the two-part."""
    from gfn_aligned_price import PLAIN

    mixed_steps, plain_steps = 0, PLAIN*jobs
    for side in caps:
        ranked = sorted(side, key=lambda row: mix*row[0]+plain*row[1], reverse=True)
        remaining = jobs
        for m, t, count in ranked:
            take = min(count, remaining)
            mixed_steps += m*take
            plain_steps += t*take
            remaining -= take
            if not remaining:
                break
        assert remaining == 0
    return mixed_steps, plain_steps


def prices(caps, bill, variance):
    from gfn_aligned_price import EARLY, PRICES, TARGETS, YEAR, carry

    bits = D(81)+D("1.25").ln()/D(2).ln()
    positions = 5*(1 << 57)-(1 << 48)
    screen = EARLY+D(positions)*D(".278581776")*D("1.25")/(1 << 22)/YEAR
    days = D(3*86400)/YEAR
    assert round(screen+days, 6) == D("1953.681937")
    ratio = D(8_834_664_192)/9_077_750_272
    for density, (_, early, slow) in TARGETS.items():
        jobs, retries = quota(bits, density, variance)
        fixed = (jobs*bill.overhead+retries*bill.retry+bill.fixed)/YEAR+days
        for (name, mix, plain), old in zip(PRICES, (early, slow), strict=True):
            mixed_steps, plain_steps = charge(caps, jobs, mix, plain)
            main = mixed_steps*mix+plain_steps*plain
            retry = D("1.05")*retries*carry.SPAN*max(mix, plain)
            phases = (main+retry)/(1000*YEAR)
            total = phases+fixed+screen
            proxy = ratio*phases+fixed+screen
            print(name, "mixed and plain charged steps", mixed_steps, plain_steps)
            print("Screen, phases, fixed, total, virtual proxy, gain, %, speedup",
                  *(round(v, 9) for v in (screen, phases, fixed, total, proxy, old-proxy,
                                           100*(1-proxy/old), old/proxy)))
            print("Break-even phase %, at 25% extra screen, maximum screen factor",
                  *(round(v, 9) for v in (100*(total-old)/phases,
                                           100*(total-old+screen/4)/phases, 1+(old-proxy)/screen)))


def study():
    from structure import progression_primes
    from gfn_aligned_price import carry

    left, right = axes()
    print("Axis SHA", AXIS_SHA)
    primes = progression_primes(2*N, (1 << 36)-1)
    bitmap = shallow(left, right, [p for p in primes if p < 1 << 32])
    sample(left, right, bitmap, [p for p in primes if p >= 1 << 32])
    variance = variance_bound(left, right, carry)
    caps, bill = proof_cost(left, right, bitmap)
    prices(caps, bill, variance)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable grid and price validation")
    with localcontext() as context:
        context.prec = 60
        study()
