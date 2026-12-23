"""Equal-odds phase and screening thresholds for five aligned octet factors."""

from bisect import bisect_left, bisect_right
from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, localcontext
from itertools import combinations
from math import prod

from flint import arb, ctx, fmpz

from gfn_aligned_octet_supply import axes, fields
from gfn_aligned_price import (EARLY, HIGH, INFLATION, LOW, N, PRICES, RATES,
                               RECOVERY, TARGETS, YEAR, carry, power_cost, tariff)
from structure import primes_through


PLAIN = 9 * N - 1
GEOMETRY = (4600, 2400)
LIVE = 5_043_929
V_RATES = ("cooperative", D("6.480088699"), D("6.519932732"))
V_TOTALS = {D(1): D("113261.546648"), D(".99"): D("114389.054316")}


def small_controls():
    counts = [0, 0, 0]
    for level in (2, 4, 8):
        for row in combinations(primes_through(37)[2:], 5):
            s = prod(row)
            powers = [q * q for q in row]
            m = (512 * s)**level
            modulus = m + 1
            assert s * s < m and s < (1 << (18 * level))
            head = pow(3, m // (2 * s * s), modulus)
            sign, sides, _ = carry.side_tree(head, modulus, powers)
            assert sign == pow(3, m // 2, modulus)
            assert sides == [pow(3, m // (2 * w), modulus) for w in reversed(powers)]
            prime = bool(fmpz(modulus).is_prime())
            passed = sign == m and m not in sides
            assert not passed or prime
            assert not prime or sign == m
            counts[0 if not prime else 1 if passed else 2] += 1
    assert min(counts[:2]) > 0
    print("Reduced composites, proofs, inconclusive primes", counts)


def terminal(axis, finish):
    weights = [int(D(str(rate)) * 10**6) for rate in RATES]
    maxima = [0] * 4
    slowest = 0
    for value, primes in axis:
        assert value == prod(primes) and min(primes) > 1 << 28
        powers = sorted([q * q for q in primes], reverse=True)
        w = value * value
        full, sides, counts = carry.side_tree(7, 77, powers)
        assert full == pow(7, w, 77)
        assert sides == [pow(7, w // v, 77) for v in powers]
        # Start the opposite subtree once. Finish the sign from only one axis.
        charges = [a + b - (0 if finish else c) for a, b, c in
                   zip(counts, power_cost(w), power_cost(min(powers)), strict=True)]
        maxima = list(map(max, maxima, charges))
        slowest = max(slowest, sum(v * k for v, k in zip(charges, weights, strict=True)))
    print("Axis terms, charge ceilings, joint maximum ns", len(axis), maxima, slowest)
    return D(slowest) / 10**9


def proof_tariff():
    left, right = axes()
    assert (len(left), len(right)) == GEOMETRY
    eligible = fields()
    t = prod(eligible[:6])
    floor, ceiling = (LOW + 511) // 512, min(HIGH // 512, t // (10953 << 18))
    xs = sorted(x for x, _ in left)
    low, high, raw = ceiling, floor, 0
    for y, _ in right:
        first = bisect_left(xs, (floor + y - 1) // y)
        last = bisect_right(xs, ceiling // y)
        if last > first:
            raw += last - first
            low = min(low, xs[first] * y)
            high = max(high, xs[last - 1] * y)
    assert raw == 6229021 and 2**298 < low**2 <= high**2 < 2**300
    assert t >= 10953 * 512**2 * high
    seconds = carry.pool.upward(10 + terminal(left, True) + terminal(right, False))
    print("Raw, S endpoints, terminal seconds", raw, low, high, seconds)

    # A fixed independent full negacyclic transform can use twelve ordinary fields.
    independent = [q for k in range(255, 0, -1)
                   if fmpz(q := 2 * N * k + 1).is_prime()][:12]
    assert len(independent) == 12
    assert prod(independent) > 2 * N * (HIGH + 2**24)**2
    assert 2 * 3**4095 < LOW**41
    print("Independent fields, bits, table bytes", independent, prod(independent).bit_length(),
          4096 * 41 * len(independent) * 4)

    steps = []
    with ctx.workprec(160):
        for s in (low, high):
            logarithm = N * arb(512 * s).log()
            width, digits = [int((logarithm / arb(base).log()).floor().unique_fmpz()) + 1
                             for base in (2, 10)]
            total = int(((logarithm - arb(2 * s * s).log()) /
                         arb(2).log()).floor().unique_fmpz())
            assert digits >= 100000000 and width <= carry.HEIGHT
            steps.append(total)
            print("Width, digits, main steps", width, digits, total)
    minimum, maximum = steps
    mixed = maximum - PLAIN
    assert 316 * carry.SPAN + carry.checks.PLAIN < minimum < maximum < 318 * carry.SPAN
    assert mixed < carry.MIXED and PLAIN > 2 * carry.SPAN
    with redirect_stdout(None):
        fees = carry.prices()
        bill = tariff(4, fees)
    replay = carry.replay
    units = replay.ROWS + (mixed + replay.WIDTH - 1) // replay.WIDTH
    confirmation = 8225 + D("1.10") * (maximum * replay.SQUARE + units * replay.PRODUCT
                                       + 3 * seconds)
    extra = 3 * (seconds - fees[-1])
    fixed = bill.fixed + (41 + D("1.05") * RECOVERY.TERMINAL) * extra
    fixed += 164 * (confirmation - carry.window_price(fees[-1]))
    bill = replace(bill, overhead=bill.overhead + extra, fixed=fixed)
    print("Mixed, plain, replay products and seconds", mixed, PLAIN, units, confirmation)
    print("Primary, retry overhead, fixed years", bill.overhead, bill.retry, round(fixed / YEAR, 9))
    return bill, mixed


@dataclass(frozen=True)
class Schedule:
    band: int
    jobs: int
    retries: int
    screen: D


def schedule(band, density, live):
    bits = D(band) + D("1.25").ln() / D(2).ln()
    mean = D(".90") * 32 * live / bits
    variance = D(live) / 4
    probability = RECOVERY.models.prime_rate(density * bits / 79)
    target = TARGETS[density][0]

    def score(n):
        assert n < mean
        missing = variance / (4 * (mean - n))
        fill = 1 - missing / n
        gross = fill * (1 - (1 - probability)**n)
        starts = RECOVERY.capacities(n, RECOVERY.MASS)[0] + 5000
        success, _ = RECOVERY.delivery(n, probability, fill, gross, RECOVERY.MASS,
                                       (starts, starts), INFLATION)
        return success - RECOVERY.RESIDUAL - D("1e-5") - D("1e-10"), starts, missing

    jobs = int(1570382 * D("83.322") / bits / density)
    for _ in range(6):
        net, starts, shortage = score(jobs)
        step = (target - net) / (probability * (1 - probability)**jobs)
        if -1 < step <= 0:
            break
        jobs += int(step.to_integral_value(rounding="ROUND_CEILING"))
    prior = score(jobs - 1)[0]
    assert prior < target <= net and score(jobs)[0] == net
    raw = 5 * (1 << (band - 24)) - (1 << 48)
    screen = EARLY + D(raw) * D(".278581776") * D("1.25") / (1 << 22) / YEAR
    print("Band, density, mean, shortage, jobs, starts, adjacent scores, screen",
          band, density, round(mean, 2), round(shortage, 6), jobs, starts,
          round(prior, 12), round(net, 12), round(screen, 6))
    return Schedule(band, jobs, starts, screen)


def compare(bill, mixed, density, plans, name, mix, plain, old):
    arithmetic = []
    overhead = []
    for plan in plans:
        main = plan.jobs * (mixed * mix + PLAIN * plain)
        retry = D("1.05") * plan.retries * carry.SPAN * max(mix, plain)
        arithmetic.append((main + retry) / (1000 * YEAR))
        overhead.append((bill.fixed + plan.jobs * bill.overhead + plan.retries * bill.retry
                         + 3 * 86400) / YEAR)
    print("Control, density, baseline", name, density, old)
    for factor in (D(1), D("1.25"), D(35) / 24, D(2)):
        constant = [fixed + factor * plan.screen
                    for fixed, plan in zip(overhead, plans, strict=True)]
        ties = [1 - (old - c) / a for a, c in zip(arithmetic, constant, strict=True)]
        idx = ties.index(min(ties))
        assert abs(arithmetic[idx] * (1 - ties[idx]) + constant[idx] - old) < D("1e-45")
        print("Fee, tie band, phase reduction %", round(factor, 6), plans[idx].band,
              round(ties[idx] * 100, 6))
        if factor != D(35) / 24:
            continue
        for scale in (D(1), D(".97"), D(".95")):
            costs = [scale * a + c for a, c in zip(arithmetic, constant, strict=True)]
            best = min(costs)
            idx = costs.index(best)
            per_job = (old - best) * YEAR / plans[idx].jobs
            print("Scale, band, years, saved %, ratio, setup headroom s/job",
                  scale, plans[idx].band, round(best, 6), round(100 * (1 - best / old), 6),
                  round(old / best, 6), round(per_job, 3))
    for scale in (D(".97"), D(".95")):
        caps = [(old - a * scale - c) / plan.screen for a, c, plan in
                zip(arithmetic, overhead, plans, strict=True)]
        print("Scale, greatest screen factor, band", scale, round(max(caps), 6),
              plans[caps.index(max(caps))].band)


def study(live):
    small_controls()
    bill, mixed = proof_tariff()
    for density, (_, earlier, slower) in TARGETS.items():
        plans = [schedule(band, density, live) for band in range(79, 84)]
        for rates, old in zip((*PRICES, V_RATES), (earlier, slower, V_TOTALS[density]),
                              strict=True):
            compare(bill, mixed, density, plans, *rates, old)
        compare(bill, mixed, density, plans, "cooperative vs earlier", *V_RATES[1:], earlier)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable asserts")
    with localcontext() as context:
        context.prec = 60
        study(LIVE)
