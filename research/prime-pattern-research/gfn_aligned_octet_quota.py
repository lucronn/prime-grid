"""Fixed-depth proof, quota and break-even screen for the 5,300-key grid."""

from collections import defaultdict
from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from hashlib import sha256
from math import prod

from flint import arb, ctx

from gfn_aligned_octet_axes import POOL, fixed_grid, packed
from gfn_aligned_octet_frontier import DEBIT, FEE, LAYOUTS, PROBABILITY, rates
from gfn_aligned_octet_price import (EARLY, HIGH, INFLATION, LOW, N, PLAIN, PRICES,
                                     RATES, RECOVERY, TARGETS, YEAR, carry, power_cost,
                                     tariff, terminal)
from structure import progression_primes


LIVE = 4_301_440
MEAN = D("1632829.50")
DEPTH = D("81.773")


def population():
    left, right, canonical = fixed_grid()
    assert (len(left), len(right)) == (3350, 1950)
    assert sum(row.bit_count() for row in canonical) == 5_312_089
    live = canonical.copy()
    fields = {i for _, row, *_ in left + right for i in row}
    assert min(fields) >= 6 and len(fields) == 115
    # Invert each field separately. A zero axis cannot give a strike.
    for q in progression_primes(2 * N, (1 << 32) - 1):
        powers = {i: pow(POOL[i], N, q) for i in fields}
        inverse = {i: pow(v, -1, q) if v else 0 for i, v in powers.items()}
        target = -pow(512, -N, q) % q
        hits = defaultdict(int)
        for i, (_, (a, b, c)) in enumerate(left):
            residue = powers[a] * powers[b] * powers[c] % q
            if residue:
                hits[residue] |= 1 << i
        for j, (_, (a, b), _) in enumerate(right):
            match = target * inverse[a] * inverse[b] % q
            live[j] &= ~hits.get(match, 0)
    assert sum(row.bit_count() for row in live) == LIVE
    assert sha256(packed(live, len(left))).hexdigest() == (
        "991d6e73d9c4f53ed13689669f82f55159f5708ccd992b989fb200750d5d9ded")

    def axis(rows):
        return [(value, tuple(POOL[i] for i in row)) for value, row, *_ in rows]

    x, y = axis(left), axis(right)
    assert x == sorted(x)

    def extrema(masks):
        minima, maxima = [], []
        for (value, _), row in zip(y, masks, strict=True):
            if row:
                minima.append(value * x[(row & -row).bit_length() - 1][0])
                maxima.append(value * x[row.bit_length() - 1][0])
        return min(minima), max(maxima)

    print("Canonical S endpoints", *extrema(canonical))
    low, high = extrema(live)
    print("Surviving S endpoints", low, high)
    assert LOW <= 512 * low < 512 * high <= HIGH
    assert prod(POOL[:6]) >= 10953 * 512**2 * high
    return x, y, live, low, high


def terminal_price(x, y, live):
    weights = [int(D(str(r)) * 10**6) for r in RATES]

    def axis_price(row):
        powers = sorted((q * q for q in row), reverse=True)
        if len(powers) == 3:
            a, b, c = powers
            schedule = (a * b * c, b * c, a, c, b, c)
        else:
            a, b = powers
            schedule = (a * b, b, a)
        return sum(weight * count for exponent in schedule
                   for weight, count in zip(weights, power_cost(exponent), strict=True))

    left = [axis_price(row) for _, row in x]
    right = [axis_price(row) for _, row in y]
    assert max(left) == 10**9 * terminal(x, True)
    assert max(right) == 10**9 * terminal(y, False)
    order = sorted(range(len(left)), key=left.__getitem__, reverse=True)
    slowest = max(cost + next(left[i] for i in order if mask >> i & 1)
                  for cost, mask in zip(right, live, strict=True) if mask)
    seconds = carry.pool.upward(10 + D(slowest) / 10**9)
    print("Maximum joint ns, terminal seconds", slowest, seconds)
    return seconds


def proof_cost(low, high, seconds):
    steps = []
    with ctx.workprec(160):
        for s in (low, high):
            mass = N * arb(512 * s).log()
            width, digits = [int((mass / arb(base).log()).floor().unique_fmpz()) + 1
                             for base in (2, 10)]
            length = (9 * N - 1) + int(((N - 2) * arb(s).log() / arb(2).log())
                                       .floor().unique_fmpz())
            assert digits >= 100_000_000 and width <= carry.HEIGHT
            steps.append(length)
            print("Width, digits, main steps", width, digits, length)
    assert 316 * carry.SPAN + carry.checks.PLAIN < steps[0] < steps[1] < 318 * carry.SPAN
    mixed = steps[1] - PLAIN
    assert mixed < carry.MIXED and PLAIN > 2 * carry.SPAN
    with redirect_stdout(None):
        fees = carry.prices()
        bill = tariff(4, fees)
    replay = carry.replay
    units = replay.ROWS + (mixed + replay.WIDTH - 1) // replay.WIDTH
    confirmation = 8225 + D("1.10") * (steps[1] * replay.SQUARE + units * replay.PRODUCT
                                       + 3 * seconds)
    fixed = D(7200 + 100 * YEAR) + 41 * (3_045_904 + 3 * seconds) + 164 * confirmation
    fixed += D("1.05") * 3 * seconds * RECOVERY.TERMINAL
    overhead = bill.overhead + 3 * (seconds - fees[-1])
    print("Mixed, plain, replay products and seconds", mixed, PLAIN, units, confirmation)
    print("Primary, retry overhead, fixed years", round(overhead, 9), bill.retry,
          round(fixed / YEAR, 9))
    return mixed, overhead, bill.retry, fixed


def quota(bits, density, *, live=LIVE, mean=MEAN, target=None):
    probability = PROBABILITY * density * bits
    if target is None:
        target = TARGETS[density][0]

    def score(jobs):
        assert 0 < jobs < mean
        missing = D(live) / (16 * (mean - jobs))
        fill = 1 - missing / jobs
        gross = fill * (1 - (1 - probability)**jobs)
        starts = RECOVERY.capacities(jobs, RECOVERY.MASS)[0] + 5000
        delivered, _ = RECOVERY.delivery(jobs, probability, fill, gross, RECOVERY.MASS,
                                          (starts, starts), INFLATION)
        return delivered - DEBIT, starts, missing

    jobs = int((1 - target - DEBIT).ln() / (1 - probability).ln())
    for _ in range(6):
        net, starts, shortage = score(jobs)
        if net >= target:
            break
        advance = (target - net) / (probability * (1 - probability)**jobs)
        jobs += int(advance.to_integral_value(rounding=ROUND_CEILING))
    prior = score(jobs - 1)[0]
    assert prior < target <= net and score(jobs)[0] == net
    print("Density, jobs, starts, slack, shortage, adjacent scores", density, jobs,
          starts, mean - jobs, round(shortage, 8), round(prior, 13), round(net, 13))
    return jobs, starts


def study():
    x, y, live, low, high = population()
    mixed, overhead, retry, fixed = proof_cost(low, high, terminal_price(x, y, live))
    full = LIVE * (-D(51 * 79584 * 1024) / (2**22 * 1023)).exp()
    assert MEAN <= full < MEAN + D(".01")
    windows = int((D(2)**(DEPTH - 44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44 + D(windows).ln() / D(2).ln()
    assert DEPTH <= bits < 82 and D(2)**(DEPTH - 44) > windows - 1
    late = (windows - (1 << 26)) * FEE / YEAR
    print("Mean, windows, b, early, late", round(full, 8), windows, round(bits, 14),
          EARLY, round(late, 9))
    for density, (_, baseline, _) in TARGETS.items():
        jobs, starts = quota(bits, density)
        other = (jobs * overhead + starts * retry + fixed + 3 * 86400) / YEAR
        for name, c0, c1 in (("unchanged", 720, 721), *LAYOUTS):
            fm, fp = rates(8_033_501_696, 0, c0, c1)
            m, p = fm * PRICES[0][1], fp * PRICES[0][2]
            main = jobs * (mixed * m + PLAIN * p)
            repeat = starts * D("1.05") * carry.SPAN * max(m, p)
            arithmetic = (main + repeat) / (1000 * YEAR)
            available = baseline - other - arithmetic
            all_cap = available / (EARLY + late)
            late_cap = (available - EARLY) / late
            at_target = other + arithmetic + EARLY + D(".75") * late
            print(name, "arithmetic, nonphase, full f, late f, full price, .75 late price,"
                  " saved %, speedup, headroom s/job", *(round(v, 9) for v in
                  (arithmetic, other, all_cap, late_cap, at_target + late / 4, at_target,
                   100 * (1 - at_target / baseline), baseline / at_target,
                   (baseline - at_target) * YEAR / jobs)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable supply and price checks")
    with localcontext() as context:
        context.prec = 60
        study()
