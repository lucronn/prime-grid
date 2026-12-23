"""Sample a rough progression through one prefix prime and a stopped random walk."""

from collections import Counter
from math import isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz


START = 33_556_075
STEP = 1798
SIZE = 16_384
END = START + STEP * (SIZE - 1)
ROOT = isqrt(END)
CUTOFF = 256
HEIGHT = 10


def sample(rand, stats):
    while True:
        stats["chains"] += 1
        d = 1
        top = ROOT
        while top > CUTOFF:
            top = rand.randrange(1, top + 1)
            if top > CUTOFF:
                stats["prefix tests"] += 1
                if fmpz(top).is_prime():
                    if d != 1:
                        d = 0
                        break
                    d = top
        if not d:
            continue
        k0 = -START * pow(STEP, -1, d) % d
        height = 1
        while height < HEIGHT:
            if rand.randrange(2) == 0:  # K=1 at this scale
                height += 1
                continue
            k = k0 + d * (rand.randrange(SIZE + ROOT) // d)
            if k >= SIZE:
                continue
            n = START + STEP * k
            p = n // d
            if p >= d:
                stats["terminal tests"] += 1
                if d == 1:
                    stats["whole labels"] += 1
                if fmpz(p).is_prime():
                    if d == 1:
                        stats["whole-label prime hits"] += 1
                    height -= 1
                    if not height:
                        return n


def calls_per_output(raw, valid, multiplier, prime_share):
    """Count whole labels tested, including every walk abandoned at HEIGHT."""
    ratio = multiplier * valid * raw
    hit = ratio * (1 - ratio**(HEIGHT - 1)) / (1 - ratio**HEIGHT)
    # The expected final height equals HEIGHT times the probability of restart.
    upward = (HEIGHT * (1 - hit) - 1) / (1 - ratio)
    walks = prime_share / hit
    return walks * valid * multiplier * upward


def direct_control(target_hits):
    """Count every positive on independent uniform draws, with replacement."""
    rand = Random(20261220)
    tests = hits = 0
    while hits < target_hits:
        n = START + STEP * rand.randrange(SIZE)
        tests += 1
        hits += int(fmpz(n).is_prime())
    return tests


def control():
    # Enumerate paths by matching prime lists on congruence classes.
    # Separately use a primorial only for validating the small target law.
    primorial = prod(p for p in range(2, CUTOFF + 1) if fmpz(p).is_prime())
    labels = range(START, END + 1, STEP)
    target = {n for n in labels if fmpz(n).gcd(primorial) == 1}
    primes = {n for n in labels if fmpz(n).is_prime()}
    groups = {1: primes}
    for d in range(CUTOFF + 1, ROOT + 1):
        if not fmpz(d).is_prime():
            continue
        first = pow(d, -1, STEP)
        lo = max(d, (START + d - 1) // d)
        first += ((lo - first + STEP - 1) // STEP) * STEP
        hits = {d * p for p in range(first, END // d + 1, STEP) if fmpz(p).is_prime()}
        if hits:
            groups[d] = hits
    support = set.union(*groups.values())
    assert support <= target and sum(map(len, groups.values())) == len(support)
    assert (len(primes), len(support), len(target)) == (1987, 3512, 3523)
    weights = {}
    for d, hits in groups.items():
        r = arb(d * len(hits)) / (SIZE + ROOT)
        assert r < arb("0.59")
        weights[d] = (1 - r ** (HEIGHT - 1)) / (1 - r ** HEIGHT)
    total = sum(weights[d] * len(hits) for d, hits in groups.items())
    distance = 1 - sum(min(arb(1) / len(target), weights[d] / total) * len(hits)
                       for d, hits in groups.items())
    share = weights[1] * len(primes) / total
    print("Support, TV, prime share", len(support), distance, share)
    assert distance < arb("0.00313")
    rand = Random(20261219)
    stats = Counter()
    start = process_time()
    draws = [sample(rand, stats) for _ in range(SIZE)]
    elapsed = process_time() - start
    assert set(draws) <= support
    returned = sum(n in primes for n in draws)
    assert returned == 9263
    raw = arb(len(primes)) / SIZE
    expected = calls_per_output(raw, arb(SIZE) / (SIZE + ROOT), 1, share)
    actual = arb(stats["whole labels"]) / SIZE
    assert abs(actual / expected - 1) < arb("0.02")
    print("Draws and prime outputs", len(draws), returned, stats)
    print("Whole-label calls per output, predicted and observed", expected, actual)
    start = process_time()
    direct_tests = direct_control(returned)
    direct_elapsed = process_time() - start
    print("Direct tests for the same number of positives", direct_tests)
    print("CPU seconds, instrumented walk and direct", elapsed, direct_elapsed)


def scale():
    n = 332_192_810
    b = 96_878_845
    two = arb(2)
    k = 2 ** 22
    low = arb(n) / b - 1
    high = arb(n + 1) / b - 1
    t = 1 / high
    triple = (high.log() * (high - 1).log() + t.polylog(2) - (1 - t).polylog(2)) / 2
    error = two ** -70
    z = 1 / low
    lower = 1 + low.log() + (low.log() * (low - 1).log()
                             + z.polylog(2) - (1 - z).polylog(2)) / 2
    omitted = (triple + error) / (lower - error)
    assert omitted < arb("0.018522")
    assert n - 2 - 110_948_865 - 166_096_406 == 55_147_537
    cap = arb("4.0001") * k / (55_147_537 * two.log())
    assert cap < arb("0.44")
    loss = arb("0.44") ** (HEIGHT - 1)
    assert omitted + loss < arb("0.019141")
    success = (1 - loss) / (1 + high.log() + error)
    assert success > arb("0.52948")
    prime_floor = arb("8.65e-9")
    assert arb("0.999") * 2 / ((n + 1) * two.log()) > prime_floor
    assert arb("2.001") / (n * two.log()) < arb("8.70e-9")
    assert two * b / (n + 1) - error > arb("0.58")
    prefix_calls = 1 + (arb(n + 1) / 2 - b) * two.log()
    terminal_calls = k * (HEIGHT - 1) * arb("1.44") / arb("0.56")
    accept = arb("0.58") * k * prime_floor * (1 - loss)
    assert (prefix_calls + terminal_calls) / accept < 7_000_000_000
    print("TV upper, prime lower, acceptance lower", omitted + loss, success, accept)
    # Use a wider allowance than the prime-window error to include q/phi(q).
    raw_min = 2 * (1 - two**-47) / ((n + 1) * two.log())
    raw_max = 2 * (1 + two**-47) / (n * two.log())
    raw = raw_min.union(raw_max)
    valid = (1 - two**-1000).union(arb(1))
    ratio = k * raw * valid
    weight = (1 - ratio**(HEIGHT - 1)) / (1 - ratio**HEIGHT)
    other = ((low.log() - error) * (1 - loss)).union(high.log() + error)
    share = weight / (weight + other)
    calls = calls_per_output(raw, valid, k, share)
    per_prime = calls_per_output(raw, valid, k, arb(1))
    assert arb("0.52981") < share < arb("0.52997")
    assert 546_666_000 < calls < 546_826_000
    assert arb("8.9621") < per_prime * raw < arb("8.9623")
    crossing = -two.log() / (1 - raw).log()
    assert 79_801_518 < crossing < 79_801_519
    print("Whole-label calls per output, per returned prime", calls, per_prime)
    print("Direct mean and 50% crossing before rounding up", 1 / raw, crossing)


if __name__ == "__main__":
    ctx.prec = 128
    control()
    scale()
