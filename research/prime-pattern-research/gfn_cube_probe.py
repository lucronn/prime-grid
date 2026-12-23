"""Train and evaluate cubic transition signs as repeatable evidence about GFN primes."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from math import comb
from random import Random
from time import process_time_ns as clock

import gmpy2 as mp
import numpy as np
from flint import fmpz, fmpz_poly

from gfn_noisy_stop import HORIZON, likelihood, nominate
from gfn_sign_ranking import PRIMES, choose, digest, screen


SIZE = 4096
WIDTH = 128
BLOCKS = SIZE//WIDTH
SHIFT = 26
SEED = 202612211131
ZERO = 256
BOUNDARY = likelihood(10, 5, 2)
STRICT = 1_100_251_809
REPS = 4095


def elapsed(start):
    return (clock()-start)*1e-6


def inventory(first, exponent):
    start = clock()
    ds = np.arange(first, first+100_000, 2, dtype=np.int64)
    assert ds[-1] < 1 << SHIFT
    permitted = [q for q in PRIMES if (q-1) % (2*exponent) == 0]
    j = exponent.bit_length()-1
    ds = ds[ds % 3 != 0]
    ds = ds[screen(ds, SHIFT, j, [q for q in permitted if q <= 1024])]
    cores = []
    for d in ds.tolist():
        if not mp.is_power(d):
            cores.append(d)
        if len(cores) == SIZE:
            break
    assert len(cores) == SIZE
    numbers = [(d << SHIFT)**exponent+1 for d in cores]
    assert all(n % 12 == 5 and n < 1 << (2*SHIFT*exponent) for n in numbers)
    common = elapsed(start)
    print("E, first/last D, N bit/digit widths, D hash, setup ms", exponent, cores[0], cores[-1],
          numbers[0].bit_length(), len(str(numbers[0])), digest(cores), round(common, 4))
    return cores, numbers, common


def classify(cores, numbers):
    flags = np.zeros(SIZE, dtype=bool)
    costs = np.zeros(SIZE)
    replay = 0
    for i, n in enumerate(numbers):
        start = clock()
        flags[i] = mp.powmod(3, n//2, n) == n-1
        if flags[i]:
            check = clock()
            assert pow(3, n//2, n) == n-1
            replay += elapsed(check)
        costs[i] = elapsed(start)
    print("Proth positives, D/label digest, full panel and positive replay ms",
          flags.sum(), digest(np.column_stack((cores, flags))), round(costs.sum(), 4), round(replay, 4))
    return flags, costs


def words(d, n, exponent):
    """Yield fresh transition words. The observed symbols alone are delivered."""
    rng = Random(SEED+(exponent << 32)+d)
    root = mp.mpz((d << SHIFT)**(exponent//4))
    modulus = mp.mpz(n)
    rotations = [root**i % modulus for i in range(8)]
    terms = [(u, rotations[(2*i) % 8]) for i, u in enumerate(rotations)]
    while True:
        x = mp.mpz(rng.randrange(n))
        y = x**3 % modulus
        yy = y*y % modulus
        code = 0
        for i, (u, uu) in enumerate(terms):
            sign = mp.jacobi(yy+y*u+uu, modulus)
            if not sign:
                code = ZERO
                break
            if sign < 0:
                code |= 1 << i
        yield code


def fixed(cores, numbers, exponent, count):
    rows = np.empty((SIZE, count), dtype=np.uint16)
    for i, (d, n) in enumerate(zip(cores, numbers, strict=True)):
        source = words(d, n, exponent)
        rows[i] = [next(source) for _ in range(count)]
    return rows


def crosscheck(cores, numbers, exponent, rows):
    """Rebuild sampled symbols using Python integers and FLINT."""
    for i in range(0, SIZE, 127):
        d, n = cores[i], numbers[i]
        rng = Random(SEED+(exponent << 32)+d)
        roots = [pow(d << SHIFT, j*(exponent//4), n) for j in range(8)]
        assert len(set(roots)) == 8 and roots[4] == n-1
        for stored in rows[i]:
            y = pow(rng.randrange(n), 3, n)
            signs = [fmpz(pow(y+u, 2, n)-u*y).jacobi(fmpz(n)) for u in roots]
            code = ZERO if 0 in signs else sum(1 << j for j, v in enumerate(signs) if v < 0)
            assert code == stored


def train():
    cores, numbers, setup = inventory(53_000_001, 4)
    start = clock()
    table = fixed(cores, numbers, 4, 4)
    features = elapsed(start)
    crosscheck(cores, numbers, 4, table)
    flags, pricing = classify(cores, numbers)
    start = clock()
    orbit = [min(((w << i) | (w >> (8-i))) & 255 for i in range(8)) for w in range(256)]
    size = Counter(orbit)
    positives, negatives = size.copy(), size.copy()
    for row, prime in zip(table.tolist(), flags, strict=True):
        counts = positives if prime else negatives
        counts.update(orbit[w] for w in row if w != ZERO)
    ratios = [Fraction(positives[x], negatives[x]) for x in orbit]
    bad = sorted(sorted(range(256), key=ratios.__getitem__)[:128])
    adverse = np.zeros(257, dtype=bool)
    adverse[bad] = True
    adverse[ZERO] = True
    fitting = elapsed(start)
    cost = setup+features+pricing.sum()+fitting
    print("Codes hash, necklaces, zeros, training features/fit/total ms",
          sha256(bytes(bad)).hexdigest(), len(size), np.sum(table == ZERO),
          *(round(x, 5) for x in (features, fitting, cost)))
    return adverse, cost


class ZeroSymbol(Exception):
    """A zero contradicts primality for the cubic quotients."""


def rule(row, probe, rng):
    return nominate([row], probe, 2, BOUNDARY, STRICT, HORIZON, rng)


def adaptive(cores, numbers, exponent, adverse, original):
    rng = Random(SEED+1+exponent)
    selected = []
    calls = []
    zero = 0
    for i, (d, n) in enumerate(zip(cores, numbers, strict=True)):
        source = words(d, n, exponent)

        def probe(row, step):
            code = next(source)
            if step < original.shape[1]:
                assert original[row, step] == code
            if code == ZERO:
                raise ZeroSymbol(step+1)
            return int(adverse[code])

        try:
            winner, count = rule(i, probe, rng)
        except ZeroSymbol as exc:
            winner, count = None, exc.args[0]
            zero += 1
        calls.append(count)
        if winner is not None:
            selected.append(winner)
    print("Selector calls, zero exits, candidates", sum(calls), zero, len(selected))
    return np.array(selected, dtype=int), np.array(calls)


@dataclass
class Holdout:
    exponent: int
    cores: list
    numbers: list
    groups: np.ndarray
    replies: np.ndarray
    zeros: np.ndarray
    deeper: np.ndarray
    counts: np.ndarray
    arms: dict
    prices: dict
    rng: np.random.Generator


def prepare(first, exponent, adverse):
    cores, numbers, common = inventory(first, exponent)
    rng = np.random.default_rng(SEED+2+exponent)
    start = clock()
    groups = np.arange(SIZE)//WIDTH
    tie = rng.random(SIZE)
    random = np.lexsort((tie, groups))
    shared = common+elapsed(start)
    start = clock()
    base = choose(random, groups, 16)
    prices = {"random": shared+elapsed(start)}

    start = clock()
    extension = [q for q in PRIMES if q > 1024 and (q-1) % (2*exponent) == 0]
    deeper = screen(np.array(cores), SHIFT, exponent.bit_length()-1, extension)
    extended = choose(random, groups, 16, deeper)
    prices["deeper"] = shared+elapsed(start)

    start = clock()
    data = fixed(cores, numbers, exponent, 12)
    replies = adverse[data]
    marked = np.any(data == ZERO, axis=1)
    ordering = np.lexsort((tie, replies.sum(axis=1), groups))
    top = choose(ordering, groups, 16, ~marked)
    prices["top"] = shared+elapsed(start)
    crosscheck(cores, numbers, exponent, data)
    print("Fixed words hash, zeros, extended survivors, top D hash",
          digest(data), np.sum(data == ZERO), deeper.sum(), digest(np.sort(np.array(cores)[top])))

    start = clock()
    selected, calls = adaptive(cores, numbers, exponent, adverse, data)
    prices["sequential"] = common+elapsed(start)
    arms = dict(random=base, deeper=extended, top=top, sequential=selected)
    assert len(top) == len(base) == len(extended) == 512
    return Holdout(exponent, cores, numbers, groups, replies, data == ZERO, deeper,
                   calls, arms, prices, rng)


def simulated(exponent, flags, repeated):
    source = Random(SEED+3+exponent)
    boundaries = Random(SEED+1+exponent)
    keep = []
    calls = 0
    for i, prime in enumerate(flags):
        first = source.randrange(10)
        cutoff = 2 if prime else 5

        def probe(row, step):
            draw = first if not step or repeated else source.randrange(10)
            return int(draw < cutoff)

        winner, count = rule(i, probe, boundaries)
        keep.append(winner is not None)
        calls += count
    print("Synthetic repeated, selected primes, composites, calls", repeated,
          np.sum(flags & keep), np.sum(~flags & keep), calls)


def evaluate(panel):
    print("Evaluation E", panel.exponent)
    flags, costs = classify(panel.cores, panel.numbers)
    rates = {}
    for prime, mask in ((False, ~flags), (True, flags)):
        bits = panel.replies[mask]
        clean = ~panel.zeros[mask]
        pairs = clean[:, :-1] & clean[:, 1:]
        lag = np.corrcoef(bits[:, :-1][pairs], bits[:, 1:][pairs])[0, 1]
        rates[prime] = bits[clean].mean()
        print("Prime class, clean adverse/total, rate, lag-one, still active after 1 4 8 12 24 48",
              prime, bits[clean].sum(), clean.sum(), round(rates[prime], 6), round(lag, 6),
              *[np.count_nonzero(panel.counts[mask] > h) for h in (1, 4, 8, 12, 24, 48)])
    by_arm = {}
    for name, indices in panel.arms.items():
        hits = np.bincount(panel.groups[indices[flags[indices]]], minlength=BLOCKS)
        by_arm[name] = hits
        print(name, "tested, hits, blocks, missed, recall, prepare, charged, discarded ms",
              len(indices), hits.sum(), np.count_nonzero(hits), flags.sum()-hits.sum(),
              round(hits.sum()/flags.sum(), 5), round(panel.prices[name], 4),
              round(panel.prices[name]+costs[indices].sum(), 4),
              round(costs.sum()-costs[indices].sum(), 4))

    positive = np.bincount(panel.groups[flags], minlength=BLOCKS)
    expected = positive/8
    hits = by_arm["top"]
    lift = hits.sum()/expected.sum()
    null = panel.rng.hypergeometric(positive, WIDTH-positive, 16, size=(REPS, BLOCKS)).sum(axis=1)
    p = (1+np.count_nonzero(null >= hits.sum()))/(REPS+1)
    blocks = panel.rng.integers(0, BLOCKS, size=(REPS, BLOCKS))
    ci = np.quantile(hits[blocks].sum(axis=1)/expected[blocks].sum(axis=1), [.025, .975])
    deep = by_arm["deeper"]
    passed = (rates[True] <= .20 and rates[False] >= .49
              and by_arm["sequential"].sum() >= .90*flags.sum()
              and lift >= 1.10 and ci[0] > 1 and p < .025
              and hits.sum() >= deep.sum() and np.count_nonzero(hits) >= np.count_nonzero(deep))
    print("Null mean, lift, CI, shuffled p, gate", expected.sum(), lift, ci, p, bool(passed))
    for repeated in (False, True):
        simulated(panel.exponent, flags, repeated)
    return costs, passed, flags


def reference(panel, flags, live):
    """Exact hit-count weights for 16 uniform picks in each eligible block."""
    assert np.all(live[flags])
    weights = fmpz_poly([1])
    for count, good in zip(live.reshape(-1, WIDTH).sum(axis=1).tolist(),
                           flags.reshape(-1, WIDTH).sum(axis=1).tolist(), strict=True):
        assert count >= 16
        ways = [comb(good, h)*comb(count-good, 16-h) for h in range(17)]
        assert sum(ways) == comb(count, 16)
        weights *= fmpz_poly(ways)
    observed = int(flags[panel.arms["top"]].sum())
    return weights, observed


def tail(weights, observed):
    """Compute the mean and inclusive upper tail after exact convolution."""
    total = int(weights(1))
    mean = Fraction(int(weights.derivative()(1)), total)
    chance = Fraction(total-int(sum(weights[i] for i in range(observed))), total)
    return float(mean), float(chance)


def compare(tests, outcomes):
    """Exploratory comparisons after the separate, frozen decisions."""
    for name in ("uniform", "nonzero", "deeper"):
        combined = fmpz_poly([1])
        hits = 0
        for panel, (_, _, flags) in zip(tests, outcomes, strict=True):
            pools = {"uniform": np.ones(SIZE, dtype=bool),
                     "nonzero": ~panel.zeros.any(axis=1), "deeper": panel.deeper}
            weights, observed = reference(panel, flags, pools[name])
            combined *= weights
            hits += observed
            print(name, panel.exponent, "mean and exact tail", *tail(weights, observed))
        print(name, "combined hits, mean and exact tail", hits, *tail(combined, hits))
    for panel, (_, _, flags) in zip(tests, outcomes, strict=True):
        top = panel.arms["top"]
        both = np.intersect1d(top, panel.arms["deeper"])
        print(panel.exponent, "overlap rows, primes, top removed by deeper sieve",
              len(both), flags[both].sum(), (~panel.deeper[top]).sum())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    model, fee = train()
    tests = [prepare(57_000_001, 8, model), prepare(61_000_001, 16, model)]
    outcomes = [evaluate(panel) for panel in tests]
    for key in tests[0].arms:
        paid = fee if key in ("top", "sequential") else 0
        for test, (costs, _, _) in zip(tests, outcomes, strict=True):
            paid += test.prices[key]+costs[test.arms[key]].sum()
        print(key, "two-panel CPU ms with training", round(paid, 4))
    print("Advance", all(passed for _, passed, _ in outcomes))
    compare(tests, outcomes)
