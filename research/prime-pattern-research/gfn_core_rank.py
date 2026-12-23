"""Test a predeclared smoothness ranking on two small powers of the disjoint GFN bases."""

from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import gcd, prod
from time import process_time_ns as clock

import gmpy2 as mp
import numpy as np

import gfn_disjoint_grid as grid
from gfn_sign_ranking import screen
from gfn_symmetric_grid import digest
from structure import primes_through


SIDE = 768
REPS = 4095
REPLAY_PRIMES = frozenset(primes_through(2048))


@dataclass
class Panel:
    j: int
    values: np.ndarray
    components: tuple
    pairs: np.ndarray
    groups: np.ndarray
    sizes: np.ndarray
    deeper: np.ndarray
    arms: dict
    fees: dict


def shuffled(lo, hi):
    values, codes = grid.axis(lo, hi)
    order = sorted(range(len(values)), key=lambda i: sha256(f"core-rank-{values[i]}".encode()).digest())
    values = np.array(values, dtype="<u8")[order]
    factors = [tuple(grid.SEEDS[c] for c in codes[i]) for i in order]
    assert all(prod(row) == x for row, x in zip(factors, values.tolist(), strict=True))
    return values, factors


def populations():
    left, xs = shuffled(632161, 659273)
    right, ys = shuffled(659293, 686495)
    assert max(grid.SEEDS) < 2048 and len(left) == len(right) > 3*SIDE
    lower, upper = int(min(left))*int(min(right)), int(max(left))*int(max(right))
    assert 5**16 < upper < 5**17
    powers = []
    for exponent in primes_through(16):
        lo = int(mp.iroot(lower-1, exponent)[0])+1
        hi = int(mp.iroot(upper, exponent)[0])
        powers.extend(i**exponent for i in range(lo | 1, hi+1, 2))
    powers = np.asarray(powers, dtype="<u8")
    panels = []
    for j in (2, 3):
        segment = slice((j-2)*SIDE, (j-1)*SIDE)
        raw = np.multiply.outer(left[segment], right[segment]).ravel()
        ds, pairs = np.unique(raw, return_index=True)
        keep = ~np.isin(ds, powers)
        print("j, pairs, distinct, primitive", j, len(raw), len(ds), int(keep.sum()))
        panels.append((ds[keep], pairs[keep], (xs[segment], ys[segment])))
    shared = np.intersect1d(panels[0][0], panels[1][0], assume_unique=True)
    print("Common cores excluded from both panels", len(shared))
    result = []
    for ds, pairs, components in panels:
        keep = ~np.isin(ds, shared, assume_unique=True)
        result.append((ds[keep], pairs[keep], components))
    assert not np.intersect1d(result[0][0], result[1][0], assume_unique=True).size
    return result


def height_groups(ds, j, width=26):
    # Every transition between adjacent bit lengths has an exact integer endpoint.
    def bits(d):
        return ((2*int(d))**(1 << j)+1).bit_length()

    cuts = [int(mp.iroot((1 << h)-2, 1 << j)[0])//2
            for h in range(bits(ds[0]), bits(ds[-1]))]
    heights = np.searchsorted(np.asarray(cuts, dtype="<u8"), ds, side="left")
    changes = np.diff(ds >> width) | np.diff(heights).astype("<u8")
    starts = np.r_[0, np.flatnonzero(changes)+1]
    sizes = np.diff(np.r_[starts, len(ds)])
    for a, b in zip(starts, starts+sizes, strict=True):
        assert bits(ds[a]) == bits(ds[b-1])
    print("Height range, groups, minimum and maximum size",
          bits(ds[0]), bits(ds[-1]), len(sizes), sizes.min(), sizes.max())
    return np.repeat(np.arange(len(sizes)), sizes), sizes


def select(order, groups, quota):
    ids = groups[order]
    counts = np.bincount(ids, minlength=len(quota))
    first = counts.cumsum()-counts
    return order[np.arange(len(order))-first[ids] < quota[ids]]


def prepare(j, data, preparation):
    start = clock()
    ds, pairs, components = data
    primes = [q for q in primes_through(4096) if (q-1) % (2 << j) == 0]
    common = screen(ds, 1, j, [q for q in primes if q < 2048])
    values, pairs = ds[common], pairs[common]
    groups, sizes = height_groups(values, j)
    quota = sizes//2
    tie = np.random.default_rng(20261222500+j).random(len(values))
    fixed = preparation+clock()-start
    start = clock()
    random = np.lexsort((tie, groups))
    random_fee = clock()-start
    start = clock()
    arms = {"random": select(random, groups, quota)}
    fees = {"random": fixed+random_fee+clock()-start}
    start = clock()
    left, right = [np.array([max(row) for row in axis]) for axis in components]
    scores = np.maximum(left[pairs//SIDE], right[pairs % SIDE])
    order = np.lexsort((tie, scores, groups))
    rank_fee = clock()-start
    for name, take in (("smooth", quota), ("trim", sizes-sizes//16)):
        start = clock()
        arms[name] = select(order, groups, take)
        fees[name] = fixed+rank_fee+clock()-start
    start = clock()
    deeper = screen(values, 1, j, [q for q in primes if q >= 2048])
    arms["deeper"] = select(random[deeper[random]], groups, quota)
    fees["deeper"] = fixed+random_fee+clock()-start
    chosen = arms["smooth"]
    assert len(chosen) == quota.sum() == len(arms["random"])
    assert all(d % 3 and d % 2 for d in values.tolist())
    print("j, eligible, screened, deeper, selected, score quartiles", j, len(ds), len(values),
          int(deeper.sum()), len(chosen), np.quantile(scores, [.25, .5, .75]))
    print("Common and ranking ms", fixed/1e6, rank_fee/1e6)
    print("Survivor, primary and deeper selection digests", digest(values),
          digest(np.sort(values[chosen])), digest(np.sort(values[arms["deeper"]])))
    return Panel(j, values, components, pairs, groups, sizes, deeper, arms, fees)


def certify(base, exponent, parts):
    """A failed Euler test proves compositeness. Certify each pass by the full N−1 criterion."""
    m = base**exponent
    n = m+1
    assert n % 12 == 5
    if mp.powmod(3, m//2, n) != m:
        return None
    assert prod(parts) == base
    witnesses = {2: 3}
    for r in sorted(set(parts)-{2}):
        for a in range(3, 64):
            if a != 3 and mp.powmod(a, m, n) != 1:
                return None
            if gcd(int(mp.powmod(a, m//r, n))-1, n) == 1:
                witnesses[r] = a
                break
        else:
            raise ArithmeticError("unresolved Euler pass")
    return witnesses


def replay(base, exponent, witnesses, *, primes=REPLAY_PRIMES):
    n = base**exponent+1
    product = 1
    roots = {}
    for r, a in witnesses.items():
        assert r in primes
        if a not in roots:
            roots[a] = pow(a, base**(exponent-1), n)
        value = pow(roots[a], base//r, n)
        assert pow(value, r, n) == 1 and gcd(value-1, n) == 1
        while base % (product*r) == 0:
            product *= r
    assert product == base


def classify(panel, shift):
    xs, ys = panel.components
    exponent = 1 << panel.j
    prefix = (2,)*shift
    flags = np.zeros(len(panel.values), dtype=bool)
    costs = np.zeros((len(flags), 2), dtype=np.int64)
    for i, (d, pair) in enumerate(zip(panel.values.tolist(), panel.pairs.tolist(), strict=True)):
        start = clock()
        x, y = divmod(pair, len(ys))
        witnesses = certify(d << shift, exponent, prefix+xs[x]+ys[y])
        costs[i, 0] = clock()-start
        if witnesses is not None:
            start = clock()
            replay(d << shift, exponent, witnesses)
            costs[i, 1] = clock()-start
            flags[i] = True
    assert not np.any(flags & ~panel.deeper)
    return flags, costs


def label(panel):
    flags, costs = classify(panel, 1)
    primary = panel.arms["smooth"]
    print("j, prime count, selected prime hash", panel.j, int(flags.sum()),
          digest(np.sort(panel.values[primary[flags[primary]]])))
    return flags, costs


def evaluate(panel):
    flags, costs = label(panel)
    sizes, groups = panel.sizes, panel.groups
    count = len(sizes)
    positives = np.bincount(groups[flags], minlength=count)
    quota = sizes//2
    expected = positives*quota/sizes
    results = {}
    for name, selected in panel.arms.items():
        hits = np.bincount(groups[selected[flags[selected]]], minlength=count)
        results[name] = hits
        spent = costs[selected].sum(axis=0)
        discards = costs.sum()-spent.sum()
        uniform = sum(positives*np.bincount(groups[selected], minlength=count)/sizes)
        print(name, "slots, hits, expected, lift, occupied, recall, missed",
              len(selected), hits.sum(), round(uniform, 6), round(hits.sum()/uniform, 7),
              np.count_nonzero(hits), round(hits.sum()/flags.sum(), 6), flags.sum()-hits.sum())
        print("Preparation, tests, replay, charged and discarded label ms",
              *(round(t/1e6, 3) for t in (panel.fees[name], *spent, panel.fees[name]+spent.sum(), discards)))
    rng = np.random.default_rng(20261222510+panel.j)
    null = rng.hypergeometric(positives, sizes-positives, quota, size=(REPS, count)).sum(axis=1)
    hits = results["smooth"]
    p = (1+np.count_nonzero(null >= hits.sum()))/(REPS+1)
    blocks = rng.integers(0, count, size=(REPS, count))
    ratios = hits[blocks].sum(axis=1)/expected[blocks].sum(axis=1)
    ci = np.quantile(ratios, [.025, .975])
    control = results["deeper"]
    passed = (hits.sum() >= 1.05*expected.sum() and p < .025 and ci[0] > 1
              and hits.sum() >= control.sum() and np.count_nonzero(hits) >= np.count_nonzero(control))
    print("Shuffle interval, p, bootstrap interval, gate", np.quantile(null, [.025, .975]), p, ci, passed)
    return passed


def sensitivity():
    half, jobs = 874_000, 1_653_816
    p = grid.budget.models.prime_rate(D(1))
    target = (1-p)**jobs
    print("Uniform probability and gross target", p, 1-target)
    for lift in map(D, ("0", ".05", ".10", ".25", ".50", ".90")):
        high, low = p*(1+lift), p*(1-lift)

        def miss(n):
            return (1-high)**min(half, n)*(1-low)**max(0, n-half)

        left, right = 0, jobs
        while right-left > 1:
            mid = (left+right)//2
            if miss(mid) <= target:
                right = mid
            else:
                left = mid
        assert miss(right) <= target < miss(right-1)
        print("Lift, count, saved, %, speedup", lift, right, jobs-right,
              round(100*(1-right/jobs), 6), round(jobs/right, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with proof and holdout checks")
    with localcontext() as context:
        context.prec = 60
        sensitivity()
    start = clock()
    inputs = populations()
    preparation = clock()-start
    panels = [prepare(j, data, preparation) for j, data in enumerate(inputs, 2)]
    outcomes = [evaluate(panel) for panel in panels]
    print("Both held-out comparisons passed", all(outcomes))
