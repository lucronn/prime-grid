"""Test a fixed sixteen-bit grid score before and after its matched direct sieve."""

from dataclasses import dataclass
from math import log1p
from time import process_time_ns as clock

from flint import fmpz
import numpy as np

from gfn_core_rank import certify, replay, select
from gfn_sign_ranking import screen
from gfn_symmetric_grid import digest
from structure import primes_through


BLOCKS = 40
SIDE = 32
REPS = 4095


def signatures(left, right, power, moduli):
    """Calculate each axis separately. All primes in the two axes exceed the moduli."""
    xs, ys = [], []
    for q in moduli:
        x = (4*left) % q
        y = (4*right) % q
        for _ in range(power.bit_length()-1):
            x = x*x % q
            y = y*y % q
        inverse = np.array([q-pow(v,-1,q) for v in range(1,q)], dtype=np.int64)
        xs.append(x)
        ys.append(inverse[y-1])
    return np.array(xs), np.array(ys)


def direct(axes):
    xs, ys = axes
    keep = np.ones((BLOCKS, SIDE, SIDE), dtype=bool)
    for x, y in zip(xs, ys, strict=True):
        keep &= x[:, :, None] != y[:, None, :]
    return keep.ravel()


def rank(axes, moduli, power):
    """Only two sixteen-bit messages index the table at a cell."""
    def words(values):
        result = np.zeros((BLOCKS, SIDE), dtype=np.uint16)
        for i, (row, q) in enumerate(zip(values, moduli, strict=True)):
            result |= (row > q//2).astype(np.uint16) << i
        return result

    x, y = map(words, axes)
    price = np.zeros(1, dtype=np.int64)
    for q in moduli:
        k = (q-1)//(2*power)
        weight = round(log1p(1/(k-1)) * 2**32)
        price = np.concatenate((price+weight, price))
    assert len(price) == 1 << 16
    return price[x[:, :, None] ^ y[:, None, :]].ravel()


@dataclass
class Comparison:
    pool: np.ndarray
    groups: np.ndarray
    sizes: np.ndarray
    picks: dict
    fees: dict


def choose(eligible, extended, strata, priority, score, setup, rank_fee, extension_fee):
    start = clock()
    pool = np.flatnonzero(eligible)
    _, groups, sizes = np.unique(strata[pool], return_inverse=True, return_counts=True)
    quota = sizes//4
    setup += clock()-start
    picks, fees = {}, {}
    for name, extra in (("uniform", 0), ("rank", rank_fee), ("direct", extension_fee)):
        start = clock()
        keys = (priority[pool], score[pool], groups) if name == "rank" else (priority[pool], groups)
        order = np.lexsort(keys)
        if name == "direct":
            order = order[extended[pool[order]]]
        picks[name] = pool[select(order, groups, quota)]
        fees[name] = setup+extra+clock()-start
        assert len(picks[name]) <= quota.sum()
    assert len(picks["rank"]) == len(picks["uniform"]) == quota.sum()
    return Comparison(pool, groups, sizes, picks, fees)


def prepare(power, seeds, generation):
    start = clock()
    data = np.array(seeds, dtype=np.int64).reshape(BLOCKS, 2*SIDE)
    left, right = data[:, ::2], data[:, 1::2]
    cores = (left[:, :, None]*right[:, None, :]).ravel()
    heights = np.array([((16*v)**power+1).bit_length() for v in cores.tolist()])
    strata = 1024*(np.arange(len(cores))//SIDE**2)+heights
    priority = np.random.default_rng(20261221620+power).random(len(cores))
    primes = [q for q in primes_through(4096) if (q-1) % (2*power) == 0]
    initial = [q for q in primes if q < 1+8*power]
    first = primes[len(initial):len(initial)+16]
    later = primes[len(initial)+16:len(initial)+32]
    assert len(later) == 16 and max(later) < min(seeds)
    j = power.bit_length()-1
    common = screen(cores, 4, j, initial)
    setup = generation+clock()-start
    start = clock()
    axes = signatures(left, right, power, first)
    axes_fee = clock()-start
    start = clock()
    score = rank(axes, first, power)
    score_fee = clock()-start
    start = clock()
    after = common & direct(axes)
    join_fee = clock()-start
    start = clock()
    deep = after & direct(signatures(left, right, power, later))
    deeper_fee = clock()-start
    assert np.array_equal(after, common & screen(cores, 4, j, first))
    assert np.array_equal(deep, after & screen(cores, 4, j, later))
    before = choose(common, after, strata, priority, score, setup, axes_fee+score_fee, axes_fee+join_fee)
    primary = choose(after, deep, strata, priority, score, setup+axes_fee+join_fee, score_fee, deeper_fee)
    assert len(np.unique(cores)) == len(cores)
    print("L, heights, band endpoints, counts", power, (min(heights).item(),max(heights).item()),
          initial[-1], first[-1], later[-1], len(cores), common.sum(), after.sum(), deep.sum())
    print("Setup, axes, score, join, deep ms",
          *(round(t/1e6, 3) for t in (setup, axes_fee, score_fee, join_fee, deeper_fee)))
    for policy in (before, primary):
        print("Frozen picks", *(digest(cores[pick]) for pick in policy.picks.values()))
    return power, left, right, cores, before, primary, deep


def evaluate(policy, flags, costs, rng):
    sizes, groups, pool = policy.sizes, policy.groups, policy.pool
    quota = sizes//4
    positives = np.bincount(groups[flags[pool]], minlength=len(sizes))
    expected = np.bincount(pool//SIDE**2, weights=flags[pool]*quota[groups]/sizes[groups],
                           minlength=BLOCKS)
    print("Pool, total primes, expected hits", len(pool), positives.sum(), round(expected.sum(), 6))
    hits = {}
    for name, picks in policy.picks.items():
        hits[name] = np.bincount(picks[flags[picks]]//SIDE**2, minlength=BLOCKS)
        found = hits[name].sum()
        charged = costs[picks].sum(axis=0)
        print(name, "slots, hits, lift, blocks, recall, missed", len(picks), found,
              round(found/expected.sum(), 6), np.count_nonzero(hits[name]),
              round(found/positives.sum(), 6), positives.sum()-found)
        print("Setup, primary, replay, total, discarded label ms",
              *(round(v/1e6, 3) for v in (policy.fees[name], *charged, policy.fees[name]+charged.sum(),
                                         costs.sum()-charged.sum())))
    count = hits["rank"].sum()
    null = rng.hypergeometric(positives, sizes-positives, quota, size=(REPS,len(sizes))).sum(axis=1)
    p = (1+np.count_nonzero(null >= count))/(REPS+1)
    blocks = rng.integers(0, BLOCKS, size=(REPS,BLOCKS))
    ratios = hits["rank"][blocks].sum(axis=1)/expected[blocks].sum(axis=1)
    low, high = np.quantile(ratios, [.025,.975])
    passed = (count >= 1.10*expected.sum() and p < .025 and low > 1 and
              count >= hits["direct"].sum() and
              np.count_nonzero(hits["rank"]) >= np.count_nonzero(hits["direct"]))
    print("Shuffle p, block interval, gate", p, low, high, passed)
    return passed


def label(power, left, right, cores, before, primary, deep):
    primes = frozenset([2, *left.ravel().tolist(), *right.ravel().tolist()])
    assert all(fmpz(p).is_prime() for p in primes)
    flags = np.zeros(len(cores), dtype=bool)
    costs = np.zeros((len(cores),2), dtype=np.int64)
    for index in before.pool.tolist():
        start = clock()
        block, position = divmod(index, SIDE**2)
        i, j = divmod(position, SIDE)
        x, y = int(left[block,i]), int(right[block,j])
        base = 16*int(cores[index])
        witnesses = certify(base, power, (2,2,2,2,x,y))
        costs[index,0] = clock()-start
        if witnesses is not None:
            start = clock()
            replay(base, power, witnesses, primes=primes)
            costs[index,1] = clock()-start
            flags[index] = True
    assert np.all(~flags | deep)
    print("L and all prime cores", power, digest(cores[flags]))
    rng = np.random.default_rng(20261221720+power)
    print("Before the scored band")
    evaluate(before, flags, costs, rng)
    print("After the scored band")
    return evaluate(primary, flags, costs, rng)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable sieve and certificate checks")
    start = clock()
    seeds = [p for p in primes_through(150000) if p > 65536][:5120]
    assert len(seeds) == len(set(seeds)) == 5120
    generation = clock()-start
    panels = [prepare(4, seeds[:2560], generation), prepare(8, seeds[2560:], generation)]
    print("Two-panel decision", all([label(*panel) for panel in panels]))
