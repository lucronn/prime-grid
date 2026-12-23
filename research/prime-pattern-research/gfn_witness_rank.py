"""Frozen five-character GFN ranking on two out-of-range sets."""

from hashlib import sha256
from time import process_time_ns as clock

from gmpy2 import jacobi, powmod
import numpy as np

from structure import primes_through


SYMBOLS = (3, 5, 7, 11, 13)
PRIMES = primes_through(4096)
SEED = 20261221447
STRATA = 32
WIDTH = 256


def features(d, s, length):
    result = 0
    for q in SYMBOLS:
        residue = (pow(d << s, length, q)+1) % q
        symbol = pow(residue, (q-1)//2, q)
        assert symbol in (1, q-1)
        result = 2*result + int(symbol == q-1)
    return result


def label(d, s, length, signs):
    n = (d << s)**length+1
    assert (1 << (2*s*length)) > n and n % 4 == 1
    symbols = [jacobi(q, n) for q in SYMBOLS]
    assert signs == sum((value == -1) << (4-i) for i, value in enumerate(symbols))
    start = clock()
    a = 3
    while jacobi(a, n) != -1:
        a += 2
    prime = powmod(a, (n-1)//2, n) == n-1
    power = clock()-start
    replay = 0
    if prime:
        start = clock()
        assert pow(a, (n-1)//2, n) == n-1
        replay = clock()-start
    return int(prime), power, replay


def prepare(s, j):
    start = clock()
    length = 1 << j
    first = (1 << (s-1))+1
    ds = range(first, first+2*STRATA*WIDTH, 2)
    assert ds[-1] < 1 << s
    small = [q for q in PRIMES if q <= 257 and (q-1) % (2*length) == 0]
    live = [d for d in ds if all(pow(d << s, length, q) != q-1 for q in small)]
    strata = (np.array(live)-first)//(2*WIDTH)
    scan = clock()-start
    start = clock()
    signs = np.array([features(d, s, length) for d in live])
    feature_time = clock()-start
    print("s, j, survivors, scan s, signs s", s, j, len(live), scan/1e9, feature_time/1e9)
    return live, strata, signs, scan, feature_time


def labels(ds, s, j, signs):
    rows = [label(d, s, 1 << j, int(chi)) for d, chi in zip(ds, signs, strict=True)]
    flags, powers, replays = np.array(rows, dtype=np.int64).T
    raw = np.column_stack((ds, flags)).astype("<u4").tobytes()
    print("Labels positive, full power and replay s, SHA256", flags.sum(), powers.sum()/1e9,
          replays.sum()/1e9, sha256(raw).hexdigest())
    return flags, powers+replays


def train():
    ds, _, signs, scan, feature_time = prepare(17, 3)
    flags, work = labels(ds, 17, 3, signs)
    start = clock()
    counts = np.bincount(signs, minlength=32)
    positives = np.bincount(signs, weights=flags, minlength=32)
    rates = (positives+64*flags.mean())/(counts+64)
    rates.flags.writeable = False
    fit = clock()-start
    cost = scan+feature_time+work.sum()+fit
    print("Training patterns, size extrema, fit s, charged s",
          np.count_nonzero(counts), counts.min(), counts.max(), fit/1e9, cost/1e9)
    return rates, cost


def select(priority, groups, quota):
    chosen = np.zeros(len(priority), dtype=bool)
    for group, k in zip(groups, quota, strict=True):
        order = group[np.argsort(priority[group], kind="stable")]
        eligible = order[np.isfinite(priority[order])]
        chosen[eligible[:k]] = True
    return chosen


def evaluate(s, j, rates, training):
    ds, strata, signs, scan, feature_time = prepare(s, j)
    start = clock()
    rng = np.random.default_rng(SEED+j)
    groups = [np.flatnonzero(strata == i) for i in range(STRATA)]
    sizes = np.array(list(map(len, groups)))
    quota = sizes//10
    tie = rng.random(len(ds))
    common = scan+clock()-start
    start = clock()
    random = select(tie, groups, quota)
    shuffle_time = clock()-start
    start = clock()
    # Use stable sorting in the common random order for equal trained rates.
    order = [indices[np.argsort(tie[indices])] for indices in groups]
    ranked = select(-rates[signs], order, quota)
    rank_time = clock()-start
    start = clock()
    extended = [q for q in PRIMES if q > 257 and (q-1) % (2 << j) == 0]
    rough = [all(pow(d << s, 1 << j, q) != q-1 for q in extended) for d in ds]
    deeper = select(np.where(rough, tie, np.inf), groups, quota)
    deep_time = clock()-start
    assert ranked.sum() == random.sum() == quota.sum() and deeper.sum() <= quota.sum()
    # All three lists are frozen before this split's labels are computed.
    flags, work = labels(ds, s, j, signs)
    assert np.all(np.array(rough)[flags == 1])
    positives = np.bincount(strata, weights=flags, minlength=STRATA).astype(int)
    expected = positives*quota/sizes
    hits = np.bincount(strata, weights=ranked*flags, minlength=STRATA)
    # Under a uniform within-stratum permutation, selected hits are hypergeometric.
    null = rng.hypergeometric(positives, sizes-positives, quota, size=(1999, STRATA)).sum(axis=1)
    shuffled = (1+np.count_nonzero(null >= hits.sum()))/2000
    draws = rng.integers(0, STRATA, size=(3999, STRATA))
    ratios = hits[draws].sum(axis=1)/expected[draws].sum(axis=1)
    low, high = np.quantile(ratios, [.025, .975])
    lift = hits.sum()/expected.sum()
    print("Expected, lift, interval, permutation p, shuffled range", expected.sum(), lift,
          low, high, shuffled, np.quantile(null, [.025, .975]))
    for name, chosen, elapsed in (("rank", ranked, feature_time+rank_time),
                                  ("random", random, shuffle_time),
                                  ("deeper", deeper, deep_time)):
        found = flags[chosen].sum()
        charged = common+elapsed+work[chosen].sum()
        print(name, "jobs, hits, recall, missed, own overhead s, selected+prep s, incl fit s, discarded s",
              chosen.sum(), found, found/flags.sum(), flags.sum()-found, elapsed/1e9,
              charged/1e9, (charged+(training if name == "rank" else 0))/1e9, work[~chosen].sum()/1e9)
    return lift >= 1.10 and low > 1 and shuffled < .025 and hits.sum() >= flags[deeper].sum()


def physical():
    """Certify a minimum tie size per character, without assigning prime labels."""
    import gfn_bases as base
    import gfn_rank_budget as rank
    from gfn_universal_witness import LOW, HIGH, PERIOD
    from structure import progression_primes

    groups = [[] for _ in range(32)]
    for d in range(LOW, LOW+PERIOD, 2):
        signs = features(d, base.SHIFT, base.L)
        n = pow(d << base.SHIFT, base.L, 4*PERIOD)+1
        assert signs == sum((jacobi(q, n) == -1) << (4-i) for i, q in enumerate(SYMBOLS))
        groups[signs].append(d)
    print("Character counts over a period", list(map(len, groups)))
    primes = progression_primes(2*base.L, 1 << 32)
    assert len(primes) == 44
    survivors = []
    for group in groups:
        found = 0
        for i in range(1536):
            block, position = divmod(i, len(group))
            d = group[position]+block*PERIOD
            assert d <= HIGH
            if all(pow(d << base.SHIFT, base.L, p) != p-1 for p in primes):
                found += 1
        survivors.append(found)
    assert min(survivors) >= 1024
    print("Physical partial counts", survivors)
    mass = 6_038_901*rank.GAMMA*32/rank.WIDTHS[-1]
    for minimum in (1024, min(survivors)):
        print("Minimum class, expected total, success ceiling, mass required",
              minimum, mass, 12*mass/minimum, rank.TARGET*minimum/12)


if __name__ == "__main__":
    table, cost = train()
    results = [evaluate(s, j, table, cost) for s, j in ((18, 4), (19, 5))]
    print("Pass both gates", all(results))
    physical()
