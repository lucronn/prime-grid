"""Preceding-power phase ranks on two prime sets and an archived screen."""

import gzip
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import ceil, comb, expm1, fsum, log1p, prod
from time import process_time, process_time_ns

import gmpy2 as mp
import numpy as np

import gfn_bases as base
from gfn_residue_oracle import LIVE, RATE, TARGET, forecast, success
from gfn_universal_witness import LOW, HIGH, TOTAL
from gfn_witness_rank import PRIMES, features, label, select


SEED = 20261221451
REPS = 9999


def digest(rows):
    return sha256(np.asarray(rows, dtype="<u4").tobytes()).hexdigest()


def scaled_log(ds, bits):
    """Directed MPFR brackets for floor(2**bits log2 D)."""
    def rounded(mode):
        with mp.context(precision=112, round=mode):
            return [int(mp.floor(mp.log2(int(d)) * (1 << bits))) for d in ds]

    values = rounded(mp.RoundDown)
    assert values == rounded(mp.RoundUp)
    return values


def physical_groups():
    """Count 19-bit phase bins in batches, refining every ambiguous endpoint."""
    start = process_time()
    width = 1024
    anchors = np.arange(LOW, HIGH+1, 2*width, dtype=np.int64)
    anchor_logs = np.array(scaled_log(anchors, 58), dtype=np.int64)
    bins = np.zeros(1 << 19, dtype=np.int64)
    offsets = np.arange(width)*2
    refined = 0
    scale = 2**40/np.log(2.)
    for batch in range(0, len(anchors), 64):
        current = anchors[batch:batch+64, None]
        fixed = anchor_logs[batch:batch+64, None]
        x = offsets/current
        fraction = (fixed % (1 << 18))/2**18
        step = fraction+scale*x*(1-x*(.5-x/3))
        index = (fixed >> 18)+np.floor(step).astype(np.int64)
        ds = current+offsets
        uncertain = np.abs(step-np.rint(step)) < 1e-5
        index[uncertain] = scaled_log(ds[uncertain], 40)
        refined += int(uncertain.sum())
        keys = index[ds <= HIGH] % len(bins)
        np.add.at(bins, keys, 1)
    assert bins.sum() == TOTAL
    frequencies = np.bincount(bins)
    hist = {m:int(c) for m, c in enumerate(frequencies) if m and c}
    print("Raw bins, refinements, seconds, histogram SHA256",
          len(bins), refined, process_time()-start, sha256(frequencies.astype("<u8").tobytes()).hexdigest())
    print("Raw histogram incl empty", frequencies.tolist())
    print("19-bit oracle with arbitrary removals", forecast(hist, LIVE, 12, RATE))


def resolution():
    """Exact small iid count-oracle comparison for every three-cell partition."""
    checked = tight = 0
    for sizes in combinations_with_replacement(range(1, 6), 3):
        for k in range(1, 5):
            p = .25
            terms = []
            for counts in product(*(range(m+1) for m in sizes)):
                weight = prod(comb(m, r)*p**r*(1-p)**(m-r) for m, r in zip(sizes, counts))
                terms.append(weight*max(success(m, r, k) for m, r in zip(sizes, counts)))
            cap = 1-(1-p)**sum(min(k, m) for m in sizes)
            gap = cap-fsum(terms)
            assert gap >= -1e-13
            assert (abs(gap) < 1e-13) == (sum(m > k for m in sizes) <= 1)
            checked += 1
            tight += abs(gap) < 1e-13
    print("Partitions, tight", checked, tight)
    for w in (12, 16, 18, 19):
        print("Bits, iid ceiling", w, -expm1(log1p(-RATE)*min(LIVE, 12 << w)))
    print("Necessary cells", ceil(log1p(-TARGET)/(12*log1p(-RATE))))
    physical_groups()


def toy(s, j, low):
    start = process_time()
    power = 1 << j
    small = [q for q in PRIMES if q <= 257 and (q-1) % (2*power) == 0]
    ds = [d for d in range(low+1, 2*low, 2) if all(pow(d << s, power, q) != q-1 for q in small)]
    cycles = np.floor(np.log2(ds)*(power//2)).astype(int)
    strata = (cycles-cycles[0])//2
    assert len(np.unique(strata)) == power//4
    preparation = process_time()-start
    start = process_time()
    extra = [q for q in PRIMES if q > 257 and (q-1) % (2*power) == 0]
    deeper = [all(pow(d << s, power, q) != q-1 for q in extra) for d in ds]
    elapsed = process_time()-start
    # Bit lengths and aligned integer significands are exact on the small sets.
    powers = [d**(power//2) for d in ds]
    assert np.array_equal(cycles, [n.bit_length()-1 for n in powers])
    width = powers[-1].bit_length()
    exact = [n << (width-n.bit_length()) for n in powers]
    return ds, strata, preparation, deeper, elapsed, exact


def archived():
    start = process_time()
    _, rows = base.screen.fixed()
    ds = np.array([row[0] for row in rows])
    raw = gzip.decompress((base.NORMAL/"fixed.u32le.gz").read_bytes())
    assert len(ds) == 105634 and np.all(ds[1:] > ds[:-1])
    assert sha256(raw).hexdigest() == "46f4924e9e5fee285ea1d3271beeb90daa3f54c77389e94bb90e1b0ddfbc1b70"
    marks = np.frombuffer(raw, dtype="<u4")
    assert len(marks) == len(ds)
    keep = (marks == 0) | (marks >= 1 << 9)
    live = ds[keep]
    strikes = marks[keep]
    strata = np.arange(len(live))//512
    preparation = process_time()-start
    start = process_time()
    deeper = (strikes == 0) | (strikes >= 1 << 17)
    elapsed = process_time()-start
    # Recheck the first-strike evidence, separately from building the ranking.
    for d, t in zip(ds[marks != 0], marks[marks != 0], strict=True):
        q = 1+(int(t) << 23)
        assert 1 < q < 1 << 44 and pow(int(d) << 53, 1 << 22, q) == q-1
    print("Archive input SHA256, exclusions", digest(ds), np.count_nonzero(marks))
    # A 48-bit prefix is enough to certify the order within every stratum.
    exact = [t % (1 << 48) for t in scaled_log(live, 21+48)]
    return (live, strata, preparation, deeper, elapsed, exact), strikes


def certify(ds, s, j):
    flags, times = [], []
    replay = 0
    for d in ds:
        start = process_time_ns()
        answer, _, second = label(d, s, 1 << j, features(d, s, 1 << j))
        times.append(process_time_ns()-start)
        flags.append(answer)
        replay += second
    print("Prime-label digest, CPU and positive replay s",
          digest(np.column_stack((ds, flags))), sum(times)/1e9, replay/1e9)
    return np.array(flags), np.array(times)/1e9


def both_ends(order, half):
    selected = np.zeros(sum(map(len, order)), dtype=bool)
    for indices, number in zip(order, half, strict=True):
        assert number > 0
        selected[indices[:number]] = True
        selected[indices[-number:]] = True
    return selected


def evaluate(s, j, prepared, strikes=None):
    ds, strata, preparation, deeper, deep_time, exact = prepared
    start = process_time()
    rng = np.random.default_rng(SEED+j)
    sizes = np.bincount(strata)
    groups = np.split(np.arange(len(ds)), np.cumsum(sizes)[:-1])
    half = sizes//20
    quota = 2*half
    common = preparation+process_time()-start
    start = process_time()
    u = np.modf(np.log2(ds)*(1 << (j-1)))[0]
    order = [group[np.argsort(u[group], kind="stable")] for group in groups]
    ranked = both_ends(order, half)
    feature_time = process_time()-start
    start = process_time()
    size = both_ends(groups, half)
    size_time = process_time()-start
    start = process_time()
    tie = rng.random(len(ds))
    tie_time = process_time()-start
    start = process_time()
    random = select(tie, groups, quota)
    random_time = tie_time+process_time()-start
    start = process_time()
    screened = select(np.where(deeper, tie, np.inf), groups, quota)
    deep_time += tie_time+process_time()-start
    assert ranked.sum() == random.sum() == size.sum() == quota.sum()
    assert screened.sum() <= quota.sum()
    for group in order:
        keys = [exact[i] for i in group]
        assert all(x < y for x, y in zip(keys, keys[1:]))
    print("s, j, live, deeper, strata, slots, size overlap, selected digest",
          s, j, len(ds), sum(deeper), len(groups), ranked.sum(), sum(size & ranked),
          digest(np.asarray(ds)[ranked]))
    if strikes is None:
        flags, work = certify(ds, s, j)
    else:
        flags = (strikes == 0).astype(int)
        work = np.zeros(len(ds))
    assert np.all(np.asarray(deeper)[flags == 1])
    positives = np.bincount(strata, weights=flags).astype(int)
    expected = positives*quota/sizes
    hits = np.bincount(strata, weights=ranked*flags).astype(int)
    lift = hits.sum()/expected.sum()
    null = rng.hypergeometric(positives, sizes-positives, quota, size=(REPS, len(groups))).sum(axis=1)
    pvalue = (1+np.count_nonzero(null >= hits.sum()))/(REPS+1)
    draws = rng.integers(0, len(groups), size=(REPS, len(groups)))
    bootstrap = hits[draws].sum(axis=1)/expected[draws].sum(axis=1)
    low, high = np.quantile(bootstrap, [.025, .975])
    print("Expected, lift, interval, permutation p and null interval",
          expected.sum(), lift, low, high, pvalue, np.quantile(null, [.025, .975]))
    print("Positive outcomes and common time", flags.sum(), common)
    for name, selection, cost in (("phase", ranked, feature_time), ("random", random, random_time),
                                  ("deeper", screened, deep_time), ("size", size, size_time)):
        found = flags[selection].sum()
        total = common+cost+work[selection].sum()
        print(name, "slots, hits, recall, missed, overhead, charged, per hit, discarded",
              selection.sum(), found, found/flags.sum(), flags.sum()-found, cost, total,
              total/found if found else None, work[~selection].sum())
    passed = low > 1 and pvalue < .025
    if strikes is not None:
        return passed and lift >= 1.02
    return (passed and lift >= 1.1 and hits.sum() >= flags[screened].sum()
            and hits.sum() > flags[size].sum())


if __name__ == "__main__":
    resolution()
    for shift, level, low in ((16, 4, 8192), (21, 5, 16384)):
        print("Primality gate", evaluate(shift, level, toy(shift, level, low)))
    print("Survival gate", evaluate(53, 22, *archived()))
