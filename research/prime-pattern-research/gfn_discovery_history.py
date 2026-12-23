"""Compare PrimeGrid reports against complete base counts in two historical windows."""

from collections import Counter
from hashlib import sha256
from math import comb, exp, expm1, isqrt, lgamma, log, log1p, log2
from pathlib import Path
from time import process_time as clock

from flint import arb, arb_poly, ctx
import numpy as np

from structure import primes_through


WINDOWS = {16: (1 << 28, 9 << 26), 17: (1 << 26, 1 << 28)}
BLOCK = 1 << 22
CHUNK = 16*BLOCK
DEPTHS = (24, 27)
EULER = 1.781072417990198
SNAPSHOT = "17b47cad98fbbb23c758f7d5c61ef3583558c18d786164cd6fd91ca1139b696c"
STRATA = "03e5da374cc57c2858498533e2064735a2ec31aecbdd534237677aa89a7ad771"
RANKS = "54d82e6703ada280469c8482ea9f103a61bd2989eed1ab86cb8fdf2304725a0e"


def reports(level, low, high):
    values = []
    for line in Path(__file__).with_suffix(".tsv").read_text().splitlines():
        if not line.startswith("#"):
            n, base, mark = line.split()
            assert mark in ("-", "*", "!")
            if int(n) == level:
                values.append(int(base))
    assert values == sorted(set(values)) and all(low <= b < high and b%2 == 0 for b in values)
    digest = sha256("".join(f"{b}\n" for b in values).encode()).hexdigest()
    print("History", level, len(values), digest)
    return values


def progression(level, depth=max(DEPTHS)):
    """List the B/2 residues excluded at each odd progression prime."""
    if not 1 <= depth <= 31:
        raise ValueError("root products require at most 31-bit primes")
    small = primes_through(isqrt(1 << depth))
    length = 1 << level
    for q in range(1+2*length, 1 << depth, 2*length):
        if any(q%p == 0 for p in small if p*p <= q):
            continue
        a = 2
        while pow(a, q//2, q) != q-1:
            a += 1
        root = pow(a, q//(2*length), q)
        assert pow(root, length, q) == q-1
        values = np.empty(length, dtype=np.int64)
        values[0] = root*((q+1)//2)%q
        step = root*root%q
        for i in range(level):
            size = 1 << i
            values[size:2*size] = values[:size]*step%q
            step = step*step%q
        assert step == 1 and values.min() > 0 and values.max() < q
        yield q, values.astype(np.int32)


def exclusions(end):
    """Even bases with odd part one or an odd perfect power, stored as B/2."""
    odd = {1}
    for a in range(3, isqrt(end-1)+1, 2):
        power = a*a
        while power < end:
            odd.add(power)
            power *= a
    result = []
    for part in odd:
        while part < end:
            result.append(part)
            part *= 2
    return np.array(sorted(result), dtype=np.int32)


def candidates(first, end, excluded):
    """Indices are B/2 minus first. Code 2 marks one or more balanced products."""
    items = np.ones(end-first, dtype=np.uint8)
    for u in range(isqrt(first//2), isqrt(end-1)+1):
        v = max(u+1, (first+u-1)//u)
        last = min(2*u-1, (end-1)//u)
        if v <= last:
            items[u*v-first:u*last-first+1:u] = 2
    items[-first%3::3] = 0
    items[excluded[(excluded >= first) & (excluded < end)]-first] = 0
    return items


def strike(items, first, primes):
    for q, roots in primes:
        indices = (roots-first%q)%q
        for offset in range(0, len(items), q):
            if len(items)-offset < q:
                indices = indices[indices < len(items)-offset]
            items[indices+offset] = 0


def stratum(b):
    return b//BLOCK, min(5, (b & -b).bit_length()-1)


def census(level, low, high, raw, digest, rank_digest):
    start = clock()
    excluded = exclusions(high//2)
    excluded_set = set(excluded.tolist())
    eligible = [b for b in raw if b%3 and b//2 not in excluded_set]
    primes = list(progression(level))
    prepared = clock()-start
    start = clock()
    for q, _ in primes:
        assert all(pow(b, 1 << level, q) != q-1 for b in raw)
    proof_check = clock()-start
    print("Eligible reports, primes at depths", len(eligible),
          *(sum(q < 1 << d for q, _ in primes) for d in DEPTHS))
    counts = {}
    ranks = {b: [] for b in range(low//BLOCK, high//BLOCK)}
    hits = Counter(map(stratum, eligible))
    balanced = Counter()
    charges = Counter()
    for begin in range(low, high, CHUNK):
        first = begin//2
        end = (begin+CHUNK)//2
        assert 2*end <= high
        start = clock()
        items = candidates(first, end, excluded)
        charges["products and exclusions"] += clock()-start
        observed = [b for b in eligible if begin <= b < 2*end]
        balanced.update(stratum(b) for b in observed if items[b//2-first] == 2)
        prior = 0
        for depth in DEPTHS:
            start = clock()
            strike(items, first, ((q, r) for q, r in primes if prior <= q < 1 << depth))
            charges[f"screen {depth}"] += clock()-start
            prior = 1 << depth
            assert all(items[b//2-first] for b in observed)
            start = clock()
            for block in range(begin//BLOCK, (2*end)//BLOCK):
                offset = block*(BLOCK//2)-first
                for v in range(1, 6):
                    pos, step = (1 << (v-1), 1 << v) if v < 5 else (0, 16)
                    rows = items[offset+pos:offset+BLOCK//2:step]
                    size = int(np.count_nonzero(rows))
                    chosen = int(np.count_nonzero(rows == 2))
                    counts[block, v, depth] = size, chosen
            charges["strata"] += clock()-start
        start = clock()
        for b in observed:
            block = b//BLOCK
            offset = block*(BLOCK//2)-first
            rank = int(np.count_nonzero(items[offset:b//2-first]))
            ranks[block].append(rank)
            rank_digest.update(f"rank {level} {b} {rank}\n".encode())
        charges["historical ranks"] += clock()-start
        del rows, items
    for (block, v, d), (total, selected) in sorted(counts.items()):
        assert 0 < selected < total
        digest.update(f"{level} {block} {v} {d} {total} {selected}\n".encode())
    print("CPU prepare, raw checks, phases", round(prepared, 4), round(proof_check, 4),
          {key: round(t, 4) for key, t in charges.items()})
    return counts, hits, balanced, ranks


def shuffle(trials, observed):
    """Exact hypergeometric law per stratum. Enclose its convolution with Arb."""
    laws = []
    mean = 0
    for size, quota, hits in trials:
        mean += hits*quota/size
        total = comb(size, hits)
        weights = [comb(quota, k)*comb(size-quota, hits-k) for k in range(hits+1)]
        assert sum(weights) == total
        laws.append(arb_poly([arb(w)/total for w in weights]))
    while len(laws) > 1:
        merged = [laws[i]*laws[i+1] for i in range(0, len(laws)-1, 2)]
        if len(laws)%2:
            merged.append(laws[-1])
        laws = merged
    values = laws[0].coeffs()
    assert sum(values).contains(1)
    tail = sum(values[observed:], arb(0))
    assert tail.rad() < 1e-15
    return mean, float(tail)


def exposure(count, level, block, depth):
    """Conservative log2 N bounds for a half-open block of even bases."""
    return tuple(EULER*depth*count/((1 << level)*log2(BLOCK*i)) for i in (block+1, block))


def poisson_limits(hits):
    """Garwood 95% mean interval for the independent Poisson illustration."""
    bounds = []
    for cutoff, target in ((hits-1, .975), (hits, .025)):
        lo, hi = 0, 2*hits
        for _ in range(48):
            mu = (lo+hi)/2
            term = exp(cutoff*log(mu)-mu-lgamma(cutoff+1))
            cdf = term
            for i in range(cutoff, 0, -1):
                term *= i/mu
                cdf += term
            if cdf > target:
                lo = mu
            else:
                hi = mu
        bounds.append((lo+hi)/2)
    return bounds


def analyze(level, depth, counts, hits, balanced):
    rows = {key[:2]: pair for key, pair in counts.items() if key[2] == depth}
    blocks = sorted({b for b, v in rows})
    population, quota = map(sum, zip(*rows.values(), strict=True))
    total, found = sum(hits.values()), sum(balanced.values())
    trials = [(m, q, hits[key]) for key, (m, q) in rows.items()]
    expected, p = shuffle(trials, found)
    deeper = 0
    idle = 0
    pairs = []
    for b in blocks:
        observed, mean = 0, 0
        for v in range(1, 6):
            size, chosen = rows[b, v]
            live = counts[b, v, 27][0]
            observed += balanced[b, v]
            mean += hits[b, v]*chosen/size
            deeper += hits[b, v]*min(live, chosen)/live
            idle += max(chosen-live, 0)
        pairs.append((observed, mean))
    seed = (20261222100 if depth == 24 else 20261222200)+level
    rng = np.random.default_rng(seed)
    draws = rng.integers(0, len(blocks), size=(8191, len(blocks)))
    observed, mean = np.asarray(pairs).T
    lifts = observed[draws].sum(axis=1)/mean[draws].sum(axis=1)
    lower, upper = np.quantile(lifts, [.025, .975])
    passed = found >= 1.05*expected and p < .0125 and lower > 1 and found >= deeper
    print("Depth, population, quota, hits, kept, missed, recall, occupied blocks",
          depth, population, quota, total, found, total-found, found/total,
          np.count_nonzero(observed), len(blocks))
    print("Expected, lift, p, interval, direct, idle, gate", expected, found/expected,
          p, lower, upper, deeper, idle, passed)
    share = expected/total
    reporting = (found/(total-found))/(share/(1-share))
    print("Aggregate reporting odds relative to expected composition", reporting)
    for threshold in (4, 5):
        trials = []
        high = 0
        for b in blocks:
            first = 1 if threshold == 4 else 4
            size = sum(rows[b, v][0] for v in range(first, 6))
            q = sum(rows[b, v][0] for v in range(threshold, 6))
            h = sum(hits[b, v] for v in range(first, 6))
            high += sum(hits[b, v] for v in range(threshold, 6))
            trials.append((size, q, h))
        print("Valuation, reports, expected and upper tail", threshold, high,
              *shuffle(trials, high))
    summaries = {}
    for first_v in (1, 4):
        keys = [key for key in rows if key[1] >= first_v]
        for j, labels in enumerate((hits, balanced)):
            weights = [exposure(rows[key][j], level, key[0], depth) for key in keys]
            lo, hi = map(sum, zip(*weights, strict=True))
            population = sum(rows[key][j] for key in keys)
            observed = sum(labels[key] for key in keys)
            name = ("Product" if j else "All") + (" at v>=4" if first_v == 4 else "")
            summaries[depth, name] = population, observed, lo, hi
    return summaries


def calibration(label, summary):
    for (depth, subset), (size, h, lo, hi) in summary.items():
        left, right = poisson_limits(h)
        print(label, depth, subset, "rows, hits, mean, rho, 95% Poisson envelope",
              size, h, lo, hi, h/hi, h/lo, left/hi, right/lo)


def paired_draws(rng, groups, jobs, hits, reps):
    """Sample uniform positions without replacement by rejecting duplicate rows."""
    if hits <= 1:
        return np.zeros(reps, dtype=np.int64)
    size = jobs*groups
    positions = rng.integers(size, size=(reps, hits))
    while True:
        positions.sort(axis=1)
        repeats = np.any(np.diff(positions, axis=1) == 0, axis=1)
        if not repeats.any():
            break
        positions[repeats] = rng.integers(size, size=(int(repeats.sum()), hits))
    consecutive = positions//jobs
    spread = np.sort(positions%groups, axis=1)
    return (np.count_nonzero(np.diff(spread, axis=1), axis=1)
            - np.count_nonzero(np.diff(consecutive, axis=1), axis=1))


def campaigns(level, counts, ranks):
    rng = np.random.default_rng(20261222500+level)
    reps = 8191
    null = np.zeros(reps, dtype=np.int64)
    predicted = np.zeros(3)
    expected = 0
    dropped = slots = contiguous = spread = 0
    pairs = []
    for block, positions in ranks.items():
        size = sum(counts[block, v, 27][0] for v in range(1, 6))
        assert positions == sorted(set(positions)) and all(0 <= r < size for r in positions)
        rates = [EULER*27/((1 << level)*log2(BLOCK*(block+x))) for x in (1, .5, 0)]
        m = int(size*rates[1]/log(2)+.5)
        assert 1 < m < size
        jobs = size//m
        slots += jobs*m
        used = [r for r in positions if r < jobs*m]
        dropped += len(positions)-len(used)
        near = len({r//jobs for r in used})
        far = len({r%m for r in used})
        contiguous += near
        spread += far
        pairs.append((m, far-near))
        predicted += [-m*expm1(jobs*log1p(-p)) for p in rates]
        expected += m*(1-comb(jobs*(m-1), len(used))/comb(jobs*m, len(used)))
        null += paired_draws(rng, m, jobs, len(used), reps)
    sizes, gaps = np.asarray(pairs).T
    total = sizes.sum()
    delta = spread-contiguous
    p = (1+np.count_nonzero(null >= delta))/(reps+1)
    draws = rng.integers(len(pairs), size=(reps, len(pairs)))
    diff = gaps[draws].sum(axis=1)/sizes[draws].sum(axis=1)
    lower, upper = np.quantile(diff, [.025, .975])
    print("Groups, slots, reports dropped, consecutive, spread, conditional mean",
          total, slots, dropped, contiguous, spread, expected)
    print("Fractions, prediction range with midpoint", contiguous/total, spread/total,
          expected/total, *list(predicted/total))
    print("Difference, shuffle p, interval, gate", delta/total, p, lower, upper,
          delta >= .02*total and p < .025 and lower > 0)


def main():
    ctx.prec = 112
    ctx.threads = 1
    assert sha256(Path(__file__).with_suffix(".tsv").read_bytes()).hexdigest() == SNAPSHOT
    digest = sha256()
    rank_digest = sha256()
    pooled = {}
    for level, (low, high) in WINDOWS.items():
        raw = reports(level, low, high)
        counts, hits, balanced, ranks = census(level, low, high, raw, digest, rank_digest)
        start = clock()
        for depth in DEPTHS:
            summary = analyze(level, depth, counts, hits, balanced)
            calibration(level, summary)
            for key, values in summary.items():
                prior = pooled.get(key, (0, 0, 0, 0))
                pooled[key] = tuple(x+y for x, y in zip(prior, values, strict=True))
        print("Analysis CPU", round(clock()-start, 4))
        start = clock()
        campaigns(level, counts, ranks)
        print("Grouping CPU", round(clock()-start, 4))
    calibration("Pooled", pooled)
    assert digest.hexdigest() == STRATA and rank_digest.hexdigest() == RANKS
    print("All strata", digest.hexdigest())
    print("Report ranks", rank_digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable history, screening and arithmetic checks")
    main()
