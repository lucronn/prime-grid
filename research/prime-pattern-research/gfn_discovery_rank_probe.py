"""Compare odds-limited selectors with uniform sampling and matched PrimeGrid reports."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import comb, exp, fsum, log, log2
from pathlib import Path
from time import process_time as clock

from flint import arb, ctx, fmpz_poly
import numpy as np

import gfn_discovery_history as archive
from gfn_discovery_history_gaps import priority
from structure import progression_primes


LOW, HIGH, SIGMA = 1_673_666, 1_777_756, 890
BUDGETS = ((1_562_424, F(".796222")), (1_578_221, F(".788260")))


def equivalent(n, t, odds):
    return n*odds*t/(n+(odds-1)*t)


def crossing(n, q, t):
    return F(q*(n-t), t*(n-q))


def shortfall(q):
    return F(SIGMA**2, (LOW-q)**2)


def guaranteed_loss(q, t, single, odds):
    """Uniform success minus the upper bound under capped swap odds."""
    slope = odds*(odds-1)*t*t/(HIGH+(odds-1)*t)**2
    deficit = q-equivalent(HIGH, t, odds)
    assert deficit >= 0 and 0 <= slope < 1
    assert single > 0
    sensitivity = max((deficit/HIGH+slope)/HIGH, slope/q)
    return deficit*single/HIGH-sensitivity*SIGMA/2


def prices():
    for q, mean in BUDGETS:
        single = 1-mean-shortfall(q)
        for t in (95*q//100, 9*q//10, q//2, 14, 13):
            scale = 1_000_000 if t > 14 else 1
            left = scale
            right = int(crossing(HIGH, q, t)*scale)
            while right-left > 1:
                mid = (left+right)//2
                if guaranteed_loss(q, t, single, F(mid, scale)) > 0:
                    left = mid
                else:
                    right = mid
            assert guaranteed_loss(q, t, single, F(left, scale)) > 0
            assert guaranteed_loss(q, t, single, F(right, scale)) <= 0
            if t == 9*q//10:
                assert F(left, scale) > F("1.8")
            print("Q, t, excluded odds, sharp fixed HIGH, LOW", q, t, left/scale,
                  float(crossing(HIGH, q, t)), float(crossing(LOW, q, t)))
            print("Deficit at 1.25", float(guaranteed_loss(q, t, single, F(5, 4))))


def first_quota(q, single, gamma):
    # R(HIGH) reaches q exactly at this fractional slot count.
    threshold = q*HIGH/(gamma*HIGH-q*(gamma-1))
    low, high = 0, int(threshold)
    while high-low > 1:
        mid = (low+high)//2
        if guaranteed_loss(q, mid, single, gamma) > 0:
            low = mid
        else:
            high = mid
    assert guaranteed_loss(q, low, single, gamma) > 0
    assert guaranteed_loss(q, high, single, gamma) <= 0
    return high


def public_odds():
    """Enclose the exact-set odds and the nearest random-supply quotas."""
    count, cutoff = 3_129_803, 13 << 56
    gamma = F("1.12916")
    delta = arb(256)*count/(cutoff-count-1)
    for q, mean in BUDGETS:
        density = arb(1) if q == 1_562_424 else arb(".99")
        baseline = arb("1.781072417990198")*79*density
        lower = baseline/333192839
        log_ratio = arb(".11846039550956")+arb(1)/(2*((1 << 55)-1))
        upper = baseline*log_ratio.exp()/332192807
        mass = count*upper
        error = (mass/(1-upper)+mass).exp()*((delta+mass*(delta.exp()-1)).exp()-1)
        bound = upper*(1-lower)/(lower*(1-upper))*(1+error)/(1-error)
        assert delta < arb("8.554e-10") and error < arb("4.218e-8")
        assert bound < arb(gamma.numerator)/gamma.denominator
        # The log of the singleton lower bound is concave at every N > 0.
        ends = [(1-error)*n*lower*(-n*upper/(1-upper)).exp() for n in (q, count)]
        tail = shortfall(q)
        single = min(ends)*(1-arb(tail.numerator)/tail.denominator)
        scale = 10**12
        units = int(float(single)*scale)
        assert units < single*scale < units+1 and single > arb(".29")
        print("Public odds, relative error, singleton endpoints, joint bound",
              bound.str(14), error.str(12), *(x.str(16) for x in ends), single.str(16))
        for label, b in (("mean cap", 1-mean-tail), ("common", F(".29")),
                         ("rounded down", F(units, scale))):
            jobs = first_quota(q, b, gamma)
            print(label, "singleton floor, first allowed quota, jobs saved, %, speedup",
                  float(b), jobs, q-jobs, 100*(q-jobs)/q, q/jobs)


def dependent_control():
    # One column with X,Y uniform mod 5. Three line strikes at X=0,
    # Y=0 and X+Y=0 share a triple point. A fourth is X+2Y=1.
    counts = Counter()
    for x in range(5):
        for y in range(5):
            survives = (x != 0, y != 0, (x+y)%5 != 0, (x+2*y)%5 != 1)
            for mask in range(16):
                winners = tuple(i for i, yes in enumerate(survives) if yes and mask >> i & 1)
                counts[winners] += 1
    assert all(sum(c for s, c in counts.items() if i in s) == 160 for i in range(4))
    singletons = [counts[i,] for i in range(4)]
    assert len(set(singletons)) > 1
    print("Equal marginal example, exact singleton weights", singletons)


def coverage(n, h, t):
    p = F(1)
    for j in range(h):
        p *= max(F(0), 1-t/(n-j))
    return 1-p


def enumerate_laws():
    trials = ties = 0
    for n in range(2, 10):
        for t in range(1, n):
            for odds in (F(1), F(5, 4), F(2), F(7)):
                weights = Counter()
                for mask in range(1 << n):
                    j = (mask & ((1 << t)-1)).bit_count()
                    weights[mask.bit_count(), j] += odds**j
                for h in range(n+1):
                    total = sum(weights[h, j] for j in range(h+1))
                    exact = 1-weights[h, 0]/total
                    bound = coverage(n, h, equivalent(n, t, odds))
                    assert exact <= bound
                    assert all(weights[h, j] == comb(t, j)*comb(n-t, h-j)*odds**j
                               for j in range(h+1))
                    if h == 1 or odds == 1:
                        assert exact == bound
                        ties += 1
                    trials += 1
    # Two positions per slate, two prime reports at a random opposite pair.
    # Selecting two adjacent positions always hits. Uniform draws hit only 5/6.
    pairs = (0b0101, 0b1010)
    adjacent = (0b0011, 0b0110, 0b1100, 0b1001)
    assert all((a & b).bit_count() == 1 for a in pairs for b in adjacent)
    assert F(2*2, 4) == 1 and coverage(4, 2, F(2)) == F(5, 6)
    print("Finite laws, required equalities, mean-only counterexample", trials, ties, "1 vs 5/6")


def group_key(b):
    s = (b & -b).bit_length()-1
    k, r = divmod(b >> s, 6)
    w = 1 << max(0, 10-s)
    assert s and r in (1, 5)
    return b//archive.BLOCK, s, r, k%w, k//(16*w)


def members(key):
    block, s, r, remainder, group = key
    w = 1 << max(0, 10-s)
    for j in range(16):
        k = (16*group+j)*w+remainder
        b = (6*k+r) << s
        if b//archive.BLOCK == block:
            assert group_key(b) == key
            yield b


def screen(bases, n, primes):
    """Fresh direct powers. Every intermediate fits in signed 64 bits."""
    live = np.ones(len(bases), dtype=bool)
    for q in primes:
        assert q < 1 << 29
        x = bases[live]
        for _ in range(n):
            np.multiply(x, x, out=x)
            np.remainder(x, q, out=x)
        live[live] = x != q-1
    return live


def phase_scores(bases, n):
    heights = np.log2(bases)*(1 << (n-1))
    ternary = heights/log2(3)
    binary = np.abs(heights-np.rint(heights))
    return binary, np.maximum(binary, np.abs(ternary-np.rint(ternary)))


def audit(indices, bases, n, radix_count):
    """Independently enclose the scores of an entire close set."""
    best = None
    for i in indices:
        x = arb(int(bases[i])).log()*(1 << (n-1))
        distances = []
        for r in (2, 3)[:radix_count]:
            z = x/arb(r).log()
            nearest = round(float(z))
            assert abs(z-nearest) < arb(".5")
            distances.append(abs(z-nearest))
        score = max(distances)
        if best is None or score > best[0]:
            best = score, i
        else:
            assert score < best[0]
    return best[1]


def shuffle(histogram, observed):
    """Exact integer counts under uniform within-group report shuffles."""
    poly = fmpz_poly([1])
    total = 1
    for (v, h), count in histogram.items():
        poly *= fmpz_poly([v-h, h])**count
        total *= v**count
    coeff = [int(c) for c in poly.coeffs()]
    assert sum(coeff) == total and 0 < observed < len(coeff)
    lower = sum(coeff[:observed+1])/total
    # Tilting each retained report by z changes coefficient j by z^(-j)
    # up to a common factor. Invert the upper tail on missed reports.
    logs = [(j, log(c)) for j, c in enumerate(coeff) if c]
    lo, hi = 0.0, 10.0
    for _ in range(45):
        z = (lo+hi)/2
        terms = [a-j*log(z) for j, a in logs]
        peak = max(terms)
        mass = [exp(a-peak) for a in terms]
        upper = fsum(x for x, (j, _) in zip(mass, logs, strict=True) if j >= observed)
        if upper > .025*fsum(mass):
            lo = z
        else:
            hi = z
    assert .01 < lo <= hi < 9.99
    return lower, hi


def reports(n):
    times = Counter()
    start = clock()
    low, high = archive.WINDOWS[n]
    raw = archive.reports(n, low, high)
    excluded = set(archive.exclusions(high//2).tolist())
    positive = {b for b in raw if b%3 and b//2 not in excluded}
    assert len(positive) == {16: 1903, 17: 630}[n]
    keys = sorted({group_key(b) for b in positive})
    groups = [[b for b in members(key) if b//2 not in excluded] for key in keys]
    bases = np.array([b for group in groups for b in group], dtype=np.int64)
    assert len(np.unique(bases)) == len(bases)
    assert bases.min() >= low and bases.max() < high
    idx = np.cumsum([0]+list(map(len, groups)))
    labels = np.isin(bases, list(positive))
    primes = progression_primes(2 << n, 1 << 29)
    common = [p for p in primes if p < 1 << 27]
    assert len(common) == {16: 120, 17: 60}[n]
    times["generation"] = clock()-start
    start = clock()
    live = screen(bases, n, common)
    assert labels.sum() == len(positive) and live[labels].all()
    times["screen27"] = clock()-start
    start = clock()
    phase = np.zeros((2, len(bases)))
    phase[:, live] = phase_scores(bases[live], n)
    tie = priority(bases, n)
    times["features"] = clock()-start
    start = clock()
    final = live.copy()
    final[live] = screen(bases[live], n, primes[len(common):])
    assert final[labels].all()
    times["screen29"] = clock()-start
    start = clock()
    hist, totals = Counter(), Counter()
    block_data = defaultdict(lambda: [0, 0])
    choices = []
    for key, left, right in zip(keys, idx[:-1], idx[1:], strict=True):
        rows = np.flatnonzero(live[left:right])+left
        v, h = len(rows), int(labels[rows].sum())
        assert 0 < h <= v
        block = block_data[key[0]]
        block[0] += h
        block[1] += h
        if v == 1:
            totals["unranked"] += 1
            continue
        hist[v, h] += 1
        block[1] -= h/v
        order = rows[np.argsort(tie[rows])]
        simple = order[-1]
        strikes = order[~final[order]]
        direct = strikes[-1] if len(strikes) else simple
        descending = order[::-1]
        binary, joint = [descending[np.argmax(scores[descending])] for scores in phase]
        choices.append((rows, binary, joint))
        totals["different"] += int(joint != binary)
        totals["deep removed"] += int(len(strikes) > 0)
        for role, i in (("priority", simple), ("binary", binary), ("joint", joint),
                        ("deeper", direct)):
            totals[role] += int(labels[i])
        block[0] -= int(labels[joint])
    times["selection"] = clock()-start
    start = clock()
    for rows, binary, joint in choices:
        for axes, chosen in ((1, binary), (2, joint)):
            assert audit(rows, bases, n, axes) == chosen
    times["phase audit"] = clock()-start
    start = clock()
    tail, upper = shuffle(hist, totals["joint"])
    blocks = np.array(list(block_data.values()))
    observed, expected = blocks.sum(axis=0)
    assert observed == len(positive)-totals["joint"]
    rng = np.random.default_rng(20261222900+n)
    sample = rng.integers(len(blocks), size=(4095, len(blocks)))
    obs, means = blocks[sample].sum(axis=1).T
    interval = np.quantile(obs/means, [.025, .975])
    times["analysis"] = clock()-start
    print("n, matched groups, initial/live/late survivors, ranked groups", n, len(keys),
          len(bases), live.sum(), final.sum(), sum(hist.values()))
    print("Reports, blocks, groups with multiple reports, totals", len(positive), len(blocks),
          sum(c for (_, h), c in hist.items() if h > 1), dict(totals))
    print("Hits, recall, null hits, lift, confidence interval, p, OR upper", observed,
          observed/len(positive), expected, observed/expected, interval, tail, upper)
    print("CPU", dict(times))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic checks")
    ctx.prec = 96
    snapshot = Path(archive.__file__).with_suffix(".tsv").read_bytes()
    assert sha256(snapshot).hexdigest() == archive.SNAPSHOT
    enumerate_laws()
    prices()
    dependent_control()
    public_odds()
    for level in (16, 17):
        reports(level)
