"""Count reusable quadratic maps and test finite-band survival on the 16xy grid."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import isqrt, prod
import sys
from time import process_time

from flint import fmpz
import gmpy2 as mp
import numpy as np

from gfn_shift_four import axis, first_strikes, primitive
from structure import primes_through, progression_primes


LOW, HIGH = 52_097_788_600, 56_583_591_575
QUOTA, STRESS = 1_562_267, 1_578_064
PANEL = 3_600_000
STRATA = 32 * 7


def large_sieve():
    """Round the weight of each primary prime down before including it."""
    maximum = 100_000
    scale = 10**9
    weights = [0] * (maximum + 1)
    bad_product = 1
    bad = 0
    for p in primes_through(maximum)[2:]:
        if bad_product <= (9 << 636):
            bad_product *= p
            bad += 1
        weight = scale * (p - 3) // (p + 3)
        weights[p] += 2 * weight
        if 3 * p <= maximum:
            weights[3 * p] += weight
    bad -= 1
    assert bad_product > (9 << 636)
    total = (3 - 3 * bad) * scale
    best = None
    for q, weight in enumerate(weights):
        total += weight
        if total <= 0 or not weight:
            continue
        numerator = 2 * scale * (HIGH - LOW + q*q)
        if best is None or numerator * best[1] < best[0] * total:
            best = numerator, total, q
    numerator, denominator, cutoff = best
    print("Bad count, cutoff, twice scaled weight, output bound",
          bad, cutoff, denominator, numerator // denominator)
    assert numerator // denominator < QUOTA


def image_check(p):
    """All ordered ratios up to independent scale of the two binary quadratics."""
    forms = [(1, b, c) for b in range(p) for c in range(p)]
    forms += [(0, 1, c) for c in range(p)] + [(0, 0, 1)]
    tables = [[(a*t*t + b*t + c) % p for t in range(p)] + [a] for a, b, c in forms]
    inverse = [0] + [pow(y, -1, p) for y in range(1, p)]
    counts = Counter()
    for left, right in combinations(tables, 2):
        if any(x == y == 0 for x, y in zip(left, right, strict=True)):
            continue
        for a, c in ((left, right), (right, left)):
            image = {x * inverse[y] % p for x, y in zip(a, c, strict=True) if y}
            counts[len(image)] += 1
    assert max(counts) == (p + 3) // 2
    print("Image check p, valid maps, maximum, attaining", p, counts.total(),
          max(counts), counts[max(counts)])


def odd_kernel(factors):
    return prod(p for p, e in Counter(factors).items() if p != 2 and e % 2)


def attach_kernels(values, left, right):
    """Use a single generating pair per distinct D in an ascending list."""
    x, xf = left
    y, yf = right
    raw = np.multiply.outer(np.asarray(x, dtype="<u8"), np.asarray(y, dtype="<u8")).ravel()
    assert (raw[0], raw[-1]) == (LOW, HIGH)
    order = raw.argsort().astype("<u4")
    pair = order[raw[order].searchsorted(values)]
    assert np.array_equal(raw[pair], values)
    del raw, order
    u = np.array([odd_kernel(row) for row in xf], dtype="<u8")
    v = np.array([odd_kernel(row) for row in yf], dtype="<u8")
    kernels = np.empty_like(values)
    for start in range(0, len(pair), 100_000):
        part = slice(start, start + 100_000)
        i, j = np.divmod(pair[part], len(v))
        common = np.gcd(u[i], v[j])
        kernels[part] = u[i] * v[j] // (common*common)
    assert kernels.min() > 1
    rng = np.random.default_rng(202612219138)
    for i in rng.choice(len(values), 1024, replace=False):
        direct = prod(int(p) for p, e in fmpz(int(values[i])).factor() if p != 2 and e % 2)
        assert kernels[i] == direct
    print("Ascending 32-bit row kernels SHA256", sha256(kernels).hexdigest())
    return kernels


def lock_selection(kernels):
    """Rank only with information at 32 bits, including the random tie draw."""
    order = kernels.argsort().astype("<u4")
    ordered = kernels[order]
    starts = np.flatnonzero(np.r_[True, ordered[1:] != ordered[:-1]])
    del ordered
    sizes = np.diff(starts, append=len(order)).astype("<u4")
    score = np.empty_like(order)
    score[order] = np.repeat(sizes, sizes)
    mass = np.bincount(score)
    crossing = int(np.searchsorted(mass[::-1].cumsum(), QUOTA))
    cutoff = len(mass) - 1 - crossing
    selected = score > cutoff
    needed = QUOTA - int(selected.sum())
    ties = np.flatnonzero(score == cutoff)
    rng = np.random.default_rng(202612219136)
    selected[rng.choice(ties, needed, replace=False)] = True
    assert selected.sum() == QUOTA
    print("Cutoff, ties taken, available, selected mask SHA256",
          cutoff, needed, len(ties), sha256(selected).hexdigest())
    return order, starts, selected


def audit_maximum(values, kernels, key):
    """Recover an entire class directly from its possible odd square roots."""
    candidates = []
    for a in range(7):
        lo = isqrt((LOW - 1) // (key << a)) + 1
        hi = isqrt(HIGH // (key << a))
        candidates.extend((key << a) * t*t for t in range(lo | 1, hi + 1, 2))
    proposed = np.asarray(sorted(candidates), dtype="<u8")
    positions = np.minimum(values.searchsorted(proposed), len(values) - 1)
    observed = proposed[values[positions] == proposed]
    assert np.array_equal(observed, values[kernels == key])
    return len(proposed), len(observed)


def check_key():
    """Independent replay of the observed extreme via roots, axes and literal powers."""
    largest = [0] * 247390
    for p in range(2, len(largest)):
        if not largest[p]:
            for n in range(p, len(largest), p):
                largest[n] = p

    def side(lo, hi):
        keys = [(largest[n], n) for n in range(lo, hi + 1)
                if n % 3 and n % 16 and largest[n] != n]
        return {n for _, n in sorted(keys)[:2400]}

    x, y = side(237377, 247389), side(219468, 228725)
    raw = set()
    for a in range(7):
        for t in range(1, isqrt(HIGH // (91 << a)) + 1, 2):
            d = (91 << a) * t*t
            if d >= LOW and any(d % i == 0 and d // i in y for i in x):
                raw.add(d)
    live = {d for d in raw if not mp.is_power(d // (d & -d))}
    print("Key 91 raw, primitive", len(raw), len(live))
    for lo, hi in ((0, 256), (256, 4096), (4096, 65536)):
        for k in range(max(1, lo), hi):
            q = 1 + (k << 24)
            if mp.is_prime(q):
                live = {d for d in live if mp.powmod(16*d, 1 << 23, q) != q - 1}
        print("Key 91 limit, live", hi, len(live))
        if hi == 256:
            assert len(live) == 233
    assert len(live) == 185 and sum(d <= 56032534376 for d in live) == 174
    print("Key 91 panel", sum(d <= 56032534376 for d in live))


def supply(name, values, kernels, order, starts, keep):
    sizes = np.add.reduceat(keep[order], starts, dtype="<i4")
    key = int(kernels[order[starts[sizes.argmax()]]])
    full, actual = audit_maximum(values[keep], kernels[keep], key)
    assert actual == sizes.max()
    hist = np.bincount(sizes)
    quotas = (QUOTA, STRESS, PANEL)
    minimal = []
    rows = maps = 0
    for size in range(len(hist) - 1, 0, -1):
        frequency = int(hist[size])
        for target in quotas:
            if rows < target <= rows + size * frequency:
                minimal.append(maps + (target - rows + size - 1) // size)
        rows += size * frequency
        maps += frequency
    assert rows == int(keep.sum()) and len(minimal) == len(quotas)
    print(name, "rows, classes, singletons, largest key, strip count, maximum, minimum maps",
          rows, maps, int(hist[1]), key, full, actual, minimal)
    print(name, "histogram SHA256", sha256(hist.astype("<u8")).hexdigest())


def compare(values, selected, through36, through40):
    ranks = np.arange(len(values), dtype="<u4")
    powers = np.array([(a & -a).bit_length() - 1 for a in range(128)], dtype="i1")
    valuation = powers[values % 128]
    assert valuation.min() >= 0 and valuation.max() <= 6
    groups = (7 * (32 * ranks // len(values)) + valuation).astype("u1")

    def count(mask):
        return np.bincount(groups[mask], minlength=STRATA)

    n = np.bincount(groups, minlength=STRATA)
    h = count(selected)
    n36, n40 = count(through36), count(through40)
    h36, h40 = count(selected & through36), count(selected & through40)
    assert np.all(n36 > 0)
    expected36 = (h * n36 / n).sum()
    expected40 = (h * n40 / n).sum()
    conditional = (h36 * n40 / n36).sum()
    gap = np.maximum(h - n36, 0).sum()
    print("32–36 selected, expected, lift", h36.sum(), expected36, h36.sum() / expected36)
    print("36–40 selected, expected, lift", h40.sum(), conditional, h40.sum() / conditional)
    print("32–40 selected, expected, lift, recall",
          h40.sum(), expected40, h40.sum() / expected40, h40.sum() / n40.sum())
    print("Deeper quota gap, available expected yield", gap, (np.minimum(h, n36)*n40/n36).sum())
    rng = np.random.default_rng(202612219137)
    shuffled = rng.hypergeometric(n40, n - n40, h, size=(4095, len(n))).sum(axis=1)
    print("First random, 95% range, upper p", shuffled[0], np.quantile(shuffled, [.025, .975]),
          (1 + np.count_nonzero(shuffled >= h40.sum())) / 4096)


def main():
    start = process_time()
    large_sieve()
    for p in (5, 7, 11, 13, 17):
        image_check(p)
    theory = process_time()
    left = axis(237377, 247389)
    right = axis(219468, 228725)
    eligible = primitive(left[0], right[0])
    primes = progression_primes(1 << 24, 1 << 40)
    generated = process_time()
    first, hits = first_strikes(eligible, primes, left[0], right[0], shift_four=True)
    assert sha256(first).hexdigest() == "e810eb999b91e5bcb52b02436befc45a897cd4444e78cc50f3482eeee2a475ff"
    kept = (first == 0) | (first >= 256)
    values = eligible[kept]
    first = first[kept]
    del eligible, kept
    assert sha256(values).hexdigest() == "ab1a16a764aa9d99767dcaa54fbc45f2ddd8825314107388c9d3e8096373da03"
    print("Primes through 32, 36 and 40, total pair strikes",
          [sum(q < (1 << bits) for q in primes) for bits in (32, 36, 40)], hits)
    screened = process_time()
    kernels = attach_kernels(values, left, right)
    featured = process_time()
    order, starts, selected = lock_selection(kernels)
    ranked = process_time()
    through36 = (first == 0) | (first >= 4096)
    through40 = first == 0
    live = values[through40]
    assert sha256(live).hexdigest() == "fef89666b4304b2f64ffee7a57272a42be50e28c234b13f2d4fd8a3d8d7b2740"
    print("Through 36, through 40, panel endpoint", through36.sum(), len(live), live[PANEL - 1])
    compare(values, selected, through36, through40)
    del through36, selected
    supply("32", values, kernels, order, starts, np.ones(len(values), dtype=bool))
    supply("40", values, kernels, order, starts, through40)
    through40 &= values <= live[PANEL - 1]
    supply("Panel", values, kernels, order, starts, through40)
    times = [start, theory, generated, screened, featured, ranked, process_time()]
    print("Python CPU seconds, theory, generate, screen excluding children, features, rank, checks",
          np.diff(times).round(5))


if __name__ == "__main__":
    if sys.argv[1:] == ["--check-key"]:
        check_key()
    else:
        assert len(sys.argv) == 1
        main()
