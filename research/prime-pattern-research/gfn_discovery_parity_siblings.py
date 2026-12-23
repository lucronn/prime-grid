"""Test previous losses in each five-set against held-out 41-bit removals."""

from collections import defaultdict
from hashlib import sha256
from math import comb, expm1, fsum, log1p
from time import monotonic

from flint import fmpz
import numpy as np

from gfn_discovery_parity_grid import N, SIZE, VARIABLE, axis, family_ranks, screen, select, unpack
from gfn_discovery_parity_inventory import STEP, direct, inventory, positions, raw_hits
from structure import progression_primes


SELECTION = "cef945fc4f79ae395fbbdc09c7f608f8ef8788cbf3ff1f04f51930f3df48fc90"
REVERSE_MASK = "5aa862b91cd4094777e7e5045c2d40f5b3b4e14353377d2a0633a883ea1b32f5"


def digest(mask):
    return sha256(np.packbits(mask, axis=1, bitorder="little")).hexdigest()


def rank(columns, rows, initial, live):
    """Score using only outcomes already available at 40 bits."""
    start = monotonic()
    families = np.zeros(live.shape, dtype=np.uint32)
    before = np.zeros(comb(len(VARIABLE), 5), dtype=np.uint8)
    after = np.zeros_like(before)
    groups = defaultdict(list)
    for i, mask, ranks in family_ranks(columns, rows, unpack(initial)):
        # Distinct triples combined with the same disjoint pair give distinct sets.
        before[ranks] += 1
        surviving = ranks[live[i, mask]]
        after[surviving] += 1
        families[i, live[i]] = surviving
        groups[rows[i].d].append(i)
    assert before.sum() == 4_701_323 and after.sum() == 3_785_596
    hist = np.bincount(after)
    second = sum(int(n)*b*b for b, n in enumerate(hist))
    assert (second, len(hist)-1, int(hist[1:].sum())) == (28_105_598, 27, 821_923)
    ordered_pairs = second - int(after.sum())

    high = np.zeros_like(live)
    for indices in groups.values():
        row, col = np.nonzero(live[indices])
        row = np.asarray(indices)[row]
        family = families[row, col]
        a = before[family]
        b = after[family]
        assert np.all((b >= 1) & (b <= a))
        score = np.full(a.shape, 915_727 / 4_701_323)
        np.divide(a-b, a-1, out=score, where=a > 1)
        tie = ((row*SIZE+col)*2654435761 + 20261221) % (1 << 32)
        chosen = np.lexsort((tie, -score))[:len(row)//10]
        high[row[chosen], col[chosen]] = True
    assert not np.any(high & ~live) and len(groups) == 61
    print("Rank time, selected, selection SHA256", round(monotonic()-start, 6),
          int(high.sum()), digest(high))
    assert high.sum() == 378_534 and digest(high) == SELECTION
    return families, groups, high, ordered_pairs


def holdout(columns, rows, initial, live, families):
    primes = [q for q in progression_primes(STEP, 1 << 41) if q > 1 << 40]
    assert primes == [q for q in range((1 << 40)+1, 1 << 41, STEP) if fmpz(q).is_prime()]
    raw = raw_hits(columns, rows, primes, band41=True)
    original = live.ravel()
    removed = np.zeros_like(original)
    family = families.ravel()
    offset = strikes = shared = 0
    sample = {0, len(primes)//2, len(primes)-1}
    for index, q in enumerate(primes):
        n = int(raw[offset])
        hits = raw[offset+1:offset+1+n]
        offset += 1+n
        assert len(hits) == n
        if n:
            assert hits[-1] < SIZE**2 and np.all(hits[1:] > hits[:-1])
        if index in sample:
            assert hits.tolist() == direct(columns, rows, q)
        # Preserve every strike on the original 40-bit cohort for shared divisors.
        current = hits[original[hits]]
        strikes += len(current)
        removed[current] = True
        seen = defaultdict(list)
        for cell in current.tolist():
            siblings = seen[family[cell]]
            d = rows[cell//SIZE].d
            for e in siblings:
                assert d != e and pow(d, N, q) == pow(e, N, q)
                shared += 1
            siblings.append(d)
    assert offset == len(raw)
    removed = removed.reshape(live.shape)
    remaining = live & ~removed
    counts = np.bincount(families[removed])
    pairs = int(counts @ (counts-1))//2
    print("Primes, raw matches, live strikes, removed, remaining, SHA256",
          len(primes), len(raw)-len(primes), strikes, int(removed.sum()),
          int(remaining.sum()), digest(remaining))
    print("Pairs removed, pairs with common divisor", pairs, shared)
    assert digest(remaining) == REVERSE_MASK
    assert (len(primes), strikes, pairs, shared) == (18_717, 94_328, 7_309, 2)
    for base, d, i, j in positions(columns, rows, initial):
        hit = any(pow(base, N, q) == q-1 for q in primes)
        assert remaining[i, j] == (live[i, j] and not hit)
        print("Timing d, live before and after", d, bool(live[i, j]), bool(remaining[i, j]))
    return primes, removed


def null_bound(primes, multipliers):
    """Bound within-family covariance using actual multiplier collisions."""
    collisions = defaultdict(float)
    hazards = []
    for q in primes:
        h = 1/(2*(q//STEP))
        hazards.append(h)
        previous = defaultdict(list)
        for d in multipliers:
            equal = previous[pow(d, N, q)]
            for e in equal:
                collisions[e, d] += h
            equal.append(d)
    p = -expm1(fsum(log1p(-h) for h in hazards))
    bound = fsum(h*h for h in hazards) + max(collisions.values(), default=0)
    print("Removal probability, colliding multiplier pairs, covariance bound",
          p, len(collisions), bound)
    return p, bound


def compare(groups, live, high, ordered_pairs, primes, removed):
    matched = weight_squared = 0.0
    rng = np.random.Generator(np.random.PCG64(20261221543))
    shuffled = np.zeros(1000, dtype=np.int64)
    for d in sorted(groups):
        indices = groups[d]
        n = int(live[indices].sum())
        size = int(high[indices].sum())
        losses = int(removed[indices].sum())
        assert size == n//10
        matched += (size/n)*losses
        weight_squared += size*(1-size/n)
        shuffled += rng.hypergeometric(losses, n-losses, size, len(shuffled))
    total = int(removed.sum())
    observed = int((removed & high).sum())
    uniform = total*int(high.sum())/int(live.sum())
    delta = observed-matched
    p, bound = null_bound(primes, sorted(groups))
    variance = p*(1-p)*weight_squared+bound*ordered_pairs
    tail = variance/(variance+delta**2) if delta > 0 else 1
    print("Observed, uniform, matched, excess, relative gain %", observed, uniform, matched,
          delta, 100*delta/matched)
    print("Missed, recall %, shuffled mean, std, draws at least observed",
          total-observed, 100*observed/total, shuffled.mean(), shuffled.std(ddof=1),
          int((shuffled >= observed).sum()))
    print("Variance cap, Cantelli upper, advance", variance, tail,
          observed >= 1.10*matched and tail <= .01)


def main():
    columns = axis()
    rows = select(columns)
    initial = screen(columns, rows)
    live = unpack(inventory(columns, rows, initial))
    families, groups, high, ordered_pairs = rank(columns, rows, initial, live)
    primes, removed = holdout(columns, rows, initial, live, families)
    compare(groups, live, high, ordered_pairs, primes, removed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all assertions")
    main()
