"""Price a capped extension without assuming a higher prime rate at the new cut."""

from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb
from random import Random
from time import process_time

from flint import ctx, fmpz
from gmpy2 import jacobi
import numpy as np

import gfn_discovery_prefix42 as prefix
from gfn_discovery_compact42 import SHALLOW, WINDOWS, allowance, blocks, charges, retain_prefixes
from gfn_discovery_parity_grid import SIZE, VARIABLE
from gfn_discovery_parity_inventory import STEP


K0 = SHALLOW << 22
K1 = WINDOWS << 22
PROPOSALS = 1 << 18
JOBS = 1_618_165
REDUCTION = 20_000
CAP = JOBS-REDUCTION


def proposals(seed=202612220822):
    rng = Random(seed)
    kept = 0
    samples = []
    for _ in range(PROPOSALS):
        k = rng.randrange(K0, K1)
        if rng.randrange(k) >= K0:
            continue
        kept += 1
        if fmpz(1+STEP*k).is_prime():
            samples.append(k)
    print("Thinned, certified, distinct", kept, len(samples), len(set(samples)))
    return samples


def compatible_counts(columns, rows, samples):
    moduli = [1+STEP*k for k in samples]
    assert 0 < len(samples) < 65536

    def signs(x):
        return sum(1 << i for i, q in enumerate(moduli) if jacobi(x, q) < 0)

    atoms = [signs(x) for x in VARIABLE]
    multipliers = {d: signs(d) for d in {r.d for r in rows}}
    parity = sum((k & 1) << i for i, k in enumerate(samples))
    left = [atoms[a] ^ atoms[b] ^ atoms[c] for _, (a, b, c) in columns]
    counts = np.zeros((SIZE, SIZE), dtype="<u2")
    for i, row in enumerate(rows):
        a, b = row.pair
        right = atoms[a] ^ atoms[b] ^ multipliers[row.d] ^ parity
        mask = np.frombuffer(row.unique.to_bytes((SIZE+7)//8, "little"), dtype=np.uint8)
        indices = np.flatnonzero(np.unpackbits(mask, bitorder="little", count=SIZE))
        counts[i, indices] = [len(samples)-(left[j] ^ right).bit_count() for j in indices.tolist()]
    return counts


def minimum(columns, rows):
    start = process_time()
    samples = proposals()
    digest = sha256(np.array(samples, dtype="<u8")).hexdigest()
    assert digest == "c655830a2e202252859ac14ede6a2a76670c6da5bdb69a80a9280fce8947104e"
    counts = compatible_counts(columns, rows, samples)
    live = counts[counts > 0]
    assert len(live) == 5_801_814
    digest = sha256(live).hexdigest()
    assert digest == "0856b9d3ab2a74b3328464abe1cc7e96ea12ac23319848fbe159587d7610e558"
    hits = int(live.min())
    index = int(np.flatnonzero(counts == hits)[0])
    i, j = divmod(index, SIZE)
    base = rows[i].key*columns[j][0]
    assert hits == sum(jacobi(base, 1+STEP*k) == (-1)**(k & 1) for k in samples)
    print("Minimum, ID, maximum, total, CPU seconds", hits, index, live.max(),
          live.sum(), process_time()-start, flush=True)
    return hits


def excess_risk(hits):
    def exponent(lower):
        return hits*(D(hits)/lower).ln()-hits+lower

    lower = hits-1
    while lower > 0 and exponent(lower) < 27:
        lower -= 1
    assert lower > 0 and exponent(lower) >= 27 > exponent(lower+1)
    mass = D((K1-K0)*lower)/(K0*PROPOSALS)
    probability = 1-(-mass).exp()
    mean = CAP*probability
    assert mean > REDUCTION
    # Use a common relaxed pair bound for either model of multiplier shifts.
    assert D(3)/(K0-1) < D(1 << 18)/K0
    covariance = D(25_642_389 << 18)/K0
    overflow = (mean+covariance)/(4*(mean-REDUCTION))
    risk = overflow/CAP+(-D(27)).exp()
    print("Count floor, mass, probability, expected removals floor",
          lower, mass, probability, mean)
    print("Added pair variance, expected omissions cap, debit", covariance, overflow, risk)
    return risk


def capped_prefixes(jobs, discard, checkpoints, cap, rng):
    """On overflow omit a uniform subset of live jobs, preserving original order."""
    live = np.flatnonzero(~discard)
    if len(live) > cap:
        omit = rng.sample(range(len(live)), len(live)-cap)
        discard = discard.copy()
        discard[live[omit]] = True
    return retain_prefixes(jobs, discard, checkpoints)


def controls():
    rng = Random(20261222)
    tested = 0
    for n in range(2, 11):
        jobs = np.arange(n)
        for count in range(1, n+1):
            for cap in range(1, n+1):
                discarded = jobs >= count
                selected, ends = capped_prefixes(jobs, discarded, jobs+1, cap, rng)
                assert len(selected) == min(count, cap)
                assert np.all(selected < count) and np.all(np.diff(selected) > 0)
                assert np.array_equal(selected.searchsorted(jobs+1), ends)
                missed = [0]*count
                for omitted in combinations(range(count), max(0, count-cap)):
                    for i in omitted:
                        missed[i] += 1
                expected = Fraction(max(0, count-cap), count)
                assert all(Fraction(m, comb(count, min(count, cap))) == expected for m in missed)
                tested += 1
        # Exercise the positive-part inequality on both sides of its vertex.
        for t in range(1, n):
            for x in range(2*n+1):
                assert 4*(n-t)*max(t-x, 0) <= (n-x)**2
    print("Small uniform subsets checked", tested)


def price(keys, risk):
    density = D(1)
    target, _ = blocks.delivery(prefix.CASES[density][0], density, WINDOWS)
    schedules = prefix.quotas()
    certified = sorted({j for n, _, _ in schedules.values() for _, j in prefix.limits(n)})

    def shallow(n):
        score, grants = blocks.delivery(n, density, SHALLOW)
        cutoffs = [(size, next(j for j in certified if j >= rank))
                   for size, rank in prefix.limits(n)]
        assert cutoffs[-1][1] == 3_591_155
        work = tuple(blocks.amount(total, n) for total in blocks.ceilings(keys, cutoffs))
        costs = prefix.costs(density, SHALLOW, n, grants, score, work, True)
        print("Original jobs, grants, score, nominal and stressed", n, grants,
              round(score, 15), *(round(y, 9) for y in costs[:2]))
        return score, grants, costs[:2]

    reference = blocks.PRIMARY_JOBS
    while blocks.delivery(reference, density, SHALLOW)[0] < target:
        reference += 1
    assert blocks.delivery(reference-1, density, SHALLOW)[0] < target
    _, _, baseline = shallow(reference)
    score, grants, old = shallow(JOBS)
    delivered = score-risk
    print("Target, net score, margin", target, delivered, delivered-target)
    # Keeping the physical d translations requires a bound on the union
    # of exceptional gates, as the witnessing pair can change with q.
    fixed_error = D(comb(61, 2) << 18)/K0 + D(1)/(K0-1)
    fixed_score = delivered + D(3)/(K0-1) - fixed_error
    available = D(K0-1)/(K1-1)
    assert available > blocks.depth.GRID.PROBABILITY*blocks.depth.depth(SHALLOW)
    print("Survival floor, fixed-shift replacement debit and score", available,
          fixed_error, fixed_score)
    credit = REDUCTION*allowance(JOBS, grants)
    for control, full, extra in zip(baseline, old, charges(SHALLOW, WINDOWS), strict=True):
        new = full+extra-credit
        print("Compacted, saved, percent, speedup", round(new, 9), round(control-new, 9),
              round(100*(1-new/control), 7), round(control/new, 9))
        assert new < control
    assert delivered >= fixed_score >= target


def main():
    if not __debug__:
        raise RuntimeError("Enable sign, coverage and risk checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        controls()
        columns, rows, _, keys = prefix.inventory()
        assert blocks.parity.replacement({row.d for row in rows}, SHALLOW) == D(3)/(K0-1)
        risk = excess_risk(minimum(columns, rows))
        price(keys, risk)


if __name__ == "__main__":
    main()
