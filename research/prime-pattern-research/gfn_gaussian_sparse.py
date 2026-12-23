"""Uniform rank and price bounds with a free quartic filter on sparse selections."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import ceil, gcd, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz, fmpz_mat

from gfn_gaussian_check import HIGH, LOW
from gfn_gaussian_conjugate import monomials
from gfn_gaussian_pivots import JOBS, generators, product_prices
from gfn_gaussian_sweep import LIMIT, positions, sweep

N = 9_676_776
COUNTS = (5_204_111, 4_460_811, 4_011_674)
ZEROS = (341_103, 292_135, 263_001)
# Lower bound on (1-4 eps)^2/(1+16 eps), eps=10^-6.
RETAINED = Fraction(999975, 1_000_000)
SLOPE = Fraction(16707, 1000)
INTERCEPT = Fraction(707*589, 1000)


def controls():
    # First two entries are odd prime exponents, last is a fixed shift.
    words = [(0,0,0), (4,0,0), (2,0,0), (0,1,1), (1,0,0), (1,1,3), (0,4,1)]
    draws = list(product(range(4), repeat=3))
    flags = np.array([[(z+a*x+b*y+c) % 4 == 0 for x,y,z in draws] for a,b,c in words],
                     dtype=np.int64)
    assert np.all(flags.sum(axis=1) == 16)
    for i, (a,b,c) in enumerate(words):
        for j, (r,s,t) in enumerate(words):
            g = gcd(4, a-r, b-s)
            expected = 4*g if (c-t) % g == 0 else 0
            assert flags[i] @ flags[j] == expected
    for mask in range(1, 1 << len(words)):
        ids = [i for i in range(len(words)) if (mask >> i)&1]
        n = len(ids)
        active = int(np.count_nonzero(flags[ids].sum(axis=0)))
        caps = [max(Counter((words[i][0] % k, words[i][1] % k) for i in ids).values())
                for k in (2, 4)]
        assert active*(n+caps[0]+2*caps[1]) >= len(draws)*n
    # Arbitrary active subsets, including a duplicate and conjugate columns.
    rows = [[1,0,0,0], [1,0,0,0], [0,1,0,0], [1,1,0,0], [0,1,1,0],
            [1,0,1,0], [0,0,1,1], [1,0,0,1], [0,1,0,1]]
    for mask in range(1, 1 << len(rows)):
        active = [v for j,v in enumerate(rows) if mask & (1 << j)]
        leaders = {max(i for i,n in enumerate(v) if n) for v in active}
        assert fmpz_mat(active).rank() >= len(leaders)
    print("Pair controls, active subsets, exact ranks",
          len(words)**2, 2**len(words)-1, 2**len(rows)-1)


def uniformity():
    with ctx.workprec(128):
        # Lower bound on the count in the last quarter alone.
        count = arb(".00760143881745")*2**59
        log_risk = arb(N+N*N).log()-2*count/10**12
        assert log_risk < -8000
        assert (arb(3)/2).log()/arb(2).log() < arb(".586")
        assert RETAINED <= Fraction(999996**2, 1_000_000*1_000_016)
        assert (arb(15)/(16*4095)).exp()-1 < arb(".00023")
        print("Prime count lower, log risk upper", int(count.floor().unique_fmpz()), float(log_risk))


def multiplicities(exponents=(1, 2, 4)):
    """For each b bound a fixed odd exponent class by a moving norm window."""
    b = np.arange(LIMIT+1, dtype=np.int64)
    lower = (LOW*b+HIGH-1)//HIGH
    result = []
    for k in exponents:
        # Including k=1 reproduces the unrestricted small tail count.
        norm_limit = int(fmpz(LIMIT).root(k))
        assert norm_limit**k <= LIMIT < (norm_limit+1)**k
        sizes = []
        for x in range(1, isqrt(norm_limit)+1):
            for y in range(isqrt(norm_limit-x*x)+1):
                if x % 3 or y % 3:
                    size = (x*x+y*y)**k
                    sizes.extend(size << e for e in range(k) if (size << e) <= LIMIT)
        values = np.sort(np.asarray(sizes, dtype=np.int64))
        count = np.searchsorted(values, b, side="right")-np.searchsorted(values, lower)
        result.append(np.maximum.accumulate(count))
        print("k, maximum, first b, tail", k, count.max(), count.argmax(),
              result[-1][HIGH//(LIMIT+1)])
    return result


def raw_inventory(norms):
    """Count the group of each unique maximum by its optional smaller factor."""
    free = np.array(monomials(generators(449), LIMIT), dtype=np.int64)
    c = np.searchsorted(free, np.arange(LIMIT+1), side="right")
    result = c[HIGH//norms]-c[(LOW-1)//norms]
    assert result.sum() == 3_153_940
    ties = 0
    for i, p in enumerate(norms):
        j = np.searchsorted(norms, min(p-1, HIGH//p), side="right")
        if j:
            scale = p*norms[:j]
            result[i] += (c[HIGH//scale]-c[(LOW-1)//scale]).sum()
        if p*p <= HIGH:
            copies = 1+int(i and norms[i-1] == p)
            ties += copies*(c[HIGH//(p*p)]-c[(LOW-1)//(p*p)])
    assert result.sum()+ties+ZEROS[0] == COUNTS[0]
    print("Raw assigned, ties, largest group", result.sum(), ties, result.max())
    return result


def census(norms, raw):
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"leading"
        data, marks = sweep(Path(tmp), positions(), leading=path)
        assert sha256(data).hexdigest() == "40b5518ee36bb7d73a92ee0df269e82223bd254e604bea873adfe827e7b352f0"
        assert sha256(marks).hexdigest() == "247a833b068c0c68c3b84bb3ef9102e09f694b2dadff87dcef3ed050de427668"
        rows = np.fromfile(path, dtype="<i4").reshape(len(norms), 3)
        digest = sha256(rows).hexdigest()
        print("Leading counts SHA", digest)
        assert digest == "67cb207005fdf199111874874c1974c17db25124c87672072bd9f89148c888e2"
        assert rows[:, 0].max() == 5101
        assert np.array_equal(rows[:, 0], raw)
        assert np.all(rows[:, 0] >= rows[:, 1]) and np.all(rows[:, 1] >= rows[:, 2])
        for stage, bits in enumerate((0, 32, 36)):
            panel = data[:, stage]
            off_diag = panel[:, 2:].sum(axis=0) @ np.arange(54)
            assert off_diag % 2 == 0
            total = ZEROS[stage]+panel[:, :2].sum()+off_diag//2
            assert total == COUNTS[stage]
            assigned = rows[:, stage].sum()
            print("Bits, assigned, ties, free", bits, assigned, total-ZEROS[stage]-assigned,
                  total-assigned)
    return rows.astype(np.int64)


def gate_floor(d):
    """Strict lower boundary if the sum of activation weights exceeds d."""
    rank = RETAINED*d
    return max(16*rank, SLOPE*rank-INTERCEPT)


def budget_limit(products):
    threshold = min(products/16, (products+INTERCEPT)/SLOPE)/RETAINED
    d = ceil(threshold)
    assert gate_floor(d-1) < products <= gate_floor(d)
    return d


def evaluate(norms, rows, limits, marginal, stage, local):
    cap, parity, quartic = limits
    tail_stop = HIGH//(LIMIT+1)
    assert cap[tail_stop] == 53 and parity[-1] == 49 and quartic[-1] == 4
    free = int(COUNTS[stage]-rows.sum())
    stop = HIGH//norms if local else np.full_like(norms, LIMIT)
    error = parity[stop]+2*quartic[stop]
    tail = int(cap[tail_stop]+(parity[tail_stop]+2*quartic[tail_stop] if local else 57))
    # Both split primes and inert prime squares are 1 mod 4.
    split = np.array([isqrt(int(p))**2 != p for p in norms])
    x = rows[split]
    cost = np.where(split, marginal, 100)*rows+100*error
    prefix = np.cumsum(np.sort(np.maximum(cost, 100*tail))[::-1])
    variance = Fraction(int(x.sum()), 4)+Fraction(23*marginal**2*int(x @ (x-1)), 10**9)

    def bound(d):
        baseline = 100*free+int(prefix[d-1])
        gap = 100*JOBS-baseline
        score = min(Fraction(1), variance*d*10000/(gap*gap)) if gap > 0 else Fraction(1)
        return baseline, score

    print("Stage, late %, local, tail, variance", stage, marginal, local, tail, float(variance))
    for budget in (Fraction(17689), Fraction(15827)):
        d = budget_limit(budget)
        central, risk = bound(d)
        print("Budget rounded up, d, baseline, upper probability", int(budget), d, central/100, float(risk))
    for inverse in (2, 10):
        lo, hi = 1, len(norms)
        while hi-lo > 1:
            mid = (lo+hi)//2
            if inverse*bound(mid)[1] < 1:
                lo = mid
            else:
                hi = mid
        left, right = bound(lo)[1], bound(hi)[1]
        assert inverse*left < 1 <= inverse*right
        gates = gate_floor(lo)
        print("Risk gate, d, adjacent risks, gate floor", 1/inverse, hi, float(left), float(right),
              float(gates))
        if local and stage == 2 and marginal == 45:
            product_prices(D(gates.numerator)/D(gates.denominator))


def main():
    controls()
    uniformity()
    limits = multiplicities()
    norms = np.array([p for p in generators(LIMIT) if p > 449], dtype=np.int64)
    raw = raw_inventory(norms)
    rows = census(norms, raw)
    for stage in range(3):
        evaluate(norms, rows[:, stage], limits, 45, stage, True)
    for marginal in (50, 55):
        evaluate(norms, rows[:, 2], limits, marginal, 2, True)
    evaluate(norms, rows[:, 2], limits, 45, 2, False)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable inventory checks")
    main()
