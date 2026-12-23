"""Randomized binomial indices on the fixed Proth pool. No large binomial is formed."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb, isqrt, prod
from typing import NamedTuple

from flint import fmpz

from proth_eta_gates import COST, N, TEST, YEAR, as_decimal
from proth_eta_harmonic import LAST
from proth_eta_stages import prime_floor


class Stage(NamedTuple):
    a: int
    b: int
    kind: str
    calls: int
    width: int


def schedule():
    for a in range(31, 80, 7):
        yield Stage(a, a+7, "exact", 1, a+8)
    a = 80
    for b, calls in ((121, 4), (167, 2), (259, 2), (443, 2)):
        yield Stage(a, b, "pair", calls, 2*a)
        a = b
    while a < LAST:
        b = min(2*a-223, LAST)
        yield Stage(a, b, "single", 1, b+223)
        a = b


def index(a, width, sample):
    """Sample has exactly width-a fair bits, including any leading zeros."""
    if not 0 <= sample < 1 << (width-a):
        raise ValueError("sample outside the index grid")
    return (1 << (width-1)) + (sample << (a-1))


# One known divisor at selected indices keeps the complete FLINT factor checks short.
SPLITS = {
    73: 57958370806423, 80: 322512198708761, 90: 99760406461159,
    92: 104294711255593, 93: 16414122956882431477, 100: 620890830471983,
    110: 109629535231199, 112: 491918663176347571, 113: 5971090363147368311999,
    114: 4444747989312533971, 115: 9427203806742437, 119: 35794349663771850515171,
    121: 8117749624207409257, 124: 39407944876979999, 126: 250303503195471577,
}


def exact_prefix(stages):
    harmonic = Fraction()
    factors = 0
    for j in range(1, 128):
        harmonic += Fraction(1, j)
        split = SPLITS.get(j, 1)
        divs = list(fmpz(harmonic.numerator//split).factor())
        if split > 1:
            divs.append((fmpz(split), 1))
        assert prod(int(q)**e for q, e in divs) == harmonic.numerator
        assert all(q.is_prime() for q, _ in divs)
        for q, _ in divs:
            factors += 1
            for stage in stages:
                if stage.kind == "exact":
                    assert int(q) <= 1 << stage.a or (1 << stage.b)//int(q) != j
    print("Verified harmonic numerator prime factors with repetitions across indices", factors)


def reach():
    # Optimistic envelope for these rules. Grant exact +7 anywhere and omit
    # the grid rounding loss when allowing additional independent repetitions.
    best = [31]
    for cost in range(1, 38):
        candidates = [best[-1]+7]
        for r in range(1, cost+1):
            margin = (73+r-1)//r
            candidates.append(2*best[-r]-3*(margin+1)-1)
            if 2*r <= cost:
                candidates.append(2*best[-2*r]-margin-2)
        best.append(max(candidates))
    assert best[36] < LAST <= best[37]
    return best[-2:]


def bounds(stages):
    assert len(stages) == 31 and sum(s.calls for s in stages) == 37
    assert 2*LAST > 332_192_835 and stages[-1].b == LAST
    assert [s.a for s in stages] == [31]+[s.b for s in stages[:-1]]
    # Single-probe block bound for R/p >= 2^222.
    block = 1 << 74
    zeros = Fraction(1, block) + Fraction(2+block**2//2, 1 << 222)
    assert zeros < Fraction(1, 1 << 73)
    maximum = Fraction()
    seed = extra = 0
    for a, b, kind, calls, width in stages:
        assert a < b < 2*a and width < 332_192_807
        if kind == "exact":
            assert b-a == 7 and width == b+1
            continue
        assert b < width-1 and width <= 2*a
        seed = max(seed, width-a)
        if kind == "pair":
            base = Fraction(3, 1 << (width-1-b))
            miss = base**(calls//2)
            if calls > 2:
                assert calls == 4 and extra == 0
                extra = width-a
        else:
            assert width-1-b == 222 and calls == 1
            miss = Fraction(3, 2)*zeros
        maximum = max(maximum, miss)
    risk = N*maximum
    assert risk <= Fraction(3*N, 1 << 74) < Fraction(1, 1 << 50)
    assert prime_floor()-Fraction(1, 20)-risk > Fraction(53, 100)
    print("Reach at 36 and 37 calls", reach())
    print("Seed bits, independent extra bits, total bytes, error",
          seed, extra, (seed+extra+7)//8, float(risk))


def local_controls():
    comparisons = roots = paired_misses = single_misses = 0
    for p in (11, 13, 17, 19, 23, 29, 31, 37):
        a = p.bit_length()-1
        width = 2*a
        y = 1 << (width-2)
        for u in range(p):
            # u=0 tests a repeated prime. Other values realize every nonzero n/p mod p.
            n = p*(p+u)
            modulus = p*p if not u else p
            good = [True]
            harmonic, value = 0, 1
            for k in range(1, p):
                inverse = pow(k, -1, p)
                harmonic = (harmonic+inverse)%p
                value = value*(1-u*inverse)%p
                good.append(value == 1 if u else harmonic == 0)
            for h in range(1, p):
                count = sum(good[k] and good[k+h] for k in range(p-h))
                assert count <= h-1
                roots += 1
            bad = 0
            for s in range(1 << (width-a)):
                x = index(a, width, s)
                for i in (x-y, x):
                    actual = (-1)**i*comb(n-1, i)%modulus == 1
                    assert actual == good[i//p]
                    comparisons += 1
                single_misses += good[x//p]
                bad += good[x//p] and good[(x-y)//p]
            paired_misses += bad
            # Recheck the actual root count against both possible separations.
            assert bad <= (2*(y//p)-1)*((p+(1 << (a-1))-1) >> (a-1))
    assert single_misses and paired_misses
    print("Direct binomials, separation checks, single and pair misses",
          comparisons, roots, single_misses, paired_misses)


def complete_controls():
    # The interval ending at 16 includes the square root of every input here.
    labels = primes = 0
    for n in range(65, 256, 2):
        if any(n%d == 0 for d in range(2, 9)):
            continue
        prime = all(n%d for d in range(2, isqrt(n)+1))
        for sample in range(8):
            x = index(3, 6, sample)
            keep = all(comb(n-1, i)%n == 1 for i in (x-16, x))
            assert keep == prime
        labels += 1
        primes += prime
    assert (labels, primes) == (44, 36)
    print("Complete small inputs, primes, tested grids", labels, primes, 8)


def allowance(stages, prices, scale):
    """Joint-entry moment bound. One price per stage including all its comparisons."""
    total = sum(prices)
    lam = Decimal(scale)/total
    elapsed = Decimal(0)
    moment = Decimal(1)
    for stage, price in zip(stages, prices, strict=True):
        s = min(Decimal(1), Decimal("34.1")/stage.a)
        end = elapsed + price
        moment += s*((lam*end).exp()-(lam*elapsed).exp())
        elapsed = end
    return int((N*moment.ln()+Decimal(20).ln())/lam)+1


def budget(stages):
    seconds = YEAR-2*TEST
    flat = allowance(stages, [s.calls for s in stages], "0.00390625")
    width = allowance(stages, [s.calls*s.width for s in stages], "1.25")
    twice = allowance(stages, [s.calls*(2 if s.kind == "exact" else 1)
                               for s in stages], "0.00390625")
    print("Capped units and seconds per call, doubled early price unit, index bit",
          flat, seconds/flat, twice, seconds/twice, width, seconds/width)
    assert flat*58 < 100*seconds
    # Reprice smaller certified advances, reusing the same single-probe theorem.
    gradual = [s for s in stages if s.kind != "single"]
    a = gradual[-1].b
    while a < LAST:
        b = min(LAST, a+(a+4)//5)
        assert b+223 <= 2*a
        gradual.append(Stage(a, b, "single", 1, b+223))
        a = b
    price = [Decimal("0.010")*s.calls+as_decimal(COST)*(s.b-s.a) for s in gradual]
    cap = allowance(gradual, price, "1.25")
    assert cap < seconds
    print("Gradual stages, calls, cap, spare", len(gradual), sum(s.calls for s in gradual),
          cap, seconds-cap)


if __name__ == "__main__":
    path = list(schedule())
    exact_prefix(path)
    bounds(path)
    local_controls()
    complete_controls()
    with localcontext() as context:
        context.prec = 55
        budget(path)
