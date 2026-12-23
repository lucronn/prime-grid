"""Check how much of the adaptive-prefix signal a first-strike predictor can replace."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import factorial, gcd, prod

from flint import arb, ctx, fmpz

from grid_order_new_theta36_axisprefix import (
    FACTORS, K_BITS, MAX_WIDTH, N, W, small_primes, widths,
)
from grid_order_new_theta36_rowmask import (
    TWO, nomination_factor, rectangle_cost, verify_theta, wheel,
)


MARGIN = 350_000
LEVEL = 110_620_000
GUESSES = 731
CASES = (
    # Screen exponent, stride cap, residue cutoff, allowance in bits.
    (28, "1.21", 10_000_000, 15_000_000),
    (44, "1.09", 9_000_000, 6_000_000),
    (55, "1.135", 6_200_000, 8_000_000),
)


def gap_moment(power):
    """Bound the positive divisor expansion averaged over a gap or a stride."""
    primes = (p for p in small_primes(10_000) if p > 19)
    leading = prod(1+((arb(p)/(p-1))**power-1)/p for p in primes)
    tail = arb(power)/10_000
    return leading*(tail*tail.exp()).exp()


def first_group(density, single):
    """Allow free discovery of any prime on the entire widest progression."""
    w = MAX_WIDTH
    a = density/(N*TWO.log())
    lower = a*(1-TWO**-59)*N/(N+28)
    assert 25+1-44 <= -18 and 4*W*(1 << 25) < 2**60
    assert 25_878_772_920//(4*W)+1 == 668
    pair_low = (1-TWO**-18)*(1-arb(1)/w-arb(1)/668)*(w*lower)**2
    pair_high = arb("1.014344")*(w*a)**2
    zlog = LEVEL*TWO.log()
    assert TWO**(2*LEVEL-K_BITS+45)*(1+zlog)**2 < TWO**-1000
    two_more = 2*gap_moment(3)*(density*(1+TWO**-492)/zlog)**2+TWO**-1000
    triple_high = (1+TWO**-18)*w**3*single*two_more
    upper = w*single-pair_low**2/(triple_high+2*pair_high)
    assert 0 < pair_low < pair_high and upper < arb("0.469851")
    print("First group factorial moments (pair lower, pair upper, triple upper), hit upper",
          *(v.str(14) for v in (pair_low, pair_high, triple_high, upper)))
    return upper


def constants():
    assert K_BITS == 221_243_920 and N == 332_192_810
    assert (1+TWO**-510)**216_697 < 1+TWO**-492
    assert wheel(55*TWO.log())[1] < 80 and 2*arb(80).log() < 10
    error = arb(10)**256/factorial(256)+3*TWO**(56*256+15-K_BITS)
    assert error < TWO**-820 and 3*MAX_WIDTH**2*error < TWO**-700
    folds = 1 << 27
    enlargement = 2*folds*TWO**(16-128)
    discrepancy = TWO**(3*(K_BITS-128)-17*folds)
    assert (1+enlargement)*(1+discrepancy) < 1+TWO**-80
    assert TWO**55*(2*TWO**-K_BITS+TWO**(-2*K_BITS)) < TWO**-100


def report(cutoff, base, slope):
    necessary = int(((arb("0.5")-base)/slope).ceil().unique_fmpz())
    assert base+(necessary-1)*slope < arb("0.5") < base+necessary*slope
    bits = [(int((necessary-1)//g)).bit_length() for g in (1, GUESSES)]
    percent = 100*(base+GUESSES*slope)
    assert percent < 50
    print("Cutoff, offset, coefficient per nomination, minimum nominations, extra bits "
          "at 1 and 731, upper percent at 731", cutoff, base.str(13), slope.str(13),
          necessary, bits, percent.str(13))


def small_screen(cutoff):
    primes = list(small_primes(cutoff))
    density = arb(prod(primes))/prod(p-1 for p in primes)
    bits = prod(p for p in primes if p > 19).bit_length()
    length = K_BITS-bits-1
    assert N-K_BITS+bits < N and length > 0
    return 2*density*(1+TWO**-492)/(length*TWO.log())


def large_screen(bits, cap, limit, allowance, density, widest):
    stride_cap = arb(cap)
    progressions = widths(Fraction(57345, 10000), 23) if bits == 28 else widths(Fraction(116, 10), 22)
    free = arb(0)
    if bits == 55:
        assert progressions.pop(0) == MAX_WIDTH
        free = widest

    rare = (gap_moment(100)+arb(80)**100*TWO**-K_BITS)/stride_cap**100
    skipped = len(progressions)*(arb(1)/limit+TWO**-100)
    deviations = arb(0)
    for i, length in enumerate(progressions):
        area = int((length*density*stride_cap).ceil().unique_fmpz())
        # The one-row rectangle deviation also dominates the fixed-stride bound.
        cost, deviation = rectangle_cost(bits, [(1, area)], limit)
        if i == 0:
            cap_cost = cost+allowance
        assert cost < cap_cost
        deviations += (deviation/(cap_cost-cost))**2

    level = int(((K_BITS-128-cap_cost-2*MARGIN)/2).floor().unique_fmpz())
    assert bits < level < N
    factor, eta = nomination_factor(bits, MARGIN)
    selection = factor/level*((1+TWO**-80)/(1-eta))**(len(progressions)-1)
    base = free+(1-free)*deviations+rare+skipped+TWO**-40
    print("Depth, cost cap, level, bad stride, skipped, deviations", bits,
          cap_cost.str(14), level, rare.str(12), skipped.str(12), deviations.str(12))
    report(2**bits, base, (1-free)*selection)


def control():
    """Exhaust two starts sharing a stride, including whole-line eliminations."""
    step, offset, width = 24, 13, 4
    primes = (5, 7, 11)
    period = prod(primes)
    checked = histories = upper = covered = 0
    for stride in (17, 21, 55, 77):
        counts = Counter()
        weight = {}
        rows = []
        for start in range(period):
            labels = [offset+step*(start+period+j*stride) for j in range(width)]
            tape = [start % 5]
            active = [j for j in range(width) if stride % 5 == 0 or labels[j] % 5]
            probability = Fraction(1, 5)
            for p in primes[1:]:
                if stride % p == 0:
                    continue
                roots = {(-offset*pow(step, -1, p)-j*stride-period) % p for j in active}
                hit = start % p in roots
                probability *= Fraction(1 if hit else p-len(roots), p)
                tape.append(start % p if hit else None)
                active = [j for j in active if labels[j] % p]
            simulated = [] if stride % 5 == labels[0] % 5 == 0 else active
            actual = [j for j, label in enumerate(labels) if gcd(label, period) == 1]
            missed = any(stride % p == labels[0] % p == 0 for p in primes[1:])
            assert missed or simulated == actual
            key = tuple(tape)
            counts[key] += 1
            assert weight.setdefault(key, probability) == probability
            flags = tuple(bool(fmpz(n).is_prime()) for n in labels)
            rows.append((tuple(simulated), flags))
        assert sum(weight.values()) == 1
        assert all(counts[k] == period*value for k, value in weight.items())
        histories += len(weight)
        # One parity bit picks a branch. Each branch can use two nominations.
        for left, right in product(rows, repeat=2):
            rank = sorted((j in right[0], j) for j in left[0])
            first = [left[1][j] for _, j in rank[-2:]]
            second = [right[1][j] for j in right[0][:2]]
            chosen = first if sum(left[1]) % 2 else second
            assert not any(chosen) or any(first+second)
            checked += 1
            covered += any(chosen)
            upper += any(first+second)
    assert 0 < covered < upper < checked
    print("Distinct histories, two-start draws, selected, all-branch cover",
          histories, checked, covered, upper)

    # For a pinned prime, two later indices forbid at most two residues.
    comparisons = 0
    for p in (5, 7, 11, 13, 17):
        for d, e in combinations(range(1, 2*p+1), 2):
            forbidden = {v for v in range(p) if not ((1+d*v)*(1+e*v) % p)}
            variables = int(gcd(d*(e-d), p) == 1)+int(gcd(e, p) == 1)
            assert len(forbidden) == variables
            assert Fraction(p, p-len(forbidden)) >= Fraction(p, p-1)**variables
            comparisons += 1
    print("Two-gap local checks", comparisons)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 1100
    constants()
    ctx.prec = 192
    verify_theta([case[2] for case in CASES])
    density = arb(W)/prod(p-1 for p in FACTORS)
    single = density*(1+TWO**-58)/(N*TWO.log())
    widest = first_group(density, single)
    report("none", TWO**-40, single)
    for cutoff in (127, 16_384):
        report(cutoff, TWO**-40, small_screen(cutoff))
    for case in CASES:
        large_screen(*case, density, widest)
    control()
