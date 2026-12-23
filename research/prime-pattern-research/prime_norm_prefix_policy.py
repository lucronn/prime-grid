"""Reached-path policy bounds after a common-divisor check, and arithmetic controls."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, factorial, gcd, isqrt, prod

from flint import fmpz

from prime_norm_prefix import H, K_BITS
from prime_norm_section_shift import log_bounds
from probe import EULER, HI, LO, exp_upper, log_error


HALF = K_BITS//2
REPLIES = 23
SLOPE_BOUND = H//2+439
WORST = SLOPE_BOUND//25
COST = F(".154")
SHORT_MEAN = F("2.327")
MARGIN = F(1, 2**52)


def interval(left, right):
    """Bounds for the reciprocal sum in (X**(left/40), X**(right/40)]."""
    ratio = F(right, left)
    assert 1 <= ratio <= F(63, 20)
    low, high = log_bounds(ratio if ratio < 3 else ratio/2)
    if ratio >= 3:
        log_low, log_high = log_bounds(F(2))
        low += log_low
        high += log_high
    scale = 10**12
    tolerance = F(1, 10**8)
    return max(0, F(int(low*scale), scale)-tolerance), F(ceil(high*scale), scale)+tolerance


def corrected_mean():
    a = 100_000
    eta = 1/(2*(a*LO)**2)
    assert F(2*80_000_000, a*(2**100-1)) < F(1, 2**60)
    assert 2*eta/(1-eta)+F(1, 2**58) < F(1, 10**8)
    single = interval(40, 126)[0]
    pairs = sum(interval(i, i+1)[0]*interval(40, 125-i)[0] for i in range(40, 86))
    low = 1+single+(pairs-F(1, 2**90))/2
    assert low > SHORT_MEAN
    pair_upper = interval(40, 46)[1]**2/2
    numerator = sum(interval(i, i+1)[1]*(1+interval(40, 126-i)[1]+pair_upper)
                    for i in range(40, 80))
    assert numerator/low < F(".46") < 3*COST
    assert 1/COST < 7 and 2*3 < F(63, 10)
    assert (1+COST+MARGIN)/SHORT_MEAN < F(".495918")
    print("single, pair, G lower, singleton mass upper, short ceiling",
          float(single), float((pairs-F(1, 2**90))/2), float(low),
          float(numerator/low), float((1+COST+MARGIN)/SHORT_MEAN))


def budget(a, free=0, short=False, mask_bits=27):
    if short:
        assert a % 20 == 0 and a >= 100_000
        z = 63*a//20
        ceiling = (1+COST+MARGIN)/SHORT_MEAN
    else:
        z = (HALF-free-2*a-64)*a//(2*(a+6))
        assert a >= 84 and z >= 22*a
        assert F(2*free, a*(2**84-1)) < F(1, 2**60)
        ceiling = (F(31, 30)+MARGIN)*EULER*a*exp_upper(log_error(a)+F(1, 2**60))/z
    assert 2*z < H-27 and HALF-free > 100
    def power(b):
        return 1-b*F(a-6, a)+max(0, 2*b+3+free-HALF)
    endpoint = max(power(2*a), power(2*z-1))
    assert endpoint+(2*z).bit_length() <= -2*a+42
    rank_bits = (4*a-192-REPLIES-2*(mask_bits+2))//REPLIES
    active_bits = (2*a-96-REPLIES-mask_bits-2-1)//REPLIES
    print("free, a, z, mask, rank log, factor log, ceiling", free, a, z,
          mask_bits, rank_bits, active_bits, float(ceiling))
    return rank_bits, active_bits, ceiling


def prices():
    assert HALF == 83_048_410 and WORST == 6_643_874
    assert 2*(1+SLOPE_BOUND*HI/2+1) < 2**27
    assert SLOPE_BOUND//2+1 < K_BITS-32
    for free, a in ((0, 10_000_000), (32_000_000, 6_150_000),
                    (64_000_000, 2_290_000), (80_000_000, 360_000)):
        rank, active, cap = budget(a, free, short=True)
        assert rank > 0 and active > 0 and cap < F(".5")
    rank, active, _ = budget(10_000_000, short=True, mask_bits=WORST)
    assert rank > 1_160_000 and active > 580_000
    assert 12*2**9 < 11999 and 71*11999 < 869_500
    for a in (84, 1024, 50_000, 1_000_000, 1_790_000):
        rank, active, cap = budget(a)
        tests = ceil(F(1, 2)/cap)
        # Optimistic lower price for a complete fixed trace-three path.
        d_upper = H//2
        b = H-27-d_upper-1
        squares, linear = 2*b+d_upper-2, 3*b+d_upper-2
        prices = [squares*F(".0066899224")+linear*p for p in (0, F(".001"))]
        years = [(t*(tests+1)+75*86400+10800+12)/(365*86400) for t in prices]
        print("necessary attempts, years at optimistic path price", tests, *map(float, years))


def primes(n):
    return [p for p in range(2, n+1) if all(p % d for d in range(2, isqrt(p)+1))]


def toy_sums():
    stats = Counter()
    for x in (3, 5, 7, 11):
        z = max(k for k in range(x**3, 2*x**4) if k**20 <= x**63)
        for lcm in (1, 13*17):
            ps = [p for p in primes(z) if p > x and lcm % p]
            by_size = Counter({0: F(1)})
            for n in range(2, z+1):
                factors = [p for p in ps if n % p == 0]
                if prod(factors) == n:
                    by_size[len(factors)] += F(1, prod(p-1 for p in factors))
            assert by_size[1] == sum(F(1, p-1) for p in ps)
            # Count pairs with both orders, then remove the repeated argument.
            ordered = diagonal = 0
            for p in ps:
                if p*x >= z:
                    break
                for q in ps:
                    if p*q > z:
                        break
                    ordered += F(1, (p-1)*(q-1))
                    diagonal += F(p == q, (p-1)**2)
            assert ordered-diagonal == 2*by_size[2]
            stats["pairs nonempty"] += bool(by_size[2])
            stats["diagonal needed"] += bool(diagonal)
            stats["controls"] += 1
    assert stats["pairs nonempty"] and stats["diagonal needed"]
    print("finite squarefree sums", dict(stats))


def interpolation():
    stats = Counter()
    for size in range(1, 6):
        for values in combinations(range(-3, 4), size):
            for bits in product((0, 1), repeat=size):
                factors = []
                total = 0
                for j, x in enumerate(values):
                    if bits[j]:
                        others = values[:j]+values[j+1:]
                        weight = F(1, prod(x-y for y in others))
                        factors.append((weight, others))
                        total += abs(weight)*prod(3+abs(y) for y in others)
                assert total <= F(12**(size-1), factorial(size-1))
                for x, bit in zip(values, bits):
                    assert sum(c*prod(x-y for y in roots) for c, roots in factors) == bit
                    stats["lookup tests"] += 1
                extrapolated = sum(c*prod(4-y for y in roots) for c, roots in factors)
                stats["outside nonbinary"] += extrapolated not in (0, 1)
    assert stats["outside nonbinary"]
    print("integer interpolation", dict(stats))


def rectangle_masks():
    stats = Counter()
    for p, q in ((3, 5), (3, 7)):
        for x, y in product(range(p*q), repeat=2):
            good = gcd(x-y, p*q) == 1
            count = 0
            required = (1 << (x % p)) | (1 << (p+x % q))
            forbidden = (1 << (y % p)) | (1 << (p+y % q))
            for bits in range(1 << (p+q)):
                count += bits & required == required and bits & forbidden == 0
            assert count == good*(1 << (p+q-4))
            stats["entries"] += 1
            stats["masked comparisons"] += 1 << (p+q)
            stats["one-color errors"] += not good
    print("red-blue masks", dict(stats))


def policy_paths():
    # The two remainders can overlap. The second question also has an empty branch.
    stats = Counter()
    side = 16
    for slope in (7*11, 7*13):
        for x, y in product(range(side), repeat=2):
            anchor = 127+480*(x+side*y)
            good = gcd(anchor, slope) == 1
            low = x % 7
            first = (low+y) % 2
            high = y % (4 if first else 2)
            second = (x % 14+high+first) % 3 == 0 if first else False
            chosen = 2*first+int(second)
            indicator_sum = 0
            for left, right in product((0, 1), repeat=2):
                m1 = first if good else -81
                m2 = int(second) if good and left == first else 177
                raw = (m1 if left else 1-m1)*(m2 if right else 1-m2)
                cell = int(good)*raw
                assert cell == int(good and 2*left+right == chosen)
                indicator_sum += cell
                stats["off-path values"] += m2 == 177
                stats["mask needed"] += raw != cell
                stats["leaf tests"] += 1
            assert indicator_sum == good
            stats["eligible"] += good
            stats["empty branch"] += chosen == 1
            stats["changed leading bit"] += good and (2*(1-first)+int(second) != chosen)
            stats["proposed primes"] += good and bool(fmpz(anchor+480*slope*chosen).is_prime())
    assert not stats["empty branch"] and stats["mask needed"] and stats["proposed primes"]
    print("reached paths", dict(stats))


if __name__ == "__main__":
    corrected_mean()
    prices()
    toy_sums()
    interpolation()
    rectangle_masks()
    policy_paths()
