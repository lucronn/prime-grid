"""Parity of the full dilation sum, unconditional false marks and schedule prices."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, comb, isqrt, log, prod

from quadratic_line_radius_strip_singular_grid_cmspinbudget import HEIGHT, projection
from quadratic_line_radius_strip_singular_grid_cmspinjoin import raw_labels
from quadratic_line_radius_strip_singular_grid_cmspinliftgcd import allocations, unrestricted
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors, factors

PLANS = (
    (42, 288, 1180672, 8),
    (42, 288, 1310000, 7),
    (40, 672, 2753536, 6),
    (40, 672, 5130000, 5),
    (40, 672, 10100000, 4),
    (40, 672, 19600000, 3),
    (40, 672, 37000000, 2),
)
SLOTS = 2*28471879+14235939+2*7117969


def mark(exponents, period):
    special = [a for a in exponents if a % period]
    return len(special) == 1 and special[0] % 2 == 1 and special[0]//period % 2 == 0


def ordered_bit(exponents, period):
    value = prod(comb(a+period-1, a) for a in exponents)
    assert value % period == 0
    return value//period % 2


def convolution_control():
    # Start from the one-part series and square by direct ordered multiplication.
    limit = 4096
    previous = [1]*(limit+1)
    checked = 0
    for period in (2, 4, 8, 16):
        counts = [0]*(limit+1)
        for a in range(1, limit+1):
            for b in range(1, limit//a+1):
                counts[a*b] += previous[a]*previous[b]
        for n in range(1, limit+1, 2):
            if isqrt(n)**2 == n:
                continue
            exponents = [a for _, a in factors(n)]
            assert counts[n] % (2*period) == period*mark(exponents, period)
            assert ordered_bit(exponents, period) == mark(exponents, period)
            checked += 1
        previous = counts
    print("Ordered convolution checks", checked)


def check_labels():
    for low, high in ((3, 7), (8, 11)):
        stats = Counter()
        for k in range(low, high+1):
            for _, n in raw_labels(2*k+1):
                if n % 5 not in (2, 3):
                    continue
                exponents = [e for _, e in factors(n)]
                records = [d for d in divisors(n) if d % 8 == 1]
                for depth in range(4):
                    direct = sum(unrestricted(d, depth) for d in records) % 2
                    assert mark(exponents, 2 << depth) == direct == ordered_bit(exponents, 2 << depth)
                    stats["checks"] += 1
                    stats[f"wrong vs prime power at {depth}"] += direct != (len(exponents) == 1)
        print(low, high, dict(stats))

    # Every example 7^a 41^b with odd a is selected. No integer powers are needed.
    total = wrong = 0
    for depth in range(6):
        period = 2 << depth
        for a in range(1, 3*period, 2):
            first = sum(allocations(i, depth) for i in range(0, a+1, 2))
            second = 0
            for b in range(3*period+1):
                second += allocations(b, depth)
                direct = first*second % 2
                assert mark((a, b), period) == direct == ordered_bit((a, b), period)
                wrong += (b % period == 0) != direct
                total += 1
    print("Exponent checks and dropping the core condition", total, wrong)


def debit(width, depth):
    bits = width-75
    period = 2 << depth
    assert HEIGHT-bits+64 <= period*(bits-128)
    endpoint = F(1, 1 << 128)
    if depth == 2:
        cutoff = 2048
        harmonic_level = bits//2-512
        assert cutoff**4 <= 1 << 46
        assert 2*harmonic_level-bits+46+2*26+1 <= -920
        assert 1+harmonic_level < 1 << 26
        assert harmonic_level < bits-64
        denominator = F(6232, 10000)*F(6931, 10000)*(harmonic_level-20)/2
        main = F(0)
        for b in range(2, cutoff+1):
            support = factors(b)
            if all(p % 8 in (1, 7) for p, _ in support):
                main += F(1 << len(support), b**period)
        assert main < F(348, 10**9)
        short = main*F(1861, 1000)/denominator+F(1, 1 << 920)
        tail = F(1, 6*cutoff**6)
        assert 2*28471879 > 7**8
        print("Two-layer short sum, denominator, short and tail per group",
              float(main), float(denominator), float(28471879*short), float(28471879*tail))
    else:
        short = 0
        tail = F(2, 7**period)*(1+F(7, period-1))
    return F(5, 1 << 64)+SLOTS*(short+tail+endpoint)


def price(bits, delta, width, depth):
    k = (HEIGHT-3)//2
    assert width >= 4096*delta+1024 and width % 4 == 0
    assert k-width > 2*width+7 and 3*(k-width-1) > HEIGHT
    assert (1+27*pow(2, k-width-1, 5)) % 5 == 0
    value, previous_pair, previous_allowance = projection(bits, delta, F(22, 21))
    error = debit(width, depth)
    assert error < F(1, 1000)
    floor = value-float(error)
    assert floor > .5
    chunks = (width+6999999)//7000000
    prime_bound = ceil(2**(bits-7)+(2**(bits-1)+4.144*2**(bits/2))/((bits-5)*log(2)))
    micros = 2*chunks+2+int(chunks > 1)
    sieve = (prime_bound*micros*1e-6+1e-8*2**(bits-1)+5e-8*(2*prime_bound+363*2.77)+1)/86400
    proof = [2*((HEIGHT+7*width+13)*.0066899224+(HEIGHT+19*width+38)*linear)
             *HEIGHT/332192847/86400 for linear in (0., .001)]
    allowance = [(365-75-sieve-1/24-pair)/24 for pair in proof]
    if width == 4096*delta+1024:
        assert max(abs(p-q) for p, q in zip(previous_pair, proof)) < 1e-10
        assert max(abs(a-b+59/(1440*24)) for a, b in zip(allowance, previous_allowance)) < 1e-10
    print(bits, width, depth, float(error), round(floor, 11), chunks, round(sieve, 7),
          [round(x, 7) for x in proof], [round(x, 7) for x in allowance])


if __name__ == "__main__":
    convolution_control()
    check_labels()
    for plan in PLANS:
        price(*plan)
    maximal_bits = ((HEIGHT-3)//2-7)//3-75
    assert 5*maximal_bits < HEIGHT
    print("One-layer width deficit in exponent units", HEIGHT-5*maximal_bits)
