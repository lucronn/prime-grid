"""Conditional row construction costs with short solutions of the wheel system."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil

from cf_sieve import prime_quotients
from quadratic_line_radius_strip_singular_grid_single import L, logs, units


def shift(s, t, first):
    """Given the common product t, lift the height within one orbit."""
    m = 1 << (s-1)
    _, z = units(m)
    unit = (z-2*pow(z, -1, m))*t % m
    assert unit % 32 in (1, 31)
    height = first
    for bits in range(7, s+1):
        mask = 1 << bits
        if pow(31, 2*height, mask)*unit**2 % mask != 1:
            height += 1 << (bits-7)
        assert pow(31, 2*height, mask)*unit**2 % mask == 1
    assert first <= height < first+(1 << (s-6))
    return height


def shifts():
    for s in range(6, 15):
        modulus = 1 << s
        _, z = units(modulus//2)
        first = 17+3*s
        for value in range(7, modulus//2, 32):
            j = shift(s, value, first)
            unit = value*(z-2*pow(z, -1, modulus//2))
            assert [k for k in range(first, first+2**(s-6))
                    if pow(31, 2*k, modulus)*unit**2 % modulus == 1] == [j]
    print("Height orbits, extra full-depth offsets", 511,
          [shift(29, 7+32*i, 950_000)-950_000 for i in (0, 1, 353, 52195, 2**23-1)])


def kernel_checks():
    pairs = list(combinations(range(6), 2))
    stats = Counter()
    for test in product(range(4), repeat=6):
        if len(set(test)-{0}) < 2:
            continue
        survives = all(len({test[k] for k in range(6) if k not in pair}-{0}) >= 2
                       for pair in pairs)
        bins = [[] for _ in range(4)]
        for word in range(64):
            value = 0
            for i in range(6):
                if word >> i & 1:
                    value ^= test[i]
            bins[value].append(word)
        for coset in bins:
            counts = [sum(x >> i & 1 for x in coset) for i in range(6)]
            unbiased = all(c == 8 for c in counts)
            independent = unbiased and all(sum((x >> i & 1)*(x >> j & 1) for x in coset) == 4
                                           for i, j in pairs)
            assert independent == survives
            if survives:
                assert sum((x.bit_count()-3)**2 for x in coset) == 24
            stats["cosets"] += 1
            stats["pairwise uniform"] += survives
            stats["rank alone biased"] += not unbiased
    print("Two equations, six columns", dict(stats))


def traffic(n, m):
    # Same panel sizes and accounting as grid_ray_panel, in exact integer arithmetic.
    row = 8*ceil((m+1)/64)
    k, t = 3072, 6
    memory = (2*k+(1 << t)*(k//t))*row
    external = (2*sum(n-start for start in range(0, n, k))+3*n)*row
    groups = ceil(n/t)
    combinations = sum(max(0, n-start-t) for start in range(0, n, t))
    combinations += groups*((1 << t)-1+t*(t-1)//2)
    device = (3*combinations+3*n)*row+8*t*combinations
    seconds = F(device, 320*10**9)+F(external, 10**9)
    print("Symbols, packed, memory, external and device traffic, ideal days",
          n*m, row*n, memory, external, device, float(seconds/86400))
    return seconds


def stock(s, wheel_bits, sample_bits, draws, cap):
    count, _ = prime_quotients(wheel_bits)
    dim = count[2**wheel_bits]-3
    precision = s-1
    free = precision-5 if s == 29 else 0
    degree = 6*2**(2*precision-3-free)
    coin_bits = sample_bits+2-2*precision+free
    x = 1 << sample_bits
    y = 1 << wheel_bits
    # Bound d_mask by the original TF25 product times three.
    log_disc = degree*(4+(2*precision+48_574_161+2)*F(".694"))
    lower = sample_bits*F(".693")
    upper = sample_bits*F(".694")
    pi = F("3.14")
    bracket = 2*degree*(upper/(8*pi)+1/(4*pi)+6/lower)
    bracket += (1/(2*pi)+3/lower)*log_disc
    error = upper*((1 << (sample_bits//2))*bracket+degree*(y+1))/(x-2)
    assert error < F(".0004")
    # Union over all masks and pairs deleted.
    exponent = dim+2*draws.bit_length()-(draws-2)*(1-F(".0004")/F(".693"))
    assert exponent < -4000
    half = (1-F(".0004"))*(x-2)/(degree*upper)
    trials = (1 << coin_bits)*(draws+1)/(2*half)
    tail = F(draws, 4*(cap-draws//2)**2)
    assert tail < F(".0002")
    random_bytes = (trials*coin_bits+draws-dim)/8
    print("Depth, equations, extension over K, pair bits, error, rank exponent",
          s, dim, degree, coin_bits, float(error), float(exponent))
    print("Expected attempts, random bytes, weight tail, minimum success",
          ceil(trials), ceil(random_bytes), float(tail), float(1-tail-F(1, 2**4000)))
    bits = sample_bits*(cap+1)
    powered = ceil(2**(s-3)*logs()[1])
    assert bits+powered+12 < L
    upper_height = L+12+(10*((1 << (s-6))-1) if s == 29 else bits)
    a = 139_000_000 if s == 29 else 117_510_945
    assert upper_height < 3*a-3
    print("b0 cap, powered cap, A cap, a, eligible count exponent",
          bits, powered, upper_height, a, L//2-a+1)
    seconds = traffic(dim, draws)
    p, z = upper_height-a-1, a-2
    for linear in (F(0), F(1, 1000)):
        proof = 2*(2*p+z)*F(".0066899224")+(8*p+3*z)*linear
        print("Trace and replay days, residual days", float(proof/86400),
              float(290-(seconds+proof)/86400))


if __name__ == "__main__":
    shifts()
    kernel_checks()
    stock(29, 25, 150, 2_100_000, 1_150_000)
    stock(30, 21, 210, 160_000, 95_000)
