"""Shared base-three powers and exact exponent widths on the affine root grid."""

from collections import defaultdict
from math import comb, factorial, gcd, lcm, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import BITS, LEAVES, N, SHRINK, W
from grid_affine_support import LINES, WIDTH, locate
from grid_circle_certified import verify
from grid_radial_order_tree import power_budget, powers
from grid_strip_holdout import small_primes

M = 256


def log2(x):
    return arb(x).log()/arb(2).log()


def loss_bounds(width, z):
    """Log2 of product/LCM for z+6i and the factorial bound at every even slope."""
    exact = arb(0)
    maximum = arb(0)
    for p in small_primes(width):
        if p <= 3:
            continue
        term = p
        repeated = bound = 0
        while term < width:
            first = -z*pow(6, -1, term) % term
            repeated += (width-1-first)//term
            bound += (width-1)//term
            term *= p
        weight = log2(p)
        exact += repeated*weight
        maximum += bound*weight
    return exact, maximum


def dimensions():
    rho = W//6
    z0 = 6*SHRINK*WIDTH
    z = z0+1
    exact, maximum = loss_bounds(WIDTH, z)
    lower = N-8+(WIDTH-1)*log2(z0)-maximum
    assert lower > 432_101_636
    assert lower+WIDTH-1 > 436_295_939
    # Enclose sum log(1+6i/z) with the first two terms and one term.
    first = arb(3)*WIDTH*(WIDTH-1)/z
    error = arb(3)*WIDTH*(WIDTH-1)*(2*WIDTH-1)/z**2
    center = N-8-log2(z0)+WIDTH*log2(z)-exact
    lo = center+(first-error)/arb(2).log()-arb(2)**-100
    hi = center+first/arb(2).log()+arb(2)**-100
    assert lo > 435_593_391 and hi < 435_593_392
    print("Common log bounds, general / other slopes / aligned interval",
          *(n.str(18) for n in (lower, lower+WIDTH-1, lo, hi)))
    print("Aligned and maximal repeated-bit loss", exact.str(18), maximum.str(18))

    h_lo = (BITS-1)*LEAVES+rho.bit_length()-1
    h_hi = BITS*LEAVES+rho.bit_length()
    assert h_lo == 110_732_187 and h_hi == 110_948_885
    reduced_lo = N-8-h_hi-64
    reduced_hi = N+2-8-h_lo
    lcm_floor = reduced_lo*WIDTH - 21*(WIDTH-1)
    assert lcm_floor == 927_963_889_532_949
    threshold = (lcm_floor-N)//(reduced_hi+1)
    assert threshold == 4_190_196 and WIDTH//128 == 32_768
    assert LINES*(1+arb(2)**-40)/(2**64-1) < arb(2)**-59
    print("Reduced bounds, random-line exponent floor, interpolation threshold",
          reduced_lo, reduced_hi, lcm_floor+h_lo, threshold)
    seconds = 365*86_400
    bytes_per_step = WIDTH*N//8
    annual_bytes = 320_000_000_000*seconds
    print("Full residue bytes, write years for aligned / affine line",
          bytes_per_step, 435_593_391*bytes_per_step/annual_bytes,
          4*((N-1)//4)*bytes_per_step/annual_bytes)
    for bits in (4, 8, 20):
        squares, products = power_budget([N+1, N-39], bits)
        print("Bucket bits, slots, squares, other products",
              bits, 2*((1 << bits)-1), squares, products)


def unfold(labels, start, ratio):
    """Distribute an affine power through the alternating positions of a line."""
    if len(labels) == 1:
        return [start % labels[0]]
    modulus = prod(labels)
    even = labels[::2]
    odd = labels[1::2]
    square = ratio*ratio % modulus
    left = prod(even)
    right = prod(odd)
    result = [0]*len(labels)
    result[::2] = unfold(even, start % left, square % left)
    result[1::2] = unfold(odd, (start*ratio) % right, square % right)
    return result


def line(q, bits, a, b, width):
    """Use a reduced wheel of six. Compare shared powers and conventional tests."""
    c = pow(M*q, -1, 3)
    first, step = q*(c+3*a), q*3*b
    e = [first+step*i for i in range(width)]
    labels = [1+M*v for v in e]
    assert (1 << bits) < labels[0] < labels[-1] < (3 << bits) < q**3
    assert all(n % 12 == 5 for n in labels)
    shared = gcd(first, step)
    reduced = [v//shared for v in e]
    assert factorial(width-1) % (prod(reduced)//lcm(*reduced)) == 0
    assert lcm(*e) == shared*lcm(*reduced)
    modulus = prod(labels)
    start, ratio = powers(3, [128*first, 128*step], modulus, 4)
    values = unfold(labels, start, ratio)
    passing = [v == n-1 for v, n in zip(values, labels, strict=True)]
    assert values == [pow(3, (n-1)//2, n) for n in labels]

    bins = defaultdict(list)
    for i, exponent in enumerate(e):
        bins[exponent & -exponent].append(i)
    common = [False]*width
    for group in bins.values():
        jump = lcm(*(e[i] for i in group))
        product = prod(labels[i] for i in group)
        residue = pow(3, jump, product)
        for _ in range(7):
            residue = residue*residue % product
        for i in group:
            assert jump % e[i] == 0 and (jump//e[i]) % 2
            common[i] = residue % labels[i] == labels[i]-1

    truth = [bool(fmpz(n).is_prime()) for n in labels]
    marked = [all(int(p) % M == 1 for p, _ in fmpz(n).factor()) for n in labels]
    for flags in (passing, common):
        assert all(prime <= hit <= mark for prime, hit, mark in
                   zip(truth, flags, marked, strict=True))
        chosen = locate(flags)
        assert (chosen is not None) == any(flags)
        if chosen is not None:
            n = labels[chosen]
            assert any(verify(n, (q,), base) for base in range(2, 16)) == truth[chosen]
    return (sum(truth), sum(marked), sum(passing), sum(common), len(bins))


def controls():
    width = 8
    shrink = 4
    rng = Random(2310)
    q, bits = 2357, 31
    start = ((1 << bits)-1)//(3*M*q)+1
    draws = [line(q, bits, rng.randrange(start, 2*start),
                  rng.randint(1, start//(shrink*width)), width)
             for _ in range(256)]
    print("Random positions, primes, marks, affine hits, odd-multiple hits, bins",
          width*len(draws), *(sum(col) for col in zip(*draws, strict=True)))
    bits = 46
    aligned = []
    z = 6*shrink*width+1
    base = [z+6*i for i in range(width)]
    actual, bound = loss_bounds(width, z)
    assert actual.contains(log2(prod(base)//lcm(*base))) and actual <= bound
    for q in small_primes(67_000):
        if q < 65_537:
            continue
        c = pow(M*q, -1, 3)
        k = ((1 << bits)-1)//(3*M*q)+1
        cap = k//(shrink*width)
        g = cap//2-(cap//2-c) % 3
        a, b = (g*z-c)//3, 2*g
        assert k <= a < 2*k and 1 <= b <= cap and gcd(c+3*a, 3*b) == g
        aligned.append(line(q, bits, a, b, width))
        assert aligned[-1][-1] == 1
    print("Aligned positions, primes, marks, affine hits, odd-multiple hits, bins",
          width*len(aligned), *(sum(col) for col in zip(*aligned, strict=True)))
    # Check the interpolation divisibility on integer-valued schedules.
    checked = 0
    for degree in range(1, width):
        for _ in range(40):
            multipliers = [rng.randrange(-7, 8) for _ in range(degree)]
            values = [u*(1+2*sum(c*comb(i, j) for j, c in enumerate(multipliers)))
                      for i, u in enumerate(base)]
            for offset in (0, 2*lcm(*base)):
                numerator = sum((-1)**i*comb(degree, i)*(values[i]+offset)*
                                prod(base[j] for j in range(degree+1) if j != i)
                                for i in range(degree+1))
                assert numerator == offset*factorial(degree)*6**degree
                assert numerator % lcm(*base) == 0
                checked += 1
    print("Integer-valued interpolation checks", checked)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    controls()
    dimensions()
    print("Single-thread CPU seconds after imports", round(process_time()-start, 3))
