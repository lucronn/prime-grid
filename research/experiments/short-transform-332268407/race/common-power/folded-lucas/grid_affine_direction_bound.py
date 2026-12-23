"""Check exponents and the two-point identities for the affine grid."""
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, isqrt, prod

from flint import arb, ctx

from grid_affine_sign_bounds import (BITS, K_BITS, LEAVES, MAX_B, MAX_R, MIN_R,
                                     N, PREFIX, SIGNS, W, WHEEL_BITS, WIDTH)


def ledger():
    threshold = 100_000_000
    min_c = (LEAVES-PREFIX)*(BITS-1)
    min_b = MIN_R+WHEEL_BITS-1
    min_step = (4*W).bit_length()-1 + LEAVES*(BITS-1)
    gaps = N+1-min_step-min_b+1  # include zero
    assert (min_c, min_b, gaps) == (108_606_918, 220_818_241, 642_379)
    partitions = 7_041_433
    assert SIGNS*arb(3).log() < partitions*arb(2).log()
    min_l = N//2+1-MAX_R
    min_z = (N-MAX_R)//2+1
    assert min_l >= 54_620_501 and min_z >= 110_358_453
    volume = N+4-threshold  # log2(LZ) < volume
    assert 1+volume*arb(2).log() < 2**28

    tau = 9_800_000
    assert W == 9_699_690 and 10+LEAVES-PREFIX+2*SIGNS+gaps < tau
    low_t = 20_000_000
    high_t = low_t+BITS
    bad_gcd = 48_000_000
    assert min_c-bad_gcd > high_t
    roots = 40_000
    assert (BITS-1)*roots > high_t and bad_gcd+high_t < min_z
    small_h = tau+high_t-min_l
    exceptional = 2*tau-bad_gcd
    assert max(small_h, exceptional) < -24_000_000
    # tau(u) <= 32^65536 u^(1/16), plus the Fourier and logarithm factors.
    assert all((e+1)**16 <= 32**16 * 2**e for e in range(33))
    assert 34**16 < 2*33**16  # subsequent ratios only decrease
    fourier = 4+2*5*65536+2*28
    assert 8*(fourier+2*high_t) < 3*min_z
    # Charge 32 for orientations, 32 for each rectangle bound, 2^28
    # for the divisor harmonic sum and a factor four to include exceptions.
    per_gap = 5+5+28+2+roots-low_t
    assert per_gap <= -19_959_950
    exponent = partitions+gaps+volume-19_959_950+4-min_b
    assert exponent == -901_561
    start_bits = K_BITS-MAX_B
    room = start_bits-(WIDTH.bit_length()-1)
    assert start_bits == 421_518 and room == 421_492
    assert max(exponent, 400_000+80-room)+1 <= -21_411
    print("log2 upper bounds for partitions, gaps, LZ, exceptional probability",
          partitions, gaps, volume, exponent)
    print("Conditional start bits, minus position bits", start_bits, room)


def points(power, q, screen):
    step = 8*q
    base = 1+step//2
    bound = 1 << power
    rows = defaultdict(list)
    for x in range(1, isqrt(3*bound)+1, 2):
        for y in range(2, isqrt(3*bound-x*x)+1, 4):
            norm = x*x+y*y
            if bound < norm < 3*bound and norm % step == base and gcd(norm, screen) == 1:
                rows[(norm-base)//step].append((x, y))
    return rows


def check_pair(v, w, gap, primes, c):
    """Match a determinant with independent signs and verify the reductions."""
    x, y = v
    r, s = w
    radius = prod(primes)
    same = gcd(radius, x-r, y-s)
    opposite = gcd(radius, x+r, y+s)
    common = gcd(radius, x*s-y*r)
    assert same*opposite == common and gcd(same, opposite) == 1
    if same < opposite:
        r, s = -r, -s
        same, opposite = opposite, same
    a1, a2 = (x-r)//same, (y-s)//same
    b1, b2 = (x+r)//opposite, (y+s)//opposite
    if abs(a1) > abs(a2):
        a1, a2, b1, b2 = a2, a1, b2, b1
    if a2 < 0:
        a1, a2, b1, b2 = -a1, -a2, -b1, -b2
    value = 8*c*radius*(radius//common)*gap
    assert a1*b1+a2*b2 == value
    g = gcd(a1, a2)
    alpha, h = a1//g, a2//g
    assert abs(alpha) <= h and h >= 1
    if gap == 0:
        j, rem = divmod(b1, h)
        assert not rem and j and b2 == -alpha*j
    else:
        g0 = gcd(value//g, h)
        reduced = h//g0
        assert b1 % g0 == 0 and gcd(value//g//g0, reduced) == 1
        assert (alpha*(b1//g0)-value//g//g0) % reduced == 0
        if g*h % c == 0:
            return "exception"
        j = b1*pow(h, -1, c) % c
    assert (alpha**2+h**2)*((same*g)**2+(opposite*j)**2) % c == 4 % c
    return "equal" if gap == 0 else "different"


def controls(power, prefix, wheel, c):
    q = prod(prefix)*c
    screen = prod(wheel)
    stride = prod(prefix)*screen**2
    groups = defaultdict(list)
    for label, pairs in points(power, q, screen).items():
        groups[label % stride].extend((label, pair) for pair in pairs)
    counts = Counter()
    for bucket in groups.values():
        for (a, v), (b, w) in combinations(sorted(bucket), 2):
            assert (b-a) % stride == 0
            outcome = check_pair(w, v, (b-a)//stride, prefix+wheel, c)
            counts[outcome] += 1
    assert counts["equal"] and counts["different"]
    print("Power, occupied residues, points, pair reductions",
          power, len(groups), sum(map(len, groups.values())), dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    ledger()
    controls(17, (3,), (5,), 7)
    controls(20, (3,), (5, 7), 11)
