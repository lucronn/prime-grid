"""Standalone integer and rational certificate for the two-slope radius schedule."""

from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial, isqrt, prod


W = 2**23
B = 2**20
K = 83_048_208
LEVEL = 41_146_000
PAIR = Q(3, 2*10**12)
TRIPLE = Q(3897, 10**21)
MEAN = Q(87, 100)
SCALE = 10**42


def decimal_floor(x, places=12):
    scale = 10**places
    integer, fraction = divmod(x*scale//1, scale)
    return f"{integer}.{fraction:0{places}d}"


def log_bounds(x):
    """Positive logarithm series in (x−1)/(x+1), for 1 ≤ x ≤ 2."""
    assert 1 <= x <= 2
    v = (x-1)/(x+1)
    count = 36
    lower = 2*sum(v**(2*i+1)/(2*i+1) for i in range(count))
    upper = lower+2*v**(2*count+1)/((2*count+1)*(1-v*v))
    return lower, upper


def small_atan(x):
    count = 24
    lower = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(count))
    return lower, lower+x**(2*count+1)/(2*count+1)


def wheel_constant():
    # Product endpoints are rounded outwards at each prime.
    sieve = bytearray(b"\x01")*(B+1)
    for p in range(2, isqrt(B)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((B-p*p)//p+1)
    low = high = SCALE
    count = 0
    for p in range(3, B, 2):
        if sieve[p] and p % 8 in (1, 7):
            low = low*(p+1)//(p-1)
            high = (high*(p+1)+p-2)//(p-1)
            count += 1
    assert count == 41_003
    a, b = small_atan(Q(1, 5))
    c, d = small_atan(Q(1, 239))
    pi_lower, pi_upper = 16*a-4*d, 16*b-4*c
    # atanh(1/sqrt(2))/sqrt(2) with a geometric remainder.
    ell = sum(Q(1, (2*i+1)*2**(i+1)) for i in range(100))
    ell_upper = ell+Q(1, 201*2**100)
    lower = pi_lower**2*low/(4*SCALE*ell_upper)
    upper = pi_upper**2*high/(4*SCALE*ell)
    assert Q("24.69559772896266") < lower < upper < Q("24.69559772896267")
    print("Wheel split count and constant", count, decimal_floor(lower, 17))
    return ell, ell_upper


def exceptional_mass(log_two):
    cutoff = 2**25
    factors = (67, 751, 3301)
    assert prod(factors) == 2*K+1
    assert all(p % d for p in factors for d in range(2, isqrt(p)+1))
    mass = Q()
    tested = 0
    for mask in range(1, 8):
        order = prod(p for i, p in enumerate(factors) if mask >> i & 1)
        for candidate in range(2*order+1, cutoff+1, 2*order):
            if candidate % 8 in (1, 7):
                assert pow(2, order, candidate) != 1
                tested += 1
        k = order//25
        ratio = 1+Q(2*order*k, cutoff)
        shift = 0
        while ratio > 2:
            ratio /= 2
            shift += 1
        upper_log = shift*log_two+log_bounds(ratio)[1]
        mass += min(Q(k, cutoff), Q(1, cutoff)+upper_log/(2*order))
    assert mass < Q(".00003714")
    print("Small order candidates, exceptional mass ceiling scaled by 1e8",
          tested, 1+mass*10**8//1)


def finite_coefficients():
    limit = 2047
    ideal = [0]*(limit+1)
    for m in range(1, limit+1, 2):
        for n in range(m, limit+1, 2*m):
            ideal[n] += 1 if m % 8 in (1, 7) else -1
    assert min(ideal) == 0
    convolved = [0]*(limit+1)
    for d in range(1, limit+1, 2):
        for e in range(1, limit//d+1, 2):
            convolved[d*e] += ideal[d]*ideal[e]
    cubic = [0]*(limit+1)
    for d in range(1, limit+1, 2):
        for e in range(1, limit//d+1, 2):
            cubic[d*e] += convolved[d]*ideal[e]
    masses, triple_masses = defaultdict(Q), defaultdict(Q)
    bounds, triple_bounds = {}, {}
    for n in range(1, limit+1, 2):
        remaining, expected, radical = n, 1, 1
        keep, local = True, Q(1)
        third, local_three = 1, Q(1)
        p = 3
        while remaining > 1:
            if p*p > remaining:
                p = remaining
            exponent = 0
            while remaining % p == 0:
                remaining //= p
                exponent += 1
            if exponent:
                split = p % 8 in (1, 7)
                if split:
                    expected *= comb(exponent+3, 3)
                    third *= comb(exponent+5, 5)
                else:
                    expected *= 0 if exponent % 2 else 1+exponent//2
                    third *= 0 if exponent % 2 else comb(exponent//2+2, 2)
                if split and p > 7 and p != 17:
                    radical *= p
                    local *= Q(4, p-4)
                    local_three *= Q(6, p-6)
                else:
                    keep = False
            p += 2
        assert convolved[n] == expected and cubic[n] == third
        if keep:
            masses[radical] += Q(convolved[n], n)
            bounds[radical] = local
            triple_masses[radical] += Q(cubic[n], n)
            triple_bounds[radical] = local_three
    assert all(masses[k] <= bounds[k] for k in masses)
    assert all(triple_masses[k] <= triple_bounds[k] for k in triple_masses)
    assert masses[23] > Q(4, 23) and triple_masses[23] > Q(6, 23)
    print("Odd convolution coefficients and surviving radicals", (limit+1)//2, len(masses))


def pair_cap():
    lower_log, upper_log = log_bounds(Q(2))
    ell, ell_upper = wheel_constant()
    exceptional_mass(upper_log)
    x = Q(".00003714")*2*B/(B-1)
    exp_upper = sum(x**i/factorial(i) for i in range(7))+x**7/factorial(7)/(1-x/8)
    removed = ell_upper*Q("24.69559772896267")*exp_upper/2
    coefficient = ell/2-Q(1, B)
    triangle = coefficient**2*((LEVEL-40)*lower_log)**2/2
    normalization = triangle/removed**2
    cube = (coefficient*(LEVEL-60)*lower_log/removed)**3/6
    assert 1+LEVEL*upper_log < 2**25
    print("Deletion upper, G lower, reciprocal upper × 1e12 (last digit rounded up)")
    print(decimal_floor(removed+Q(1, 10**12)), decimal_floor(normalization),
          decimal_floor((1/normalization+Q(1, 2**570))*10**12+Q(1, 10**12)))
    print("G3 lower and reciprocal upper × 1e18", decimal_floor(cube, 4),
          decimal_floor((1/cube+Q(1, 2**470))*10**18+Q(1, 10**12)))
    for r in (12, 13, 14):
        bits = K-755_450-2*r-10
        error_bits = bits-2*LEVEL-6*25
        triple_bits = bits-2*LEVEL-10*25
        assert error_bits >= 570 and 1/normalization+Q(1, 2**error_bits) < PAIR
        assert triple_bits >= 470 and 1/cube+Q(1, 2**triple_bits) < TRIPLE
        assert 4*2**r < B and LEVEL < 4*K-17
        print("Width, seed bits, endpoint exponents", 2**r, bits, -error_bits, -triple_bits)


def survival(base, steps):
    """Outward rounding after every operation on a 42-decimal integer grid."""
    assert 0 < base < 1 and steps >= 0
    lo = base*SCALE//1
    hi = -((-base*SCALE)//1)
    left = right = SCALE
    while steps:
        if steps & 1:
            left = left*lo//SCALE
            right = (right*hi+SCALE-1)//SCALE
        steps //= 2
        lo = lo*lo//SCALE
        hi = (hi*hi+SCALE-1)//SCALE
    return Q(left, SCALE), Q(right, SCALE)


def floor_bounds(n, batches, mode, mean=MEAN):
    beta = comb(n, 2)*PAIR
    expected = mean*n/W
    base = 1-expected+(2 if mode == "parity" else 1)*beta
    low, high = survival(base, batches)
    debit = Q(batches*n, 2500*W)
    if mode in ("scalar", "priority", "triple") and batches >= 2:
        loss = comb(batches, 2)*beta**2/12
        if mode == "triple":
            loss = comb(batches, 2)*beta*comb(n, 3)*TRIPLE
        a = b = Q(1)
        if mode in ("priority", "triple"):
            a, b = survival(1-expected+2*beta, batches-2)
        low += loss*a
        high += loss*b
    return 1-high-debit, 1-low-debit


def reached(interval):
    lo, hi = interval
    assert lo >= Q(1, 2) or hi < Q(1, 2)
    return lo >= Q(1, 2)


def crossing(lo, hi, success):
    assert not success(lo) and success(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if success(mid):
            hi = mid
        else:
            lo = mid
    return hi


def budgets(n, batches, parity):
    square = Q(66_899_224, 10**10)
    calls = batches+(n.bit_length()-1 if parity else 0)
    seconds = 290*86400-Q(n*batches, 1000)
    return tuple((seconds-2*((4*K-1)*square+2*K*doubling))//calls
                 for doubling in (0, Q(1, 1000), square))


def schedules():
    for n in (4096, 8192, 16384):
        batches = W//n
        beta = comb(n, 2)*PAIR
        # Certify the false-singleton derivative up through the full schedule,
        # including every mean in the critical-mean bracket below.
        h = 1-Q(95, 100)*n/W+2*beta/3
        assert (2*(1-batches*beta/6)*survival(h, batches-1)[0]
                > 1-survival(h, batches)[0])
        assert 2*n < 65537 and len({t*t % 65537 for t in range(1, 2*n, 2)}) == n
        assert 12*comb(n, 3)*TRIPLE < beta
        for mode in ("list", "scalar", "priority", "triple", "parity"):
            end = 2*batches if mode == "parity" else batches
            a = MEAN*n/W-(2 if mode == "parity" else 1)*beta
            assert a*survival(1-a, end-1)[0] > Q(n, 2500*W)+end*beta**2/12
            lo, hi = floor_bounds(n, batches, mode)
            assert decimal_floor(lo) == decimal_floor(hi)
            first = crossing(0, end, lambda m: reached(floor_bounds(n, m, mode)))
            if mode == "triple":
                assert first == {4096: 1683, 8192: 868, 16384: 463}[n]
            print(n, mode, decimal_floor(lo), first, n*first,
                  decimal_floor(floor_bounds(n, first-1, mode)[0]),
                  decimal_floor(floor_bounds(n, first, mode)[0]),
                  budgets(n, first, mode == "parity"))
            if n == 8192:
                unit = 10**18
                threshold = crossing(65*unit//100, 95*unit//100, lambda i:
                                     reached(floor_bounds(n, batches, mode, Q(i, unit))))
                print("Critical mean × 1e18 bracket", threshold-1, threshold)


if __name__ == "__main__":
    finite_coefficients()
    pair_cap()
    schedules()
