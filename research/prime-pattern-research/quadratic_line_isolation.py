"""Independent finite collision certificate and first-interval isolation."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, gcd, prod
from time import process_time

from flint import ctx, fmpz

from quadratic_line_rank import rank
from quadratic_line_start import K_BITS
from quadratic_line_supply import errors
from quadratic_line_window import RAW

WHEEL_MASS = Q("2.042727")
WHEEL_ROOTS = 3_957_718+4*(455_472+455_836)
SMALL = ((7, 1), (17, 4), (31, 4), (47, 4))
MODULUS = 2*prod(p for p, _ in SMALL)
LIMIT = 2**36
HIDDEN = 184_683_593_729


def primes(limit):
    known = [2]
    for n in range(3, limit+1, 2):
        for p in known:
            if p*p > n:
                known.append(n)
                break
            if n % p == 0:
                break
    return known


def log_bounds(x):
    t = (x-1)/(x+1)
    lower = sum(2*t**i/i for i in range(1, 61, 2))
    return lower, lower+2*t**61/(61*(1-t*t))


def verify_prime():
    q = HIDDEN
    assert int(fmpz(q).is_prime()) == 1 and q > LIMIT
    assert q == 43*2**32+1 and pow(3, 43 << 31, q) == q-1
    k = pow(2, K_BITS, q)
    a, den = 2*k*k-1, 2*(k+1)**2-1
    assert gcd(a*den, q) == 1
    roots = (35145259092, 69594928842, 115088664887, 149538334637)
    # Check the quartic directly, not via the lifted sixteenth roots of unity.
    radius = k*k+(k+1)**2
    for c in roots:
        assert (4*radius*c*c-2*c**4-den*den) % q == 0
        assert gcd(8*c*(radius-c*c), q) == 1
    return RAW//(q*LIMIT)


def prefix(ps):
    total = Q()
    survival = Q(1)
    classes = 0
    for p in ps:
        if p == 2:
            continue
        k = 1
        for digit in bin(K_BITS)[2:]:
            k = (k*k << int(digit)) % p
        assert (2*k*k-1) % p
        weight = 1 if (2*(k+1)**2-1) % p == 0 else 4*int(p % 16 in (1, 15))
        if weight:
            total += Q(weight, p)
            survival *= Q(p-weight, p)
            classes += weight
    assert classes == 6526
    scale = 10**14
    return (Q(int(total*scale), scale), Q(int(total*scale)+1, scale),
            Q(int(survival*scale), scale), classes)


def collision(ps):
    length = verify_prime()
    lo, hi, density, classes = prefix(ps)
    ln2 = log_bounds(Q(2))[0]
    tail = 2/(32*ln2)+2*log_bounds(Q(32, 23))[1]
    gcd_count = 2*3_610_184+6_643_856
    assert 2*LIMIT/(32*ln2)+gcd_count < 2**33 and tail < Q("0.751")
    extra = Q("0.058664890")+Q(6_643_856-6_283_258, 2**28)+2*Q("0.00003714")
    x = WHEEL_MASS+Q("0.751")+extra-lo
    eta = Q(1, 16384)
    for degrees in ((11, 10, 9, 6), (11, 10, 9, 6, 3, 0), (13, 12, 9, 6, 5, 2)):
        assert all((i+d) % 2 == 1 for i, d in enumerate(degrees))
        order = len(degrees)-1
        # Lower bound even elementary sums by subtracting all repeated pairs.
        base = Q(1)
        cost = 0
        loss = Q()
        for i, degree in enumerate(degrees):
            term = x**i/factorial(i)
            cost += comb(2**33, i)*errors(classes, degree)
            loss += term*hi**(degree+1)/factorial(degree+1)
            if i == 0:
                continue
            base += (-1)**i*term
            if i % 2 == 0:
                base -= comb(i, 2)*eta*x**(i-1)/factorial(i)
        # Odd Taylor polynomials through five decrease, including the corrections.
        assert base > 0
        main = density*base-loss
        bounds = [main-Q(cost, h) for h in (2**174, 2**178, length, 2**216)]
        print("Degrees, endpoint bits, lower fractions at 174, 178, actual, 216",
              degrees, cost.bit_length(), *map(float, bounds))
        if order == 3:
            assert bounds[0] > Q("0.03085663") and bounds[-1] > Q("0.03142008")
            assert 4*length*bounds[2] > 2**175
            print("Independent BT cap, actual forced length, guaranteed composites",
                  float(tail), length, int(4*length*bounds[2]))


def step_bounds(ps):
    small_product = prod(Q(p-n, p) for p, n in SMALL)
    small_mass = sum(Q(n, p) for p, n in SMALL)
    error = prod(1+n for _, n in SMALL)
    assert error == 250 and MODULUS == 346766
    rho = Q("0.12652981")/Q("1.03844718")
    remaining = WHEEL_MASS-small_mass
    upper = rho/small_product
    assert remaining < Q("1.46")
    analytic = Q(8, 59**2)+Q(1, 2*59)+Q(1, 7207*7206)
    direct = sum(Q(4, p*(p-4)) for p in ps if 47 < p <= 4096 and p % 16 in (1, 15))
    direct += Q(4, 4096-4)+Q(1, 7207*7206)
    # For nonnegative weights, product(1+w)-1 <= sum(w)/(1-sum(w)).
    assert direct < analytic < Q("0.011")
    print("Residual mass, wheel fraction, tail product cap, two distortion sums",
          *map(float, (remaining, rho, upper, analytic, direct)))
    for bits in (25, 24, 23):
        width = 2**bits
        possible = (RAW-1)//(2*width)//MODULUS
        endpoint = Q(errors(WHEEL_ROOTS, 8), possible)
        bounds = []
        for inflation in (analytic, direct):
            avg = small_product+Q(error, width)+inflation/(1-inflation)
            occupancy = Q(1, width)+upper*avg+remaining**9/factorial(9)+endpoint
            assert occupancy < Q(1, 8)
            bounds.append(occupancy)
        other = 2**26-width
        strikes = (width+1)*WHEEL_MASS+WHEEL_ROOTS
        spare = 145_000_000-strikes
        later = other*(WHEEL_MASS+Q(WHEEL_ROOTS, RAW))
        assert spare > later
        # The remaining scans are independent. Apply the original one-sided bound to each.
        widths = [2**25, 2**24, 2**23, 2**23]
        widths.remove(width)
        z = Q("0.121860")
        capacity_loss = Q()
        for w in widths:
            variance = w*z*(1-z)
            capacity_loss += variance/(variance+(w//8-w*z)**2)
        success = 1-later/spare-capacity_loss
        assert success > 0
        print("Width bits, step count bits, endpoint, occupancy bounds, feasible fraction,",
              "strike limit, continuation margin", bits, possible.bit_length(),
              *map(float, (endpoint, *bounds, 1-8*bounds[0], strikes, success)))


def miniature():
    n = 256
    cases = caps = pairs = empty = 0
    for count in (1, 2):
        wheel = [(3, 1)]+[(p, count) for p in (5, 7, 11, 13)]
        keep = {i for i in range(n) if all(i % p >= v for p, v in wheel)}
        indicator = sum(1 << i for i in keep)
        for width in (2, 4, 8):
            fixed = [sum(1 << ((i+j) % n) for j in range(width)) for i in range(n)]
            assert rank(fixed) == n-width+1
            queries = []
            for x in sorted(keep):
                direction = 1 if x < n//2 else -1
                found = False
                for size in range(1, (n-1)//(2*width)+1, 2):
                    step = size*direction
                    if (x+width*step) % 3 or size % 5 == 0:
                        continue
                    segment = [x+i*step for i in range(width+1)]
                    assert min(segment) >= 0 and max(segment) < n
                    for p, v in wheel:
                        hits = sum(i % p < v for i in segment)
                        assert hits <= (Q(width+1, p)+1)*v
                    left = sum(1 << i for i in segment[:-1]) & indicator
                    right = sum(1 << i for i in segment[1:]) & indicator
                    assert left ^ right == 1 << x
                    empty += right == 0
                    caps += left.bit_count() <= width//2
                    queries.extend((left, right))
                    pairs += 1
                    found = True
                assert found
            assert rank(queries) == len(keep)
            cases += len(keep)
    print("Synthetic slot cases, adjacent pairs, half capacity, free empty", cases, pairs, caps, empty)


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    ps = primes(65536)
    assert len(ps) == 6542
    collision(ps)
    step_bounds(ps)
    miniature()
    print("CPU excluding imports", process_time()-begin)
