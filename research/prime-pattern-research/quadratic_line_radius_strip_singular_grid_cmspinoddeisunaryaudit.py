"""Primitive-character and fixed-point checks for five adaptive supports."""

from itertools import compress, product
from math import ceil, exp, fsum, gamma, gcd, isqrt, log, log1p, pi, prod, sin, sqrt

EXTRAS = (5, 7, 11, 13)
CONDUCTOR_PRIMES = (2, 3) + EXTRAS
SMALL = prod(EXTRAS)
LIMIT = 1 << 23
K = 166_490_646


def legendre_row(p):
    squares = {a*a % p for a in range(1, p)}
    return (0,) + tuple(1 if a in squares else -1 for a in range(1, p))


ODD_ROWS = {p: legendre_row(p) for p in CONDUCTOR_PRIMES[1:]}
UNIT_SIGNS = [tuple(ODD_ROWS[p][a % p] for p in EXTRAS) for a in range(SMALL)]


def primitive_characters():
    two_parts = {
        1: (1,),
        -4: (0, 1, 0, -1),
        8: (0, 1, 0, -1, 0, -1, 0, 1),
        -8: (0, 1, 0, 1, 0, -1, 0, -1),
    }
    for initial, row in two_parts.items():
        for choices in product((False, True), repeat=len(ODD_ROWS)):
            values = row
            discriminant = initial
            for (p, local), include in zip(ODD_ROWS.items(), choices):
                if include:
                    discriminant *= p if p % 4 == 1 else -p
                    values = tuple(x*local[a % p] for a, x in enumerate(values*p))
            assert len(values) == abs(discriminant)
            yield discriminant, values


def log_at_one(d, row):
    conductor = abs(d)
    half = range(1, (conductor+1)//2)
    if d == 1:
        value = 1.0
    elif d > 0:
        total = fsum(row[a]*log(2*sin(pi*a/conductor)) for a in half if row[a])
        value = -2*total/sqrt(conductor)
    else:
        total = sum((conductor-2*a)*row[a] for a in half)
        value = pi*total/(conductor*sqrt(conductor))
    return log(value) + fsum(log1p(-row[p % conductor]/p) for p in CONDUCTOR_PRIMES)


def branch_residues():
    representatives = {}
    for a in range(7, 24*SMALL, 24):
        if gcd(a, SMALL) == 1:
            representatives.setdefault(UNIT_SIGNS[a % SMALL], a)
    assert len(representatives) == 16
    return representatives


def branch_characters(representatives):
    groups = {key: {} for key in representatives}
    total = 0
    for d, row in primitive_characters():
        total += 1
        value = log_at_one(d, row)
        for key, a in representatives.items():
            if row[a % len(row)] == 1:
                groups[key][d] = value
    assert total == 128
    assert all(len(group) == 64 for group in groups.values())
    assert len({frozenset(group) for group in groups.values()}) == 16
    return {key: fsum(group.values())/32 for key, group in groups.items()}


def wheel(representatives):
    odd = bytearray([1]) * (LIMIT//2)
    odd[0] = 0
    for p in range(3, isqrt(LIMIT)+1, 2):
        if odd[p//2]:
            start = p*p//2
            odd[start::p] = bytes(1+(len(odd)-1-start)//p)

    common = []
    good = {key: [] for key in representatives}
    universal = []
    log_modulus = []
    correction = []
    for p in compress(range(1, LIMIT, 2), odd):
        if p == 3:
            continue
        split = p % 8 in (1, 7)
        include = p % 24 in (1, 7) or p <= (65536 if split else 1024)
        if not include:
            if split:
                correction.append(log1p(2/(p*p-1)))
            continue
        log_modulus.append(log(p))
        common.append(-2*log1p(-1/p) if split else -log1p(-1/(p*p)))
        if p in EXTRAS:
            continue
        common.append(log1p(-1/(p*p)))
        key = UNIT_SIGNS[p % SMALL]
        if p % 24 == 1 and min(key) == 1:
            universal.append(log1p(-2/(p+1)))
        elif p % 24 == 7:
            good[key].append(log1p(-2/(p+1)))

    assert len(log_modulus) == 142543
    modulus = fsum(log_modulus)
    ell = ceil(modulus/log(2))
    log_x = 2*(modulus+(K-ell)*log(2))
    common_log = fsum(common)+fsum(universal)+fsum(correction)
    print("Wheel, bits, explicit correction primes", len(log_modulus), ell, len(correction))
    return log_x, {key: common_log+fsum(group) for key, group in good.items()}


def main_term():
    representatives = branch_residues()
    amplitudes = branch_characters(representatives)
    log_x, factors = wheel(representatives)
    power = 1/32
    price = 7*1024*log_x**(power-1)/gamma(power)
    terms = [price*exp(factors[key]+amplitudes[key]) for key in representatives]
    total = fsum(terms)
    tail = exp(2/(LIMIT-1))
    print("16 branches, range", min(terms), max(terms))
    print("Grid main term", total, total*tail)
    print("7997-draw main term", 7997*total, 7997*total*tail)
    assert 0 < total*tail < .000170438


SCALE = 10**32
LOW = 10_137_560*10**21
MEAN = 170_438*10**23
BETA = 2*LOW-MEAN


def power(x, n, upper=False):
    """Enclose SCALE*(1-x/SCALE)**n by monotone integer operations."""
    value = SCALE
    factor = SCALE-x
    offset = SCALE-1 if upper else 0
    while n:
        if n % 2:
            value = (value*factor+offset)//SCALE
        n //= 2
        factor = (factor*factor+offset)//SCALE
    return value


def lower_derivative(a, b, n):
    x = 2*a-MEAN
    numerator = SCALE*SCALE-(SCALE+(n-1)*x)*power(x, n-1)
    upper_h = (numerator*SCALE+x*x-1)//(x*x)
    return (n*power(b, n-1)*SCALE-2*BETA*upper_h)//(2*SCALE)


def boundary():
    boxes = 128
    step, remainder = divmod(MEAN-LOW, boxes)
    assert remainder == 0
    target = 502*SCALE//1000
    for n in (11598, 11599):
        derivative = min(lower_derivative(a, a+step, n) for a in range(LOW, MEAN, step))
        assert derivative > 0
        lower = SCALE-(power(LOW, n, True)+power(BETA, n, True)+1)//2
        upper = SCALE-(power(LOW, n)+power(BETA, n))//2
        print("Draws, derivative lower, endpoints in units of 1e-32", n,
              derivative/SCALE, lower, upper)
        if n == 11598:
            assert upper < target
        else:
            assert lower > target


if __name__ == "__main__":
    main_term()
    boundary()
