"""Exact parameter checks and small trace controls for the window rank bound."""

from itertools import product
from math import gcd, isqrt, prod
from time import process_time

TARGETS = (332_192_807, 337_223_773)
WORD = 2**64 - 1

# The prime factors and a root of 2 + 2^((p+1)/2) at each composite M_p.
COMPOSITES = {
    23: ((47, 178481), 5_334_691),
    37: ((223, 616318177), 44_278_164_893),
    47: ((2351, 4513, 13264529), 133_433_590_991_926),
    59: ((179951, 3203431780337), 157_599_382_726_371_973),
}


def parameters(p, order, amplitude):
    """A rank exclusion by integer inequalities, without a large matrix."""
    assert order >= 16 and order.bit_count() == 1 and amplitude >= 1
    degree = order // 4
    budget = (p - 2) // degree

    def bound(m):
        size = (m + 1) * amplitude
        b = (size - 1).bit_length()
        c = (2 * size).bit_length()
        s = budget - m - b
        if s < 1:
            return (0, m, 0, b, c)
        d = (m + 1) * s // (s + c)
        return (d, m, s, b, c)

    if budget <= 2000:
        choices = range(1, budget)
    else:
        b = (amplitude * budget - 1).bit_length()
        c = (2 * amplitude * budget).bit_length()
        n = budget - b + c + 1
        # For fixed b and c the real-valued bound peaks near this m.
        center = n - 1 - isqrt(n * c)
        choices = (center, center - 1)
    d, m, s, b, c = max(bound(m) for m in choices)
    assert 1 <= d <= m < p and s >= 1
    assert (m + 1) * amplitude <= 2**b
    assert 2 * (m + 1) * amplitude + 1 < 2**c
    assert s * (m + 1 - d) >= c * d
    assert degree * (m + s + b) + 2 <= p
    return d, m, s, b, c


def check_targets():
    expected = {
        332_192_807: (82_951_787, 82_873_475, 5_168_215, 5_147_857),
        337_223_773: (84_208_800, 84_129_898, 5_246_656, 5_226_144),
    }
    for p in TARGETS:
        limits = []
        for order in (16, 256):
            for amplitude in (1, WORD):
                values = parameters(p, order, amplitude)
                limits.append(values[0])
                print(p, order, amplitude, *values)
        assert tuple(limits) == expected[p]


def check_rank(p, numerator, denominator, d, m):
    """Find an odd (d+1)-minor of the stacked binary window matrix."""
    modulus = 2**p - 1
    size = d + 1
    # Hadamard makes this minor strictly smaller than the modulus.
    assert size**size < modulus**2
    mask = 2 ** (m + 1) - 1
    pivots = {}
    for value in (numerator, denominator):
        for i in range(p - m):
            row = (value >> i) & mask
            while row:
                bit = row.bit_length() - 1
                if bit not in pivots:
                    pivots[bit] = row
                    break
                row ^= pivots[bit]
            if len(pivots) >= size:
                return
    raise AssertionError("No odd minor of the required size")


def check_trace(p, order, trace):
    modulus = 2**p - 1
    root = trace
    degree = order // 4
    while degree > 1:
        root = (root * root - 2) % modulus
        degree //= 2
    assert root == 0
    d, m, *_ = parameters(p, order, 1)
    for denominator in (1, 2 ** (p // 3) + 1):
        assert gcd(denominator, modulus) == 1
        numerator = trace * denominator % modulus
        assert numerator * pow(denominator, -1, modulus) % modulus == trace
        check_rank(p, numerator, denominator, d, m)
    return 2


def trial_prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


def prime_traces(p):
    """Generate all roots at the tested levels from a Lucas-Lehmer trace."""
    assert trial_prime(p)
    modulus = 2**p - 1
    trace = 4
    seeds = {}
    for level in range(p, 2, -1):
        if level == 4 or (level == 8 and p >= 521):
            seeds[2**level] = trace
        trace = (trace * trace - 2) % modulus
    assert trace == 0
    for order, seed in seeds.items():
        orbit = set()
        trace = seed
        for _ in range(order // 4):
            orbit.add(trace)
            trace = (trace**3 - 3 * trace) % modulus
        assert trace == seed and len(orbit) == order // 4
        if order == 16:
            rho = 2 ** ((p + 1) // 2)
            for sign in (1, -1):
                direct = pow(2 + sign * rho, (modulus + 1) // 4, modulus)
                assert direct**2 % modulus == (2 + sign * rho) % modulus
                assert direct in orbit
        for root in orbit:
            yield order, root


def composite_traces(p):
    """Construct every quartic root by combining independent local choices."""
    factors, positive = COMPOSITES[p]
    modulus = 2**p - 1
    assert len(factors) == len(set(factors)) >= 2 and prod(factors) == modulus
    rho = 2 ** ((p + 1) // 2)
    assert positive**2 % modulus == 2 + rho
    negative = rho * pow(positive, -1, modulus) % modulus
    assert negative**2 % modulus == (2 - rho) % modulus
    terms = []
    for q in factors:
        assert trial_prime(q)
        roots = {x % q for x in (positive, -positive, negative, -negative)}
        assert len(roots) == 4
        cofactor = modulus // q
        unit = cofactor * pow(cofactor, -1, q)
        terms.append([unit * x for x in roots])
    traces = {sum(values) % modulus for values in product(*terms)}
    assert len(traces) == 4 ** len(factors)
    return traces


def controls():
    prime_checks = sum(
        check_trace(p, order, trace)
        for p in (31, 61, 127, 521, 1279)
        for order, trace in prime_traces(p)
    )
    composite_checks = sum(
        check_trace(p, 16, trace)
        for p in COMPOSITES
        for trace in composite_traces(p)
    )
    # An order-16 trace is impossible at 23, a factor of M_11.
    assert (2**11 - 1) % 23 == 0
    assert all((x**4 - 4 * x**2 + 2) % 23 for x in range(23))
    assert (prime_checks, composite_checks) == (296, 224)
    print("Rank checks at prime and composite moduli", prime_checks, composite_checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    check_targets()
    controls()
    print("CPU seconds", process_time() - start)
