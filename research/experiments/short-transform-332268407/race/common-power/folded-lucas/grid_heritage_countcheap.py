"""Check the odd-period cancellation on the 127 grid and reduced inputs."""
from math import ceil, exp, log
from time import process_time

import gmpy2 as g
from flint import ctx, fmpz

from grid_heritage_binary import H, L, P
from suffix import schedule


def chi(u):
    return (0, 1, -1)[u % 3]


def first_return(n, multiplier):
    residue = multiplier
    for d in range(1, n):
        if residue == 1:
            return d
        residue = residue * multiplier % n
    raise AssertionError(n)


def abel_by_powers(c, b, labels, largest_period):
    """Compute the finite Abel sum using raw powers, without the period table."""
    # Test periods are small. Truncate where the omitted tail is below 1e-9.
    delta = 1 / (32 * largest_period)
    r = exp(-delta)
    steps = ceil(log(2e9 * len(labels) / (1 - r)) / delta)
    bases = [pow(3, c << b, n) for n in labels]
    residues = [1] * len(labels)
    total = 0.0
    for u in range(1, steps + 1):
        hits = 0
        for i, n in enumerate(labels):
            x = residues[i] * bases[i] % n
            residues[i] = x
            hits += (x*x % n == 1) - (x == 1)
        total += chi(u) * hits * exp(-u*delta)
    return 1.5 * (-1)**(b+1) * total, steps


def abel_at_one(b, periods):
    """One period of the raw weighted coefficients gives the Abel limit."""
    result = 0
    for d in periods:
        weights = [chi(d*k) * (1 + ((d*k) % 2 == 0)) for k in range(1, 7)]
        assert sum(weights) == 0
        result -= sum(k*w for k, w in enumerate(weights, 1))
    return (-1)**b * result / 4


def dirichlet(b, periods, s):
    """Normalize the odd and even multiples independently by their L-factors."""
    answer = 0j
    for d in periods:
        # Terms at d times odd multiples have character series (1+2^-s)L.
        # Terms at d times even multiples have character series -2^-s L.
        odd = 1 + 2**s * (d % 2 == 0)
        even = 1 + 2**s
        answer += chi(d) * d**(-s) * (odd*(1+2**(-s)) - even*2**(-s))
    return (-1)**b * answer / (1 + 2**s)


def controls():
    panels = positions = primes = cancelled = powers = 0
    elapsed = direct = 0.0
    for c in (7, 13, 19, 31, 37, 43, 61, 67, 73, 97, 103, 109, P):
        for top in range(4, 17, 2):
            if c << top > 1_000_000:
                break
            b = (top + c.bit_length() - 1) // 2
            if b >= top or c >= 1 << (b + 1):
                continue
            js = list(range(b + 1 + (b+1) % 2, top+1, 2))
            labels = [1 + (c << j) for j in js]
            assert all(n < (1 << (2*(b+1))) for n in labels)
            expected = [j for j, n in zip(js, labels) if fmpz(n).is_prime()]
            start = process_time()
            proved = [j for j, n in zip(js, labels) if pow(3, (n-1)//2, n) == n-1]
            direct += process_time()-start
            assert proved == expected
            periods = [first_return(n, pow(3, c << b, n)) for n in labels]
            for d, j in zip(periods, js):
                if j in expected:
                    assert d == 1 << (j-b)
                else:
                    assert d % 2 == 1
                cancelled += d % 3 == 0
            assert abel_at_one(b, periods) == len(expected)
            for s in (2, 2.5+1j, 0, 0.25j, -0.5):
                value = dirichlet(b, periods, s)
                assert abs(value - sum(2**(-(j-b)*s) for j in expected)) < 1e-10
            low = js[0]
            mask = dirichlet(b, periods, -0.5) / 2**((low-b)/2)
            assert round(mask.real) == sum(1 << ((j-low)//2) for j in expected)
            start = process_time()
            approx, steps = abel_by_powers(c, b, labels, 1 << (top-b))
            elapsed += process_time()-start
            assert abs(approx-len(expected)) < 0.01
            panels += 1
            positions += len(labels)
            primes += len(expected)
            powers += steps * len(labels)
    assert (panels, positions, primes, cancelled) == (57, 101, 31, 57)
    print("Panels, positions, prime occurrences, periods divisible by three", panels, positions, primes, cancelled)
    print("Raw phase updates and CPU seconds, direct CPU seconds", powers, elapsed, direct)


def locator(js):
    width = H-L
    theta = log(1.5)/width
    # Simulate rounding to the nearest multiple of 2^-28.
    value = sum(exp(-(j-L)*theta) for j in js)
    rounded = round(value*2**28)/2**28
    if rounded < 0.5:
        return None
    if rounded > 7/6:
        return "multiple"
    return L+1 + 2*round((-log(rounded)/theta-1)/2)


def full():
    a, depth = schedule(H-1, P.bit_length())
    h = 4*a - (H-1)
    assert (1 << h) >= 64 * P**(2*depth+1)
    assert depth*(h-15) >= a-h+9
    assert 2*a < L+1 < 3*a < H
    assert (L+1)//3-2 > h and H-1-3*a > 2
    assert a-1 == 116_612_736 and H-L == 1 << 27
    print("Threshold, descent depth, h, latest phase exponent", a-1, depth, h, H-1-(a-1))
    first = L+1
    last = H-1
    product = g.primorial(689_261)
    assert g.gcd(product, 1 + P*g.powmod(2, last, product)) == 1
    assert 2**-29 < (2/3)*log(1.5)/(H-L)
    positions = [first, first+2, L+(1 << 26)-1, last-2, last]
    assert locator([]) is None
    for j in positions:
        assert locator([j]) == j
        for k in positions:
            if k != j:
                assert locator([j, k]) == "multiple"
    print("Synthetic locator examples", 1 + len(positions)**2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    full()
    controls()
