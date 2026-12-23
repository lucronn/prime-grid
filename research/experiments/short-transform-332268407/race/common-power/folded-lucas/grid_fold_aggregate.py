"""A low-product test before completing the last shared square."""

from math import gcd, lcm
from random import Random

from flint import fmpz

from proth_binary_interval import LIMIT, POWER, offset


def targets(n, a, radix, factor):
    """At most two possible integer quotients at a successful terminal state."""
    cube = a**3
    residue = radix**2 * pow(n, -1, cube) % cube
    # Replacing the factor by its leading 160 bits avoids a long division.
    shift = max(0, factor.bit_length()-160)
    center = ((a*radix) >> shift)//(factor >> shift)
    assert abs(center*n-radix**2) < n
    low = center - (4*cube)//3 - 1
    high = center + cube//3 + 1
    first = low + (residue-low) % cube
    values = list(range(first, high+1, cube))
    assert len(values) <= 2
    return values


def project(y, a, h, d, g, bits):
    """Only the low square and the low part of one product enter the test."""
    assert 0 < bits <= g < d
    square = y**2 % (1 << (2*d+bits))
    low = square % (1 << d)
    product = h*low % (1 << (d+bits-g))
    quotient = (a*(square >> d) - (product << g)) >> d
    return (a**3 * quotient) % (1 << bits)


def complete(y, a, radix, factor):
    """Both reductions use Euclidean division; the second input can be negative."""
    z = y*y
    for _ in range(2):
        high, low = divmod(z, radix)
        z = a*high - factor*low
    return z


def controls():
    rng = Random(9138)
    sizes = (8, 16, 32, 64)
    passes = [0]*len(sizes)
    labels = primes = states = hits = 0
    for size in (2, 4, 8):
        bound = offset(size-1)
        h = lcm(*(i for i in range(1, bound+1) if i % 6 in (1, 5)))**2
        m = (h.bit_length() + 2*bound.bit_length() + 147) | 1
        d0 = (m+h.bit_length()+2*bound.bit_length()+3)//2
        g = m-d0
        factor = h << g
        for t in range(32):
            d = d0+2*t
            radix = 1 << d
            layer = radix*factor
            for j in range(size):
                a = offset(j)
                n = 1+layer//a
                assert 3*a*a*layer < radix*radix and 3*a < radix
                scale = radix**2*pow(a*a, -1, n) % n
                words = targets(n, a, radix, factor)
                previous = pow(3, layer//4, n)*scale % n
                prime = bool(fmpz(n).is_prime())
                assert prime == (pow(3, (n-1)//2, n) == n-1)
                labels += 1
                primes += prime
                samples = [previous, previous+n, previous-n]
                samples.extend(rng.randrange(1, n) for _ in range(48))
                for idx, y in enumerate(samples):
                    x = complete(y, a, radix, factor)
                    assert -4*layer < 3*x < layer and x % a == 0
                    delta = a*a*x + radix**2
                    success = delta % n == 0
                    assert success == ((y*y + scale**2) % n == 0)
                    if idx < 3:
                        assert success == prime
                    if success:
                        assert delta//n in words
                    hits += success
                    states += 1
                    for i, bits in enumerate(sizes):
                        low = project(y, a, h, d, g, bits)
                        assert low == delta % (1 << bits)
                        admitted = any((q-low) % (1 << bits) == 0 for q in words)
                        assert admitted or not success
                        passes[i] += admitted
    print("Scaled labels, primes, states, successes", labels, primes, states, hits)
    print("Admissions by retained bits", list(zip(sizes, passes)))


def full_bounds():
    d = 166_096_448
    g = POWER-d
    assert g == 20_867_753
    assert 3*LIMIT**2 < 2**(2*d-332192842)
    assert 3*LIMIT < 2**d
    # C >= 2^(332192841-d). A B_t/C is largest on layer 31.
    assert 26 + 2*d + 62 - 332192841 == 143
    assert 2**143 < 2**159
    upper = 332_192_904
    factors = (upper-1)//25
    assert 2*factors < LIMIT and gcd(LIMIT, 6) == 1
    assert g - factors - 4 > 7_500_000
    print("Shared bits, distinct-prime upper bound, density exponent", g, factors, g-factors-4)
    for bits in (64, g):
        print("Retained bits, maximum square and shared product widths",
              bits, 2*(d+62)+bits, d+62+bits-g)


if __name__ == "__main__":
    full_bounds()
    controls()
