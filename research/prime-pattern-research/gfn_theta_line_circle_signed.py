"""Exact short packets for positive-line inverse pairs and signed circle counts."""

from itertools import product
from math import gcd, isqrt, prod

from structure import primes_through


def chi(d):
    return 2-d % 4


def leading(x, bits):
    shift = x.bit_length()-1-bits
    return x >> shift if shift >= 0 else x << -shift


def shifted_exponent(e):
    return e.bit_length()-1+int(leading(e, 1) == 3)


def binary_index(d, e, m, width):
    """Use only exponents and the leading 1+width+1 bits of d,e."""
    level = d.bit_length()+e.bit_length()-2-m
    if not -1 <= level <= width+1:
        return None
    bits = width+1
    product = leading(d, bits)*leading(e, bits)
    scale = 1 << (2*bits-level)
    cap = 3*(1 << width)-2
    if product > cap*scale+3*scale//8:
        return None
    # First feasible k=1+3i at least x0-3/8, using a signed ceiling.
    return -((scale+3*scale//8-product)//(3*scale))


def ternary_index(level, a, b, constant, modulus, count):
    """Shift the second exponent cell and use pre-scaled ternary tags."""
    if not -1 <= level <= count.bit_length():
        return None
    index = (2*a+b+3*a*b-constant) % modulus
    if level == count.bit_length() and index < count//2:
        return None
    return index if index < count else None


def tag(d, e, shift, h, count, first):
    """Sum of unary functions on a product congruent to one modulo 2^shift."""
    z = pow(d, -1, count << shift)
    left = chi(d)*(-d*(z >> shift)-h*first)
    right = chi(e)*pow(e, -1, count)*(e >> shift)
    return (left+right)*pow(3*h, -1, count) % count


def circle(n):
    count = 0
    for x in range(1, isqrt(n)+1, 2):
        y = isqrt(n-x*x)
        count += y > 0 and y % 2 == 0 and x*x+y*y == n
    return count


def small_first(H, low, count):
    """Same inverse as parity, selecting the smaller divisor."""
    largest = 3*count-2
    values = low.copy()
    for d in range(largest+1, isqrt(1+H*largest)+1, 2):
        if gcd(d, H) != 1:
            continue
        k = -pow(H, -1, d) % d
        if k % 3 == 1 and k <= largest and d*d <= 1+H*k:
            values[(k-1)//3] += chi(d)
    return values


def weighted(counts, stride=1):
    block = counts[::stride]
    return sum(i*v for i, v in enumerate(block)) % len(block)


def controls(width, shift, primorial, w, seen):
    count = 1 << width
    largest = 3*count-2
    h = primorial*w
    H = h << shift
    m = H.bit_length()-1
    assert H % 3 == 1 and shift >= width
    assert (H-(1 << m))*8*count < 1 << m and H > largest**2
    assert 1 << m > 4*count
    numbers = [1+H*(1+3*i) for i in range(count)]
    overlap = len(set(numbers) & seen)
    assert not overlap
    seen.update(numbers)
    direct = [circle(n) for n in numbers]
    # The toy wheel may stop below largest. Count all small d separately.
    low = [0]*count
    unsigned = [0]*count
    coprime = [0]*count
    for i, n in enumerate(numbers):
        for d in range(1, largest+1, 2):
            if n % d == 0:
                low[i] += chi(d)
                unsigned[i] += 1
                if gcd(d, n//d) == 1:
                    coprime[i] += chi(d)
    assert small_first(H, low, count) == direct

    modulus = 1
    while 2*modulus < 3*count:
        modulus *= 3
    inverse = pow(H, -1, 3*modulus)
    constant = (inverse-1)//3
    guard = 1
    while guard < 8*count:
        guard *= 3
    wide = pow(H, -1, guard)

    total = accepted = signed = omitted = 0
    values = low.copy()
    dropped = [0]*count
    for d in range(1, H, 6):
        if gcd(d, H) != 1:
            continue
        e = pow(d, -1, H)
        k = (d*e-1)//H
        if e % 3 != 2:
            if min(d, e) > largest and 1 <= k <= largest:
                omitted += 1
            continue
        total += 1
        reference = (k-1)//3 if 1 <= k <= largest else None
        level = d.bit_length()-1+shifted_exponent(e)-m
        a = (d//3) % modulus
        b = (e*inverse % (3*modulus))//3
        assert ternary_index(level, a, b, constant, modulus, count) == reference
        assert binary_index(d, e, m, width) == reference
        unshifted = d.bit_length()+e.bit_length()-2-m
        if -1 <= unshifted <= width+1:
            assert (d*(e*wide % guard)-wide) % guard == k
        assert tag(d, e, shift, h, count, 1) == chi(d)*((k-1)//3) % count
        if reference is None or min(d, e) <= largest:
            continue
        accepted += 1
        signed += chi(d) == -1
        values[reference] += chi(d)
        unsigned[reference] += 1
        if gcd(d, e) == 1:
            coprime[reference] += chi(d)
        # Negative control: drop the high inverse digit in the unary sum.
        dropped[reference] += chi(e)*(pow(e, -1, count)*(e >> shift)-h)*pow(3*h, -1, count)
    assert values == direct
    for length in range(1, count+1):
        assert sum(direct[:length]) % 2 == sum(unsigned[:length]) % 2
    checks = bad = 0
    for bits in range(1, width+1):
        size = 1 << bits
        for step in range(1, count//size+1):
            for start in range(count-size*step+1):
                end = start+size*step
                actual = weighted(values[start:end], step)
                assert actual == weighted(direct[start:end], step)
                bad += actual != weighted(unsigned[start:end], step)
                checks += 1
    print("H, n, repeated, oriented, high pairs, negative, spurious, weighted, unsigned misses",
          H, count, overlap, total, accepted, signed, omitted, checks, bad)
    missing_digit = sum((i*(values[i]-low[i])-dropped[i]) % count != 0
                        for i in range(count))
    return (total, accepted, signed, omitted, checks, bad,
            sum(a != b for a, b in zip(direct, coprime)), missing_digit)


def sharpness():
    primes = primes_through(1 << 16)
    count = 1 << 23
    largest = 3*count-2
    cases = ((largest-3, 3, 2_554_880_521, 2_554_880_689, "heads"),
             (largest, 3, 2_554_880_869, 2_554_881_001, "heads"),
             (count-1, 3**15, 2_300_002_753, 4_079_267_221, "ternary"),
             (18_000_001, 3**16, 2_250_000_793, 4_144_056_517, "shift"))
    divisors = set()
    for k, gap, d, other, kind in cases:
        assert k % 3 == 1 and gap % 3 == 0
        assert (k+gap <= largest) == (kind == "ternary" or k == largest-3)
        endpoints = []
        for small, coeff in ((d, k), (other, k+gap)):
            assert (1 << 31) < small < 1 << 32 and small % 12 == 1
            assert all(small % p for p in primes if p*p <= small)
            assert small > coeff
            divisors.add(small)
            level = 23 if kind == "ternary" else 24
            # e / 2^(M+level-31) throughout H / 2^M in [1,1+2^-40).
            bottom = coeff << (31-level)
            top = (coeff*((1 << 40)+1)+1) << (31-level)
            if kind == "ternary":
                assert 4*bottom >= 3*small and 2*top < 3*(small << 40)
            else:
                assert bottom >= small and top < 2*(small << 40)
            if kind == "heads":
                cell = (bottom << 23)//small
                assert (top << 23)//(small << 40) == cell
                endpoints.append((leading(small, 23), cell))
            else:
                endpoints.append((small % gap, (coeff % gap)*pow(small, -1, gap) % gap))
        assert endpoints[0] == endpoints[1]
        print("Shared head or ternary tags", kind, k, k+gap, endpoints[0])
    assert len(divisors) == 8 and prod(divisors).bit_length() <= 256
    assert 332_192_808-40-112_000_000-48_402_919-4 > 171_699_984
    assert (1 << 23)*3 < 3**16 and 3**17 > 1 << 26
    assert 3**15 > 3*(1 << 22) and 3**15 < 1 << 24


def alternating():
    samples = (17, 89, 19*11, 13*5, 7*23, 11*5*23)
    directed = {}
    signs = []
    for n in samples:
        assert n % 24 == 17
        signs.append(sum((-1)**(y//4) for y in range(4, isqrt(n)+1, 4)
                         if isqrt(n-y*y)**2 == n-y*y))
        directed[n] = [d % 8 for d in range(1, n+1, 3) if n % d == 0]
    assert signs == [-1, 1, 0, 0, 0, 0]
    odd = semi = valid = 0
    for values in product(range(4), repeat=4):
        weights = dict(zip((1, 3, 5, 7), values))
        if weights[1] % 2 == 0:
            continue
        odd += 1
        replies = [sum(weights[x] for x in directed[n]) % 4 for n in samples[2:]]
        if not any(replies[:-1]):
            semi += 1
            valid += replies[-1] == 0
    assert (odd, semi, valid) == (128, 2, 0)
    print("Alternating signs, odd rules, semiprime successes, all successes",
          signs, odd, semi, valid)


if __name__ == "__main__":
    seen = set()
    wheels = ((6, 7, 5, 205), (2, 2, 35, 59), (2, 2, 385, 43),
              (1, 2, 5005, 55), (6, 7, 35, 469))
    totals = [controls(*args, seen) for args in wheels]
    assert totals[-1][0] > 0 and all(sum(row) for row in zip(*totals))
    print("All tallies", [sum(row) for row in zip(*totals)])
    sharpness()
    alternating()
