"""Two shifted sums give the exact count and a polynomial of the prime labels."""
from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from grid_octic import COUNT, FIRST, LAST, R, STEP, value
from grid_octic_row import controls, data, divisors, valuation


def sign(n):
    residue = pow(n, 3, 7)
    assert residue in (1, 6)
    return 1 if residue == 1 else -1


def scan(n):
    """Literal divisor scan for the smallest examples, using no input factor list."""
    result = []
    for i in range(1, isqrt(n)+1):
        if n % i == 0:
            result.append(i)
            if i*i < n:
                result.append(n//i)
    return result


def direct(n, ds, level):
    """Compute B_level and B_(level-1) by their coprime triple definition."""
    unitary = [d for d in ds if gcd(d, n//d) == 1]
    weights = {}
    for b in unitary:
        count = sum(b % u == 0 for u in unitary)
        weights[b] = (count**level, count**(level-1))
    high = low = visits = 0
    for a in unitary:
        coefficient = sign(a)*a
        for b in unitary:
            if gcd(a, b) == 1:
                high += coefficient*weights[b][0]
                low += coefficient*weights[b][1]
                visits += 1
    return high, low, visits


def local_product(pieces, level):
    return prod(1+sign(p**e)*p**e+(1 << level) for p, e in pieces.items())


def normalize(high, low, bits):
    """Separate the powers of two before taking the ratio of odd parts."""
    a, b = valuation(abs(high)), valuation(abs(low))
    m = 1 << bits
    return a-b, ((high >> a)*pow(low >> b, -1, m)) % m


def polynomial_from_ratio(m, digit, ratio, last_bits=None):
    """Read the elementary symmetric coefficients by lifting one digit at a time."""
    base = 1 << digit
    modulus = base**m * (1 << (last_bits or digit))
    error = (ratio-1) % modulus
    coefficients = [1]
    for j in range(1, m+1):
        assert error % base == 0
        error //= base
        modulus //= base
        multiplier = (1 << j)*ratio-1
        slot = base if j < m else modulus
        term = -error*pow(multiplier, -1, slot) % slot
        coefficients.append(term)
        error = (error+multiplier*term) % modulus
    assert error == 0
    return fmpz_poly(coefficients)


def labels_from_polynomial(poly):
    labels = []
    for factor, exponent in poly.factor()[1]:
        assert exponent == 1 and factor.degree() == 1 and factor[0] == 1
        v = int(factor[1].root(3))
        assert v**3 == factor[1]
        labels.append(v)
    return sorted(labels)


def unique_index(ratio):
    """If exactly one prime is present, 27 bits of the normalized ratio suffice."""
    modulus = 1 << 26
    cube = ((1-ratio)//2)*pow(2*ratio-1, -1, modulus) % modulus
    v = pow(cube, pow(3, -1, 1 << 24), modulus)
    j = ((v-FIRST)//2)*pow(STEP//2, -1, 1 << 25) % (1 << 25)
    assert j < COUNT
    return j


def check_r93():
    visited = cases = 0
    for table, _, k in controls():
        digit = 32 if k == 282 else 2
        for length in range(len(table)+1):
            for group in combinations(table, length):
                pieces = sum((table[v][0] for v in group), Counter())
                actual = [v for v in group if table[v][1]]
                n = prod(p**e for p, e in pieces.items())
                level = k-digit
                hi, lo, count = direct(n, divisors(pieces), level)
                assert hi == local_product(pieces, level)
                assert lo == local_product(pieces, level-1)
                assert count == 3**len(pieces)
                visited += count
                cases += 1
                total, ratio = normalize(hi, lo, 2*digit)
                assert total == len(actual)
                if k == 282:
                    # On these particular composites the exact local valuations are at most 3.
                    assert all(valuation(abs(1+sign(p**e)*p**e)) <= 3 for p, e in pieces.items()
                               if valuation(p-1) != k)
                    got = ((1-ratio) >> digit) % (1 << digit)
                    assert got == sum(v**3 for v in actual)
    print("Two scales, subsets, direct coprime triples", cases, visited)


def check_r270():
    """Independently certify three generated labels, then recover their values from one ratio."""
    r = 270
    k = 3*r+3
    labels = [627, 2797, 5793]
    pieces = Counter()
    for v in labels:
        n = value(v << r)
        q = 1 << k
        assert (n-1)//q % q > n//(q*q)+1
        assert pow(fmpz(7), (n-1)//2, fmpz(n)) == n-1
        pieces.update(data(r, v, [])[0])
    # Known prime inputs and a repeated small component exercise the polynomial readout.
    pieces[97] = 2
    n = prod(p**e for p, e in pieces.items())
    digit, last_bits = 80, 104
    level = k-digit
    high, low, visits = direct(n, divisors(pieces), level)
    assert 2*digit+last_bits <= r-2
    m, ratio = normalize(high, low, 3*digit+last_bits)
    assert m == 3 and visits == 81
    recovered = polynomial_from_ratio(m, digit, ratio, last_bits)
    assert recovered == prod(fmpz_poly([1, v**3]) for v in labels)
    assert labels_from_polynomial(recovered) == labels
    print("R=270, prime count, recovered labels", m, labels_from_polynomial(recovered))


def small():
    for t in (4, -24, 32):
        n = value(t)
        k = valuation(n-1)
        hi, lo, visits = direct(n, scan(n), k-1)
        count, _ = normalize(hi, lo, 1)
        assert count == int(fmpz(n).is_prime())
        print("Direct scan t, bit length, triples, prime count", t, n.bit_length(), visits, count)


def full_bounds():
    k, h = 3*R+3, 8*R//3+80
    assert k-h == 13841281 and 3*108 <= k-h
    assert 312899280927587561109715770798607 < 1 << 108
    assert LAST < 1 << 29 and 6072399 < 1 << 23
    for m in (398, 399):
        digit = 87*(m-1)+23
        final = 87*m
        assert ((m+1)*digit+final <= k-h) == (m == 398)
        assert (m-1)*digit+final < R-2
    for j in (0, 1, 2, 528311, 1 << 24, COUNT-1):
        v = FIRST+STEP*j
        modulus = 1 << 27
        ratio = (1+2*v**3)*pow(1+4*v**3, -1, modulus) % modulus
        assert unique_index(ratio) == j
    # Only a synthetic decoder test at production label magnitudes.
    labels = [LAST-14*j for j in range(16)]
    digit = 87*(len(labels)-1)+23
    final = 87*len(labels)
    base = 1 << digit
    modulus = 1 << (len(labels)*digit+final)
    top = prod(1+base*v**3 for v in labels)
    bottom = prod(1+2*base*v**3 for v in labels)
    ratio = top*pow(bottom, -1, modulus) % modulus
    results = polynomial_from_ratio(len(labels), digit, ratio, final)
    assert labels_from_polynomial(results) == sorted(labels)
    print("Full precision gap, guaranteed number of hits, simulated labels", k-h, 398, len(labels))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    small()
    check_r93()
    check_r270()
    full_bounds()
    print("CPU seconds", round(process_time()-start, 3))
