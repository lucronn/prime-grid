"""A shared interval certificate for possible odd divisors of 1+k*2^m."""

from fractions import Fraction
from math import isqrt
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_mat, fmpz_poly

from proth_eta import EXPONENT
from proth_eta_inverse import small_primes


def width_bits(m, kbits, d, b):
    """Sufficient log2 half-open step at centers A >= 2^b, with A^(d+1) <= 2^m."""
    margin = 2*kbits + 3 + (d+3)//4 + (d.bit_length()+1)//2
    total = (d+1)*margin
    return min(((d+2)*b-m-total)//((d+1)*(d+2)//2),
               (b-total)//(d*(d+1)//2))


def approximate(w, center, length, d, cap):
    """LLL approximation to d Taylor coefficients, checked exactly after reduction."""
    scale = 2*center**(d+2)
    weight = 2*w*length**(d+1) + center**(d+1)
    rows = [[weight]]
    for j in range(1, d+1):
        multiple = 2*(length**j)*center**(d+1-j)
        rows[0].append((-1)**j*w*multiple)
        row = [0]*(d+1)
        row[j] = scale*length**j
        rows.append(row)
    basis = fmpz_mat(rows)
    reduced, transform = basis.lll(transform=True, gram="exact")
    coefficients = [int(transform[0, j]) for j in range(d+1)]
    if coefficients[0] < 0:
        coefficients = [-x for x in coefficients]
    h = coefficients[0]
    norm = sum(abs(int(reduced[0, j])) for j in range(d+1))
    assert 0 < h and 4*cap*cap*norm < scale
    assert abs(coefficients[-1]) >= h
    return h, coefficients[1:], Fraction(norm, scale)


def near_roots(poly, center, length):
    """Find the closest odd p to the real part of each root in t = p-center."""
    count = poly.degree()
    precision = max(80, length.bit_length()+32)
    while True:
        with ctx.workprec(precision):
            roots = poly.complex_roots()
            assert sum(mult for _, mult in roots) == count
            reals = [z.real+(center & 1) for z, _ in roots]
            if all(real.rad()*(4*count) < 1 for real in reals):
                odd = {2*int((real.mid()/2).floor().unique_fmpz())+1 for real in reals}
                return [x-(center & 1) for x in odd if 0 <= x-(center & 1) <= length]
        precision *= 2


def solve(m, cap, d, center, length):
    """All odd p in [center,center+length] dividing 1+k*2^m for any 2<=k<=cap."""
    w = 1 << m
    assert cap < center and center**(d+1) <= w
    h, coeffs, radius = approximate(w, center, length, d, cap)
    value = Fraction(h*w, center)
    nearest = value.limit_denominator(cap)
    if abs(nearest-value) > radius:
        return [], 0
    a, b = nearest.numerator, nearest.denominator
    v = fmpz_poly([0, *coeffs])
    g = (b*v-a)*fmpz_poly([center, 1]) + b*h*w
    offsets = near_roots(g, center, length)
    assert len(offsets) <= d+1
    matches = []
    for offset in offsets:
        residual = -int(g(offset))
        if residual <= 0:
            continue
        k, rem = divmod(b*h, residual)
        if rem or k < 2 or k > cap:
            continue
        p = center+offset
        if (1+k*w) % p == 0:
            matches.append((p, k))
    return sorted(matches), len(offsets)


def scan(m, cap, center, length):
    """Independent inverse-based scan across every odd divisor in the interval."""
    found = []
    for p in range(center | 1, center+length+1, 2):
        k = -pow(2, -m, p) % p
        if 2 <= k <= cap:
            found.append((p, k))
    return found


def small_checks():
    rng = Random(332192807)
    m = 97
    cap = 12
    known = 286_039_436_467_069
    assert (1+(11 << m)) % known == 0
    length = 1 << width_bits(m, 4, 1, 48)
    cases = [(known-rng.randrange(length+1), length) for _ in range(32)]
    cases += [(known, length), (known-length, length)]
    cases += [(rng.randrange(1 << 48, isqrt(1 << m)), length) for _ in range(128)]
    results = []
    start = process_time()
    for center, length in cases:
        results.append(solve(m, cap, 1, center, length))
    fast = process_time()-start
    start = process_time()
    direct = [scan(m, cap, center, length) for center, length in cases]
    slow = process_time()-start
    assert [rows for rows, _ in results] == direct
    assert all((known, 11) in row for row in direct[:34])
    print("97-bit exponent cases, length, hits, root candidates, solver/scan ms",
          len(cases), length, sum(map(len, direct)), sum(n for _, n in results),
          round(1000*fast, 3), round(1000*slow, 3))


def wheel_scan(m, cap, center, length, primes):
    """Remove trial divisors with a small prime factor, then project each survivor."""
    flags = bytearray([1])*(length+1)
    for q in primes:
        start = -center % q
        flags[start::q] = bytes((length+q-start)//q)
    hits = []
    for t, live in enumerate(flags):
        if live:
            p = center+t
            k = -int(pow(fmpz(2), -m, p)) % p
            if 2 <= k <= cap:
                hits.append((p, k))
    return hits


def timed_windows():
    """Compare against full scans at known factors and unrelated centers."""
    rng = Random(418816)
    rows = [(153, 11, 103_619_899_436_615_956_771_129),
            (155, 17, 17_865_403_246_826_875_111_601),
            (161, 29, 437_319_012_535_925_232_799_693)]
    primes = list(small_primes(4096))
    for m, k, p in rows:
        assert (1+(k << m)) % p == 0 and fmpz(p).is_prime()
        b = p.bit_length()-1
        cap = (1 << k.bit_length())-1
        length = 1 << width_bits(m, k.bit_length(), 1, b)
        start = rng.randrange(1 << b, min(isqrt(1 << m), 2 << b)-length)
        centers = [p-rng.randrange(length+1), start]
        begin = process_time()
        for _ in range(100):
            results = [solve(m, cap, 1, a, length)[0] for a in centers]
        reduced = (process_time()-begin)/100
        begin = process_time()
        check = [scan(m, cap, a, length) for a in centers]
        scanned = process_time()-begin
        begin = process_time()
        screened = [wheel_scan(m, cap, a, length, primes) for a in centers]
        sieved = process_time()-begin
        assert check == results == screened == [[(p, k)], []]
        begin = process_time()
        for _ in range(100):
            for j in range(2, cap+1, 3):
                n = 1+(j << m)
                pow(3, (n-1)//2, n)
        proth = (process_time()-begin)/100
        print("timed m, cap, width, solve/scan/wheel/Proth ms", m, cap, length,
              round(1000*reduced, 4), round(1000*scanned, 4),
              round(1000*sieved, 4), round(1000*proth, 4))


def planted(d, r):
    """An exact divisor of x^((2d+1)(2d+3))+1, with x=2^r."""
    x = 1 << r
    u, v = 2*d+1, 2*d+3
    assert r % 2 == 0
    m = u*v*r-1
    p = (x**u+1)*(x**v+1)//(x+1)
    assert (1+(2 << m)) % p == 0 and p**(d+1) < (1 << m)
    return m, p


def high_degree():
    rng = Random(271828)
    for d, r in ((1, 32), (2, 32), (3, 32), (4, 48), (6, 64), (8, 80)):
        m, p = planted(d, r)
        cap = (1 << 28)-1
        b = p.bit_length()-2
        width = width_bits(m, 28, d, b)
        assert width > 0
        length = 1 << width
        start = process_time()
        totals = 0
        for off in (0, 1, length//2, length-1, length, rng.randrange(length+1)):
            got, trials = solve(m, cap, d, p-off, length)
            assert (p, 2) in got
            totals += trials
        elapsed = process_time()-start
        print("d, m, divisor bits, width bits, root candidates, six calls ms",
              d, m, p.bit_length(), width, totals, round(1000*elapsed, 3))


def symbolic(m, kbits):
    """Integer exponent checks for all centers H+a*B^2 and 0 <= t <= B/(64*a*K)."""
    digit, rem = divmod(m-5, 6)
    assert rem == 0 and digit >= kbits+6
    max_a_bits = (digit-kbits)//4
    shortest_bits = digit-kbits-6-max_a_bits
    # k*a^4/(32B) <= 1/32, 2*k*a*t/B <= 1/32 and 1/p <= 1/64.
    assert kbits+4*max_a_bits <= digit
    assert 2+3*digit >= 6
    bound = 2*Fraction(1, 32) + Fraction(1, 64)
    assert bound < Fraction(1, 8)
    assert 0 <= shortest_bits <= digit-kbits-6 < 2*digit
    return digit, max_a_bits, digit-kbits-6, shortest_bits


def symbolic_controls():
    checked = 0
    for digit in (14, 18, 22):
        m = 6*digit+5
        _, size, _, _ = symbolic(m, 4)
        base = 1 << digit
        height = 4*base**3
        for a in range(1, (1 << size)+1):
            center = height+a*base**2
            length = base//(64*a*16)
            assert scan(m, 16, center, length) == []
            for k in range(2, 17):
                for x in (center, center+length):
                    diff = 8*(2*k*x*x+(k << m)+1)-k*x*(32*height+4*a*a*base-a**3)
                    assert 0 < diff < x
            checked += 1
    print("symbolic intervals with direct checks", checked)


def full_sizes():
    for d in (1, 2, 3, 4, 8, 16, 32):
        b = EXPONENT//(d+1)
        width = width_bits(EXPONENT, 28, d, b-1)
        print("d, center bits, width bits, full dyadic band windows as log2",
              d, b, width, b-1-width)
    print("at 10,000,000-bit boundary", width_bits(EXPONENT, 28, 32, 10_000_000))
    print("symbolic center exponent, a limit exponent, first and shortest widths",
          symbolic(EXPONENT, 28))


if __name__ == "__main__":
    small_checks()
    timed_windows()
    high_degree()
    symbolic_controls()
    full_sizes()
