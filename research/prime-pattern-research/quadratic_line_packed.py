"""Decode sparse product answers. No target proof paths or target powers."""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from quadratic_line_ideal import interval_count
from quadratic_line_masks import budget
from quadratic_line_power import Line
from quadratic_line_start import K_BITS
from quadratic_line_three import SparseLine, power_log, series_log, signed_squarefree
from quadratic_line_window import RAW, WINDOW

J = 256
L = 1 << J
SHIFT = K_BITS-J
FIRST = L//8+1
FOLD = 11_004
REDUCED = ((1 << FOLD)-1)//(((1 << 262)-1)*((1 << 21)-1)*5)


def strip(d, q):
    """Map the positive integers multiplicatively to units modulo q."""
    common = gcd(d, q)
    while common != 1:
        d //= common
        common = gcd(d, q)
    return d % q


def miniature():
    # The supplied squarefree support is solely an arithmetic control.
    from quadratic_line_masks import lines

    counts = Counter()
    for _, rows in lines():
        for n, screened, is_prime in rows:
            factors = fmpz(n).factor()
            terms = list(signed_squarefree(factors))
            direct = prod(d for d, sign in terms if sign > 0)
            divisor = prod(d for d, sign in terms if sign < 0)
            assert direct == (n if is_prime else 1)*divisor
            logarithm = sum(sign*power_log(d, 8) for d, sign in terms)
            assert logarithm % 3**8 == series_log(direct//divisor, 8)
            for q in (35, 77, 511):
                whole = trunc = omitted = 1
                for d, sign in terms:
                    weight = pow(strip(d, q), sign, q)
                    whole = whole*weight % q
                    if d*d < n:
                        trunc = trunc*weight % q
                    if gcd(d, q) == 1:
                        omitted = omitted*weight % q
                assert whole == (n % q if is_prime else 1)
                for name in ("raw", "screened") if screened else ("raw",):
                    counts[name] += 1
                    counts[name+" shared"] += gcd(n, q) > 1
                    counts[name+" lost"] += trunc != whole
                    counts[name+" omitted"] += omitted != whole
                    counts[name+" invisible"] += is_prime and whole == 1
    assert counts["raw shared"] and counts["raw lost"] and counts["raw omitted"]
    # With a proper power the returned tag belongs to the prime base.
    assert prod(pow(strip(d, 35), s, 35) for d, s in signed_squarefree([(11, 3)])) == 11
    print("Miniature product checks", dict(counts))


def first_fold(full):
    for f in range(1, 100_000):
        a = SHIFT % f
        if full and a > 3100 and f > 12*a+3100:
            return f
        if not full and a >= 780 and f > 10*a+3078:
            return f
    raise AssertionError("Requested coefficient separation unavailable")


def polynomial(i, sign):
    h, p, t = Line(K_BITS, J, FIRST+2*i, sign).coefficients()
    return fmpz_poly([1, 0, -4*(L*L+2*t*t), -8*p*t, 2*h])


def raw_index(t, sign):
    m = sign*(t-L)-L
    if not L//8 < m < L//4 or m % 2 == 0:
        raise ValueError("Parameter outside the signed line")
    return (m-FIRST)//2


def tag(i, sign, a):
    # Direct norm, independent of the coefficient formula.
    return Line(J+a, J, FIRST+2*i, sign).candidate()[0]


def control(indices, sign, f):
    a = SHIFT % f
    product_poly = prod(polynomial(i, sign) for i in indices) if indices else fmpz_poly([1])
    answer = prod(tag(i, sign, a) for i in indices)
    assert int(product_poly(1 << a)) == answer < 2**f-1
    coefficients = []
    while answer:
        c = (answer+2**(a-1)) % 2**a-2**(a-1)
        coefficients.append(c)
        answer = (answer-c) >> a
    assert fmpz_poly(coefficients) == product_poly
    content, factors = product_poly.factor()
    assert content == 1
    decoded = []
    for poly, e in factors:
        assert e == 1 and poly.degree() == 4
        t = isqrt((-int(poly[2])//4-L*L)//2)
        decoded.append(raw_index(sign*t, sign))
    assert sorted(decoded) == sorted(indices)


def recover_sum(h, sign, sum2, delta, sum4):
    """Return sum(T) using the second and third moments and, for triples, the fourth."""
    if h == 1:
        return sign*isqrt(sum2)
    if h == 2:
        # The cubic in the magnitude of the sum is strictly increasing here.
        low, high = isqrt(sum2), 5*L
        while low < high:
            mid = (low+high)//2
            if mid*(mid*mid+2*L*L-3*sum2) < 2*sign*delta:
                low = mid+1
            else:
                high = mid
        return sign*low
    # For triples put x=r+8y, divide the quartic by 64, and lift the simple root.
    r = -delta % 8
    c = 8*L*L-6*sum2
    constant = r**4+c*r*r-8*delta*r+3*sum2**2-6*sum4
    slope = 4*r**3+2*c*r-8*delta
    if constant % 64 or slope % 16 != 8:
        raise ValueError("Inconsistent fourth moment")
    constant //= 64
    slope //= 8
    second = 6*r*r+c
    y = constant % 2
    bits = 1
    while bits < 257:
        bits = min(257, bits*2)
        base = 1 << bits
        value = constant+y*(slope+y*(second+y*(32*r+64*y)))
        derivative = slope+y*(2*second+y*(96*r+256*y))
        y = (y-value*pow(derivative, -1, base)) % base
    if sign < 0:
        y -= 1 << bits
    return r+8*y


def decode(answer, sign, f, modulus, use_byte):
    """Return a candidate list or reject. Never treat a decoded tag as proof."""
    a = SHIFT % f
    base = 1 << a
    shifted = ((answer-1) << (f-2*a)) % modulus
    lifted = 1+(shifted << (2*a))
    if lifted == 1:
        return []
    h = (lifted.bit_length()-1)//(4*(a+J)+1)
    if h not in (1, 2, 3) or lifted >= 1 << (h*(4*(a+J)+2)):
        raise ValueError("Unrecognized height")
    c2 = (shifted+base//2) % base-base//2
    sum2 = (-c2-4*h*L*L)//8
    rest = (shifted-c2)//base
    if a < 780 and use_byte:
        reduced = (sum2-h)//8
        fourth_byte = (32*sum2**2-34*(h+80*reduced)) % 256
        minimum = -799*h*L**3//64 if sign > 0 else 0
        c3 = minimum+(rest-base*fourth_byte-minimum) % (256*base)
    else:
        c3 = (rest+base//2) % base-base//2
    delta = -c3//8-2*L*sum2
    c4 = (rest-c3)//base % base
    numerator = ((2*h+8*h*(h-1))*L**4+(32*(h-1)-4)*L*L*sum2
                 -8*L*delta+32*sum2**2-c4)
    sum4 = numerator//2*pow(17, -1, base//2) % (base//2)
    x = recover_sum(h, sign, sum2, delta, sum4)
    e2 = (x*x-sum2)//2
    e3 = (x**3-3*x*sum2+2*(L*L*x-delta))//6
    roots = fmpz_poly([-e3, e2, -x, 1]).roots()
    indices = sorted(raw_index(int(t), sign) for t, _ in roots if t)
    if len(indices) != h or prod(tag(i, sign, a) for i in indices) != lifted:
        raise ValueError("Product check failed")
    return indices


def recover(answer, sign, f, modulus, use_byte=True):
    try:
        return decode(answer, sign, f, modulus, use_byte)
    except ValueError:
        return None


def checks():
    full = first_fold(True)
    compact = first_fold(False)
    print("Full and simple choices", full, SHIFT % full, compact, SHIFT % compact)
    assert compact == 11_253 and SHIFT % FOLD == 764
    assert 2**10_718 < REDUCED < 2**10_719
    assert pow(2, FOLD, REDUCED) == 1
    start, step = RAW//3, (RAW//7)|1
    rank = (0, WINDOW//2+1, WINDOW-1)
    planted = sorted((start+r*step) % RAW for r in rank)
    pool = [*range(4), *range(RAW-4, RAW)]
    pool += [(start+i*step) % RAW for i in range(8)]
    assert len(set(pool)) == 16
    for sign in (-1, 1):
        for count in range(4):
            control(pool[:count], sign, full)
    for f, modulus in ((compact, 2**compact-1), (FOLD, 2**FOLD-1), (FOLD, REDUCED)):
        a = SHIFT % f
        misses = checked = overflow = unit_triples = 0
        begin = process_time()
        for sign in (-1, 1):
            values = {i: tag(i, sign, a) for i in pool}
            for count in range(4):
                for indices in combinations(pool, count):
                    answer = prod(values[i] for i in indices) % modulus
                    assert recover(answer, sign, f, modulus) == sorted(indices)
                    unit_triples += count == 3 and gcd(answer, modulus) == 1
                    if a < 780:
                        misses += recover(answer, sign, f, modulus, False) != sorted(indices)
                    checked += 1
            planted_tag = prod(tag(i, sign, a) for i in planted) % modulus
            result = recover(planted_tag, sign, f, modulus)
            assert result == planted
            inverse = pow(step, -1, RAW)
            assert sorted((i-start)*inverse % RAW for i in result) == list(rank)
            fourth = prod(values[i] for i in pool[:4]) % modulus
            overflow += recover(fourth, sign, f, modulus) is None
        print("Modulus bits, shift, cases, unit triples, failed without byte, rejected overfull, CPU",
              modulus.bit_length(), a, checked, unit_triples, misses, overflow, process_time()-begin)
        assert checked == 1394 and unit_triples
        if a < 780:
            assert misses


def supplied_cost():
    roots = []
    for sign in (-1, 1):
        line = SparseLine(K_BITS, J, sign)
        for q in (7, 17, 31, 47, 79, 97):
            value = line.polynomial(q)
            roots.extend((q, i) for i in range(q) if not value(i))
    assert len(roots) == 42
    for modulus in (2**FOLD-1, REDUCED):
        shared = sum(gcd(q, modulus) > 1 for q, _ in roots)
        for length in (22_213_033, WINDOW):
            values = []
            for orientation in (1, -1):
                begin = process_time()
                value = 1
                for q, i in roots:
                    count = interval_count(RAW, RAW//3, (RAW//7)|1, length, q, i, 0, RAW)
                    value = value*pow(strip(q, modulus), orientation*count, modulus) % modulus
                values.append(value)
                print("Bits, shared, length, orientation, CPU per supplied row",
                      modulus.bit_length(), shared, length, orientation, (process_time()-begin)/len(roots))
            assert prod(values) % modulus == 1


def moments():
    # A four-output minorant touches at two and three. Three is enough for the goal.
    for hits in range(12):
        assert hits*(4-hits)/4 <= (1 <= hits <= 3)
        assert hits*(5-hits)/6 <= (1 <= hits <= 4)
    for mean in (1.11, 1.30, 1.1489, 1.2169):
        print("Mean, two/three/four floors", mean, mean*(2-mean)/2,
              mean*(3-mean)/4, mean*(4-mean)/6)
    print("Days for product and recovery", float(budget(WINDOW)))


if __name__ == "__main__":
    ctx.threads = 1
    begin = process_time()
    checks()
    supplied_cost()
    moments()
    miniature()
    print("CPU excluding imports", process_time()-begin)
