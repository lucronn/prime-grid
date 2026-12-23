"""Exact scalar polynomial for individual and interval parity questions."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_filter import locate
from proth_diffusion_slope import direct
from proth_eta import EXPONENT
from proth_eta_paths import path_series, substitute


def square(bits):
    return sum(1 << (2*i) for i in monomials(bits))


def down(bits):
    return sum(1 << (i//2) for i in monomials(bits) if not i & 1)


def power(bits, exponent, size):
    """Truncated binary series power for a unit, also for negative exponents."""
    assert bits & 1
    exponent %= 1 << size.bit_length()
    result = 1
    while exponent:
        if exponent & 1:
            result = multiply(bits, result, size)
        bits = square(bits) % (1 << size)
        exponent >>= 1
    return result


def times(left, right, size, degree):
    """Product of polynomials in z indexed by lists of packed t polynomials."""
    result = [0] * (min(degree+1, len(left)+len(right)-1))
    for i, a in enumerate(left[:len(result)]):
        if a:
            for j, b in enumerate(right[:len(result)-i]):
                if b:
                    result[i+j] ^= multiply(a, b, size)
    return result


def division_polys(depth):
    """Backward quadratic recurrence, with u supported on even, v on odd z."""
    u, v = [1], [0, 1]
    size = 1 << (2*depth+1)
    for j in range(depth, 0, -1):
        next_u = [0] * (2*max(len(u),len(v))-1)
        for i, a in enumerate(u):
            next_u[2*i] = square(a)
        for i, a in enumerate(v):
            next_u[2*i] ^= square(a) << ((1 << j)-1)
        v = times(u, v, size, 1 << depth)
        u = next_u
    return u, v


def even_section(row, height, degree):
    return [down(bits) % (1 << (height+1)) for bits in row[:2*degree+1:2]]


def scalar_series(b, depth, height, weight, cubic=False):
    """Apply simultaneous even sections in t and z, then divide in z."""
    assert 1 <= depth <= b
    u, v = division_polys(depth)
    denominator = u[:]
    for i, a in enumerate(v):
        denominator[i] ^= a
    assert denominator[0] == 1
    s = sum(1 << (1 << i) for i in range(1, (height << b).bit_length(), 2))
    numerator = [0] * (2*len(v)-1)
    for i, a in enumerate(v):
        numerator[2*i] = multiply(square(a), s, (height << b)+1)
    if cubic:
        r = 1 << depth
        shift = 3*r*(2*r-1)
        initial = numerator[:]
        numerator.extend([0]*(6*r))
        for i, a in enumerate(initial):
            numerator[i+6*r] ^= (a << shift) % (1 << ((height << b)+1))
    peak = 0
    for j in reversed(range(b)):
        size = (height << (j+1))+1
        product = times(numerator, denominator, size, weight << (j+1))
        numerator = even_section(product, height << j, weight << j)
        peak = max(peak, sum(n.bit_count() for n in numerator))
    series = []
    for i in range(weight+1):
        value = numerator[i] if i < len(numerator) else 0
        for j in range(1, min(i+1, len(denominator))):
            value ^= multiply(denominator[j], series[i-j], height+1)
        series.append(value)
    return series[-1], peak


def shifted_queries(b, depth, height, weight):
    """Independent path expansion for the even section at this one weight."""
    limit = height << b

    @cache
    def terms(j, e):
        if j == 0:
            return 1
        delta = (1 << (j-1))*((1 << j)-1)
        total = 0
        for ell in range(min(e, limit//delta+1)):
            if not ell & (2*(e-ell-1)):
                total ^= terms(j-1, 2*(e-ell)) << (ell*delta)
        return total % (1 << (limit+1))

    poly = terms(depth, weight << (b-depth))
    s = sum(1 << (1 << i) for i in range(1, limit.bit_length(), 2))
    result = multiply(poly, s, limit+1)
    return sum(((result >> (h << b)) & 1) << h for h in range(height+1))


def query_mask(lo, hi):
    """Weight converting the last t coefficient to the XOR of a q interval."""
    h = 3*hi - 1
    size = h+1
    a = path_series(size)
    unit = power(a, -8, size)       # Q(t)/t
    width = 3*(hi-lo)
    factor = 1 ^ (power(unit, width, size) << width)
    quotient = power(1 ^ (power(unit, 3, size) << 3), -1, size)
    return multiply(power(a, 8*h, size), multiply(factor, quotient, size), size)


def interval(series, lo, hi):
    assert 0 <= lo < hi
    size = 3*hi
    return multiply(series, query_mask(lo, hi), size) >> (size-1)


def check_intervals():
    checks = probes = 0
    for b in range(5, 9):
        height = 29
        depth = (b+6)//2
        start = process_time()
        series, peak = scalar_series(b, depth, height, 32)
        elapsed = process_time()-start
        assert shifted_queries(b, depth, height, 32) == series
        raw = [len(direct(1+(h << (b+3)))) % 2 for h in range(height+1)]
        assert substitute(series, height+1) == sum(v << h for h, v in enumerate(raw))
        labels = raw[2::3]
        for hi in range(1, 11):
            for lo in range(hi):
                assert interval(series, lo, hi) == sum(labels[lo:hi]) % 2
                checks += 1
        print("m, depth, peak terms, CPU, direct labels", b+3, depth, peak,
              round(elapsed, 6), ''.join(map(str, labels)))
        for reverse in (False, True):
            calls = []

            def ask(lo, hi):
                calls.append((lo, hi))
                return interval(series, lo, hi)

            selected = locate(ask, int, reverse, size=10, width=10, questions=3, slots=2)
            assert len(calls) <= 3
            assert len(selected) <= 2
            assert not selected or sum(labels[i] for i in selected) % 2 == 1
            print("Reverse, probes, selected, number passing", reverse, len(calls), selected,
                  sum(labels[i] for i in selected))
            probes += len(calls)
        if b % 2 == 0:
            m = b+3
            numbers = [1+((2+3*i) << m) for i in range(10)]
            clean = [i for i,n in enumerate(numbers) if n % 5 and n % 7]
            finalists = []
            for reverse in (False, True):
                picked = locate(lambda lo, hi: interval(series, lo, hi), clean.__getitem__,
                                reverse, size=len(clean), width=10, questions=3, slots=1)
                assert len(picked) <= 1
                for index in picked:
                    n = numbers[index]
                    proof = pow(3, (n-1)//2, n) == n-1
                    assert proof == bool(fmpz(n).is_prime())
                    finalists.append((n,proof))
            print("Single-finalist trials, left then right", m, finalists)
            assert finalists == ([(2561, False)] if m == 9 else [(40961, True)])
    print("Verified intervals, adaptive queries in two-finalist trials", checks, probes)


def contaminants(weight):
    """Indices (a,k) whose raw q coefficients enter the selected t bit."""
    h = 29
    base = sum(1 << (i*i-1) for i in range(1, isqrt(h+1)+1, 2))
    den = power(base, -h-weight//2, h+1)
    result = set()
    for a in range(1, 1+(2*h)//weight+1, 2):
        shift = weight*(a-1)//2
        terms = multiply(den, power(1 ^ (1 << a), -weight, h+1), h+1-shift)
        for j in monomials(terms):
            result.add((a, h-shift-j))
    return result


def check_zero(n_mod, p):
    """A prime factor of valuation one with a nonsquare cofactor."""
    assert fmpz(p).is_prime()
    residue = n_mod(p*p)
    assert residue and residue % p == 0
    for l in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61):
        if pow(p*n_mod(l), (l-1)//2, l) == l-1:
            return residue//p, l
    raise AssertionError("Missing nonsquare witness")


def first_extras():
    """Reciprocal of 1 + X(y + 1/y) through X^3 over the binary field."""
    return [(29-8*j, 2*i-j)
            for j in range(1, 4) for i in range(j+1) if not i & ~j]


def check_controls():
    assert contaminants(24) == {(1, 29), (1, 5), (3, 5)}
    assert contaminants(30) == {(1, 29), (1, 27)}
    factors = {27: (23, 7, 7), 93: (13, 7, 5), 1175: (7, 557, 29),
               1191: (419, 7, 7), EXPONENT: (7, 11, 32713)}
    for m, row in factors.items():
        for p, (a, k) in zip(row, [(1, 5), (3, 5), (1, 27)]):
            witness = check_zero(lambda l: (a*a + k*pow(2, m, l)) % l, p)
            if m == EXPONENT:
                print("Target a, k, factor, cofactor residue, witness", a, k, p, *witness)
        if m != EXPONENT:
            n = 1+(29 << m)
            assert (pow(3, (n-1)//2, n) == n-1) == (m != 1191)
            if m == 1191:
                check_zero(lambda l: n % l, 82889)
            if m == 27:
                assert len(direct(n)) == 1
    # The cubic weight cancels the four k=5 offsets as an identity.
    shifts = [(k,v) for k,v in first_extras() if k != 5]
    primes = [3, 302261, 51691, 11]
    assert len(shifts) == len(primes) == 4
    depth = (EXPONENT-3)//2+1
    product = 1
    for p, (k, v) in zip(primes, shifts):
        def shifted(l):
            return (1 + k*pow(2, EXPONENT, l) + 8*v*pow(2, depth, l)) % l
        witness = check_zero(shifted, p)
        print("One fewer level, k, offset, factor and witness", k, v, p, *witness)
        product *= p
    # Joint replay. The same identity covers the k=5,27 terms above.
    modulus = (product * 7 * 11 * 32713)**2
    x = pow(2, depth, modulus)
    assert 2*x*x % modulus == pow(2, EXPONENT, modulus)
    for p, (k, v) in zip(primes, shifts):
        n = (1 + 2*k*x*x + 8*v*x) % modulus
        assert n % p == 0 and n % (p*p) != 0
    for a,k,p in ((1,5,7),(3,5,11),(1,27,32713)):
        n = (a*a+2*k*x*x) % modulus
        assert n % p == 0 and n % (p*p) != 0
    for m in (27, 93):
        hits = []
        for k, v in first_extras():
            n = 1 + (k << m) + (8*v << ((m-3)//2+1))
            divisors = 1
            for p, e in fmpz(n).factor():
                assert p.is_prime()
                divisors *= e+1
            if (divisors//2) % 2:
                hits.append(n)
        assert hits == ([1744699393] if m == 27 else [])
        print("Extra raw hits at reduced depth", m, hits)


def hankel_orders(values, start, count, size):
    """Diagonal pivot valuations by exact elimination over truncated binary series."""
    rows = [[values[start+i+j] for j in range(count)] for i in range(count)]
    orders = []
    for j in range(count):
        pivot = rows[j][j]
        assert pivot
        order = (pivot & -pivot).bit_length()-1
        orders.append(order)
        inverse = power(pivot >> order, -1, size-order)
        for i in range(j+1, count):
            assert rows[i][j] % (1 << order) == 0
            factor = multiply(rows[i][j] >> order, inverse, size-order)
            for k in range(j+1, count):
                assert rows[j][k] % (1 << order) == 0
                rows[i][k] ^= multiply(factor, rows[j][k], size)
    return orders


def direct_moments(depth, count, size):
    u, v = division_polys(depth)
    f = u[:]
    for i, a in enumerate(v):
        f[i] ^= a
    out = []
    for n in range(count):
        a = 0
        if not n & 1 and n//2 < len(v):
            a = square(v[n//2]) % (1 << size)
        for i in range(1, min(n+1, len(f))):
            a ^= multiply(f[i], out[n-i], size)
        out.append(a)
    return out


def pivot(start, k):
    return k*start + k*(k-3)//2


def check_rank():
    checks = 0
    for depth in range(1, 5):
        r = 1 << depth
        size = 4*r*r
        moments = direct_moments(depth, 5*r, size)
        for start in (r, 2*r, 3*r):
            orders = hankel_orders(moments, start, r, size)
            assert orders == [pivot(start, k) for k in range(r)]
            checks += r
    print("Direct Hankel pivot comparisons", checks)


def check_jacobi():
    """Leading t-window of each z column by the independent nome expansion."""
    depth = 7
    size = 2*(1 << depth)-1
    u, v = division_polys(depth)
    delta = sum(1 << (i*i-1) for i in range(1, isqrt(2*size)+1, 2))
    checked = 0
    for k in range(1, 1+(1 << depth)):
        coeff = u[k] if k % 2 == 0 else v[k]
        val = substitute(coeff % (1 << size), size)
        expected = 0
        for j in range(isqrt(2*size+k)+1):
            exponent = (k+2*j)**2-k
            if exponent < 2*size and not j & (k-1):
                expected ^= 1 << exponent
        # Work in q^(1/2). delta represents sqrt(t/q) in this variable.
        assert multiply(square(val), power(delta, k, 2*size), 2*size) == expected
        checked += 1
    print("Jacobi columns and t precision", checked, size)


def check_mask_circuit(height):
    """Construct Q(t)/t by unit quadratics and inverse Lambert substitution."""
    size = height + 1
    depth = 0
    unit = 1
    while (4 << depth)-2 <= height:
        depth += 1
        exponent = (1 << depth)-1
        term = power(unit, -2, size) << exponent
        h = 0
        while exponent <= height:
            h ^= term
            term = square(term) % (1 << size)
            exponent *= 2
        unit = multiply(unit, h ^ 1, size)
    lambert_unit = square(unit) % (1 << size)
    q_unit = 0
    exponent = 1
    while exponent <= height+1:
        q_unit = lambert_unit ^ (multiply(lambert_unit, square(q_unit), size) << 2)
        q_unit %= 1 << size
        exponent = 2*exponent + 1
    assert q_unit == power(path_series(size), -8, size)
    print("Inverse nome mask through", height)


def check_correction():
    # Direct dyadic division includes the optional term in the polynomial itself.
    for b in (4, 6, 8):
        depth = b//2+1
        r = 1 << depth
        m = b+3
        base = (len(direct(1+(29 << m))) ^ len(direct(1+(5 << m))) ^
                len(direct(9+(5 << m)))) % 2
        extra = corrected = 0
        for k, v in first_extras():
            bit = len(direct(1+(k << m)+8*r*v)) % 2
            extra ^= bit
            if k != 5:
                corrected ^= bit
        raw = scalar_series(b, depth, 29, 24)[0] >> 29
        cubic = scalar_series(b, depth, 29, 24, True)[0] >> 29
        assert raw == base ^ extra
        assert cubic == base ^ corrected
        assert shifted_queries(b, depth+1, 29, 24) >> 29 == base
        assert shifted_queries(b, depth+1, 29, 30) >> 29 == (
            len(direct(1+(29 << m))) ^ len(direct(1+(27 << m)))) % 2
        print("Reduced depth m, plain bit, cubic bit, full bit", m, raw, cubic, base)


def check_edges():
    checks = 0
    for depth in range(1, 9):
        u, v = division_polys(depth)
        for k in range(1+(1 << depth)):
            coeff = u[k] if k % 2 == 0 else v[k]
            assert (coeff & -coeff).bit_length()-1 == k*(k-1)//2
            checks += 1
    print("Denominator edge checks", checks)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_controls()
    check_correction()
    check_edges()
    check_rank()
    check_jacobi()
    check_mask_circuit(255)
    check_intervals()
    print("Total CPU seconds", round(process_time()-start, 4))
