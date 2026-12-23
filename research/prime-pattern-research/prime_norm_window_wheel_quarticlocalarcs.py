"""Local integer-valued Gaussian harmonic lattices and exact angular sweeps."""

import sys
from functools import cache
from math import comb, factorial, gcd, isqrt, log2, prod
from time import process_time

from flint import fmpz, fmpz_mat, fmpz_poly

from prime_norm_window_wheel_quarticgaussian import LOW, rows, value
from prime_norm_window_wheel_quarticthreeforms import HIGH


def primes(n):
    sieve = bytearray([1])*(n+1)
    for p in range(2, n+1):
        if sieve[p]:
            yield p
            for k in range(p*p, n+1, p):
                sieve[k] = 0


def collisions(n, m):
    groups = (n-1)//m
    return n*groups-m*groups*(groups+1)//2


def local_orders(d):
    n = 2*d+1
    for p in primes(n):
        if p == 2:
            index = 2*d*n-d
            denom = 4*d-1
            m = 2
        else:
            index = denom = 0
            m = p-(1 if p % 4 == 1 else -1)
        while m < n:
            index += collisions(n, m)
            denom += (n-1)//m
            m *= p
        if denom:
            yield p, denom, index


def harmonic(x, y, d):
    out = [1]
    u, v = 1, 0
    for _ in range(d):
        u, v = x*u-y*v, y*u+x*v
        out.extend((u, v))
    return out


def mul(pair, other, mod):
    x, y = pair
    u, v = other
    return (x*u-y*v) % mod, (x*v+y*u) % mod


def lift(n, p, mod, x, y):
    if p == 2:
        h = 0
        for _ in range(mod.bit_length()):
            h = ((n-1)//16-(y//4)**2-4*h*h) % mod
        x = (1+8*h) % mod
    else:
        if not x:
            y, x = lift(n, p, mod, y, x)
            return x, y
        step = p
        while step < mod:
            step *= p
            x = (x-(x*x+y*y-n)*pow(2*x, -1, step)) % step
    assert (x*x+y*y-n) % mod == 0
    return x, y


def points(n, d, p, mod, alternate=False):
    count = 2*d+1
    if p == 2:
        for i in range(count):
            w = 3*i+5 if alternate else i
            yield lift(n, p, mod, 1, 4*w)
        return
    if n % p == 0:
        raise ValueError("the target must be a local unit")
    roots = [(x, y) for x in range(p) for y in range(p) if (x*x+y*y-n) % p == 0]
    if alternate:
        roots.reverse()
    for j in range(count):
        rounds, pos = divmod(j, len(roots))
        x, y = lift(n, p, mod, *roots[pos])
        t = p*(rounds+int(alternate)*3)
        inverse = pow(1+t*t, -1, mod)
        yield mul((x, y), ((1-t*t)*inverse, 2*t*inverse), mod)


def basis(generators, modulus):
    size = len(generators[0])
    extra = [[modulus*int(i == j) for i in range(size)] for j in range(size)]
    reduced = fmpz_mat(generators+extra).hnf()
    return fmpz_mat(reduced.tolist()[:size])


def direct(n, d):
    data = list(local_orders(d))
    denom = prod(p**e for p, e, _ in data)
    index = prod(p**order for p, _, order in data)
    evals = []
    for p, exponent, _ in data:
        m = p**exponent
        for x, y in points(n, d, p, m):
            evals.append([(xj % m)*(denom//m) for xj in harmonic(x, y, d)])
    dual = basis(evals, denom)
    assert dual.det() == index
    scaled = (dual.inv()*denom).transpose().tolist()
    assert all(v.denominator == 1 for row in scaled for v in row)
    scaled = [[int(v) for v in row] for row in scaled]
    assert gcd(denom, *(v for row in scaled for v in row)) == 1
    return basis(scaled, denom), denom, index


@cache
def universal(d):
    return direct(1, d)


def transport(n, d):
    base, denom, index = universal(d)
    u = v = 0
    for p, exponent, _ in local_orders(d):
        m = p**exponent
        x, y = next(points(n, d, p, m))
        scale = (denom//m)*pow((denom//m)*n, -1, m)
        u += x*scale
        v -= y*scale
    assert (n*(u*u+v*v)-1) % denom == 0
    shifts = harmonic(u % denom, v % denom, d)
    generators = []
    for row in base.tolist():
        transformed = [int(row[0])]
        for j in range(1, 2*d, 2):
            pair = int(row[j]), -int(row[j+1])
            a, b = mul(pair, shifts[j:j+2], denom)
            transformed.extend([a, -b])
        generators.append(transformed)
    return basis(generators, denom), denom, index


def check_basis():
    assert (5, 1, 1) in local_orders(2)
    assert all(p != 7 for p, _, _ in local_orders(3))
    try:
        direct(65, 2)
    except ValueError as exc:
        assert str(exc) == "the target must be a local unit"
    else:
        raise AssertionError("the split nonunit entered the unit formula")
    checked = exhaustive = failures = 0
    for d in range(1, 9):
        for n in (1, 97, 193, value(8, -188, 1), value(9, 5, -1)):
            if any(n % p == 0 for p in primes(2*d+1)):
                continue
            result, denom, index = transport(n, d)
            assert (result, denom, index) == direct(n, d)
            assert result.det()*index == denom**(2*d+1)
            failures += int(result != universal(d)[0])
            for p, e, _ in local_orders(d):
                m = p**e
                if m <= 64:
                    if p == 2:
                        tests = [lift(n, p, m, 1, 4*w) for w in range(m)]
                    else:
                        tests = [(x, y) for x in range(m) for y in range(m)
                                 if (x*x+y*y-n) % m == 0]
                    exhaustive += len(tests)
                else:
                    tests = list(points(n, d, p, m, True))
                columns = fmpz_mat([harmonic(x, y, d) for x, y in tests]).transpose()
                assert all(v % m == 0 for row in (result*columns).tolist() for v in row)
                checked += len(tests)
    assert failures
    print("Local point checks, exhaustive, changes from norm one", checked, exhaustive, failures)


def flatten(poly, other, d):
    return [int(poly[0])] + [int(c) for j in range(1, d+1)
                               for c in (poly[j], other[j-1])]


def binomial_basis(n, d, denominator):
    """All products of coordinate binomials through total degree d."""
    unit = fmpz_poly([1])
    zero = fmpz_poly([])
    x = fmpz_poly([1, 8])
    square = fmpz_poly([(n-1)//16, -1, -4])
    real, imag = unit, zero
    harmonics = [flatten(real, imag, d)]
    for _ in range(d):
        real, imag = x*real-4*square*imag, 4*real+x*imag
        harmonics.extend((flatten(real, zero, d), flatten(zero, imag, d)))
    matrix = fmpz_mat(harmonics)
    assert abs(matrix.det()) == 2**(2*d*(2*d+1)-d)
    fac = factorial(d)
    coords = []
    falling = unit
    for i in range(d+1):
        a, b = falling, zero
        for j in range(d-i+1):
            scale = fac//(factorial(i)*factorial(j))
            coords.append(flatten(scale*a, scale*b, d))
            a, b = square*b-j*a, a-j*b
        falling *= fmpz_poly([-i, 1])
    reduced = basis(coords, fac)
    scaled = (reduced*matrix.inv()*denominator/fac).tolist()
    assert all(c.denominator == 1 for row in scaled for c in row)
    result = fmpz_mat([[int(c) for c in row] for row in scaled])
    index = denominator**(2*d+1)//int(abs(result.det()))
    return result, denominator, index


def intervals(n, d, index):
    length = 2*d+1
    power = 2*d*length
    rhs = (4*length*2**d)**length*2**(4*d*d)*(1+isqrt(n))**(2*d*(d+1))
    low, high = 0, 1
    while high**power*index**2 < rhs:
        high *= 2
    while low+1 < high:
        mid = (low+high)//2
        if mid**power*index**2 < rhs:
            low = mid
        else:
            high = mid
    return high


def weighted(n, d, count, lattice, denominator):
    """Coefficients on t=u/count. The north pole is t=0."""
    scale = 4*d*(d+1)*(2*count*count)**d
    radius = isqrt(n*scale*scale)+1
    base = fmpz_poly([count**2, 0, 1])
    # i*(count+i*u)^2
    x, y = fmpz_poly([0, -2*count]), fmpz_poly([count**2, 0, -1])
    real, imag = fmpz_poly([1]), fmpz_poly([])
    data = []
    for j in range(d+1):
        factor = base**(d-j)*scale**(d-j)*radius**j
        for part in ((real, imag) if j else (real,)):
            coeffs = part*factor
            data.append([int(coeffs[k]) for k in range(2*d+1)])
        real, imag = x*real-y*imag, y*real+x*imag
    matrix = fmpz_mat(data)
    expected = 2**(2*d*d)*count**(d*(2*d+1))*scale**(d*d)*radius**(d*(d+1))
    assert abs(matrix.det()) == expected
    return lattice*matrix, denominator*scale**d*count**(2*d)


def arc_points(n, d, coefficients):
    # Reduce the polynomial to a(x)+y*b(x), then eliminate y.
    x = fmpz_poly([0, 1])
    square = n-x*x
    real, imag = fmpz_poly([1]), fmpz_poly([])
    a, b = fmpz_poly([coefficients[0]]), fmpz_poly([])
    for j in range(1, d+1):
        real, imag = x*real-square*imag, real+x*imag
        a += int(coefficients[2*j-1])*real
        b += int(coefficients[2*j])*imag
    elimination = a*a-square*b*b
    assert 0 <= elimination.degree() <= 2*d
    for root, _ in elimination.roots():
        h = int(root)
        rem = n-h*h
        if h % 8 != 1 or rem <= 0:
            continue
        y = isqrt(rem)
        if y*y == rem and y % 4 == 0 and a(h)+y*b(h) == 0:
            yield h, y


def on_left(x, n, num, den):
    """Check t < num/den by the monotonicity of x=sqrt(n)*(-2t)/(1+t²)."""
    lhs = x*(den*den+num*num)
    rhs = -2*num*den
    if lhs >= 0 > rhs:
        return True
    if rhs >= 0 > lhs:
        return False
    return lhs*lhs > n*rhs*rhs if lhs >= 0 else lhs*lhs < n*rhs*rhs


def translation(n, step):
    return fmpz_mat([[comb(i, k)*step**(i-k) if k <= i else 0
                      for k in range(n)] for i in range(n)])


def short_rows(matrix, scale):
    return [index for index, row in enumerate(matrix.tolist())
            if 2*sum(map(abs, row)) <= scale]


def sweep(n, d, setup, slide):
    start = process_time()
    lattice, denominator, index = setup()
    size = 2*d+1
    count = intervals(n, d, index)
    matrix, scale = weighted(n, d, count, lattice, denominator)
    step = translation(size, 2)
    prepared = process_time()-start
    found = set()
    outside = reductions = empty = 0
    for j in range(count):
        center = 2*j+1-count
        if slide and j:
            block = reduced*step
            eligible = short_rows(block, scale)
        else:
            block = matrix*translation(size, center)
            original = lattice
            eligible = []
        if not eligible:
            reductions += 1
            reduced, transform = block.lll(transform=True)
            assert transform*block == reduced
            original = transform*original
            eligible = short_rows(reduced, scale) if slide else [0]
            assert 2*sum(abs(reduced[0, k]) for k in range(size)) <= scale
        else:
            reduced = block
        if len(eligible) == size:
            empty += 1
            continue
        row = original.tolist()[eligible[0]]
        for x, y in arc_points(n, d, row):
            if on_left(x, n, center-1, count) or not on_left(x, n, center+1, count):
                outside += 1
                continue
            assert (x, y) not in found
            found.add((x, y))
    return found, (int(index), count, reductions, empty, outside, round(prepared, 6),
                   round(process_time()-start, 6))


def reference(n):
    out = set()
    for y in range(4, isqrt(n)+1, 4):
        x = isqrt(n-y*y)
        if x*x+y*y == n:
            out.add((x if x % 8 == 1 else -x, y))
    return out


def fixtures(a):
    cases = {}
    for v, s in rows():
        n = value(a, v, (-1)**a*s)
        if gcd(n, 105) != 1:
            continue
        prime = bool(fmpz(n).is_prime())
        if prime in cases:
            continue
        expected = reference(n)
        if expected:
            cases[prime] = (n, v, s, expected)
        if len(cases) == 2:
            break
    assert len(cases) == 2
    return cases


def test_kernel(d, conventional):
    # Compare the image of degree-d binomials with its kernel on the conic.
    ratio = prod(factorial(i) for i in range(d+1))*prod(factorial(i) for i in range(d))
    signed = 2**(2*d*(2*d+1)-d)
    index, remainder = divmod(signed*ratio*ratio, conventional)
    assert not remainder
    for p in primes(d):
        roots = 2 if p == 2 else p-(1 if p % 4 == 1 else -1)
        valuation = 0
        while index % p == 0:
            valuation += 1
            index //= p
        assert roots*comb(d//p, 2) <= valuation
        assert valuation*p*(p-1) <= comb(d, 2)*roots
    assert index == 1


def window_bits(a, d):
    n = 2*d+1
    lower = sum(order*(p.bit_length()-1) for p, _, order in local_orders(d))
    cost = n*(2+(n-1).bit_length()+d)+4*d*d+2*d*(d+1)*(2*a+1)
    power = 2*d*n
    bits = (cost-2*lower+power-1)//power
    assert power*bits+2*lower >= cost
    return bits


def baselines():
    for d in range(1, 9):
        results = set()
        for n in (97, 257, 577):
            saturated, denom, index = transport(n, d)
            restricted, _, conventional = binomial_basis(n, d, denom)
            assert all(c.denominator == 1 for row in
                       (restricted*saturated.inv()).tolist() for c in row)
            assert index % conventional == 0
            test_kernel(d, conventional)
            results.add((denom, index//conventional))
        assert len(results) == 1
        denom, ratio = results.pop()
        if d <= 5:
            assert ratio == (2, 120, 48000, 672000000, 237081600000000)[d-1]
        print("Full binomial degree, denominator, extra index, gain",
              d, denom, ratio, ratio**(1/(d*(2*d+1))))


def sweep_tests(pilot, slide, reverse):
    d = 2
    totals = [[0, 0.0] for _ in range(3)]
    universal.cache_clear()
    for a in (8, 9):
        for prime, (n, v, sign, expected) in fixtures(a).items():
            print("Panel", a, v, sign, prime, sorted(expected))
            assert sum(gcd(x, y) == 1 for x, y in expected) % 2 == prime
            setups = (lambda: (fmpz_mat([[int(i == j) for i in range(5)]
                                         for j in range(5)]), 1, 1),
                      lambda: binomial_basis(n, d, prod(p**e for p, e, _ in local_orders(d))),
                      lambda: transport(n, d))
            for i in ((2, 1) if reverse else (0, 1, 2)):
                found, report = sweep(n, d, setups[i], slide)
                print("Index, arcs, reductions, empty, clipped, setup, total", report)
                assert found == expected
                totals[i][0] += report[1]
                totals[i][1] += report[-1]
            if pilot:
                return
    print("Sums", totals)


def pricing():
    assert 2*(96*65535)**2 < 2**48
    for d in (1, 2, 3, 4, 8, 64, 1024, 65535):
        n = 2*d+1
        size = d*n
        index = sum(order*log2(p) for p, _, order in local_orders(d))
        signed = 2*size-d
        binomial = signed+sum((2*(d-j)+1)*log2(j) for j in range(1, d+1))
        assert index >= binomial
        gains = [round(2**((index-ref)/size), 6) for ref in (0, signed, binomial)]
        print("Degree, gains vs raw/signed/two lists, arc bits",
              d, gains, window_bits(LOW, d), window_bits(HIGH, d))
    print("Physical lower powers", LOW-24, HIGH-24)


if __name__ == "__main__":
    if "--audit" not in sys.argv:
        sweep_tests("--pilot" in sys.argv, "--fresh" not in sys.argv, "--reverse" in sys.argv)
    if "--pilot" not in sys.argv:
        check_basis()
        baselines()
        pricing()
