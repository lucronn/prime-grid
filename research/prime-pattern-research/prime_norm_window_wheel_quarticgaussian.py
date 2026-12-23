"""Small exact primitive parity and binary support checks on the signed quartics."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt

from flint import fmpz

from prime_norm_window_wheel_quarticforced import LOW, rows


KNOWN = (
    (-55, 1, 69391447687306304054700552927184146334745,
     1392068144601257982362841505190653157184364),
    (25, -1, 615736657509053808460149181195809429284903,
     1250414835494727822029232344866988777011012),
)


def value(a, v, t):
    x = 1 << a
    return x**4+t*x**3+v*x**2+1


@cache
def count(n):
    total = primitive = 0
    for b in range(2, isqrt(n)+1, 2):
        remaining = n-b*b
        a = isqrt(remaining)
        if a*a == remaining:
            assert a % 2 == 1
            total += 1
            primitive += gcd(a, b) == 1
    return total, primitive


def parity(values, physical):
    stats = Counter()
    mismatches = []
    seen = set()
    for a in range(6, 10):
        for v,s in rows():
            if v not in values:
                continue
            n = value(a, v, (-1)**a*s if physical else s)
            assert n % 4 == 1 and n not in seen
            seen.add(n)
            prime = bool(fmpz(n).is_prime())
            total, primitive = count(n)
            assert primitive % 2 == prime
            if total % 2 != prime:
                mismatches.append(n)
            stats["prime"] += prime
            stats["ordinary"] += total
            stats["primitive"] += primitive
    print("Physical, labels, counts, ordinary errors", physical, len(seen), dict(stats), sorted(mismatches))
    return seen, stats["prime"], sorted(mismatches)


def compare(values):
    primary, _, _ = parity(values, True)
    control, primes, errors = parity(values, False)
    print("Overlap, union", len(primary & control), len(primary | control))
    return len(control), primes, errors


def prefixes():
    checks = sharp = 0
    for mask in range(1, 1 << 10):
        positions = [i for i in range(10) if mask & (1 << i)]
        coefficients = Counter(i+j for i in positions for j in positions)
        cumulative = 0
        for u in range(19):
            cumulative += coefficients[u] << u
            ceiling = (2*len(positions)-1) << u
            assert cumulative <= ceiling
            sharp += cumulative == ceiling
            checks += 1
        # The normalized mass in one quotient block is at most
        # 1+1/2+...+1/2^(n-1), maximized on the top n positions.
        k = len(positions)
        assert 4*mask**2 <= (4*k+k//2)*4**9
    print("Dyadic cuts, sharp cuts, energy tests", checks, sharp, (1 << 10)-1)


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    if len(rows) == 2:
        (a,b), (c,d) = rows
        return a*d-b*c
    (a,b,c), (d,e,f), (g,h,i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def incidence():
    pairs = list(combinations_with_replacement(range(4), 2))
    for size in range(1, 4):
        tried = 0
        maximum = 0
        for columns in combinations(range(4), size):
            # Repeating a row gives determinant zero. Opposite signs
            # and row permutations preserve the absolute determinant.
            variants = set()
            for left,right in combinations(pairs, 2):
                row = tuple(left.count(j)-right.count(j) for j in columns)
                if any(row):
                    variants.add(max(row, tuple(-v for v in row)))
            for matrix in combinations(sorted(variants), size):
                maximum = max(maximum, abs(determinant(matrix)))
                tried += 1
        assert maximum == 2**size
        print("Incidence order, distinct minors up to sign per projection, max", size, tried, maximum)


def gap(k, v, height):
    return ((2*k-1)*(abs(v)+5)*height**2).bit_length()-1


def diameter(positions, a, q):
    points = sorted({q*i % a for i in positions})
    gaps = [points[0]+a-points[-1], *(y-x for x,y in zip(points, points[1:]))]
    width = a-max(gaps)
    assert width == min(max((x-start) % a for x in points) for start in points)
    return width


def nonadjacent(n):
    digits = {}
    i = 0
    while n:
        if n % 2:
            digit = 2-n%4
            digits[i] = digit
            n -= digit
        i += 1
        n //= 2
    return digits


def support(a, v, numbers, signed):
    shifts = set()
    for number in numbers:
        if signed:
            digits = nonadjacent(number)
        else:
            digits = {i:1 for i in range(number.bit_length()) if number & (1 << i)}
        assert sum(d << i for i,d in digits.items()) == number
        shifts.update(digits)
    k = len(shifts)
    limit = gap(k, v, 1)
    assert a <= k*limit*2**(k-1)
    widths = []
    for q in range(1, (a-1)//limit+1):
        width = diameter(shifts, a, q)
        assert a <= 2*width+q*limit
        widths.append(width)
    assert 4*(1 << a) <= (abs(v)+5)*(4*k+k//2)*4**widths[0]
    return k, widths


def examples():
    for v,t,x,y in KNOWN:
        a = 70
        n = value(a, v, t)
        assert fmpz(n).is_prime() and x*x+y*y == n and x%2 and not y%2 and gcd(x,y) == 1
        for c in (1, 1+2**13, 2**70-1):
            numbers = (x*c,y*c,c)
            assert numbers[0]**2+numbers[1]**2 == n*c*c
            for signed in (False, True):
                k, widths = support(a, v, numbers, signed)
                print("v, scale bits, signed, support, arc widths", v, c.bit_length(), signed, k, widths)
    # On a reducible Gaussian norm polynomial a 2-point support
    # can occupy a single residue class, despite a large exponent.
    a = 70
    n = (1 << (4*a))+1
    assert (1 << (2*a))**2+1 == n
    assert diameter({0,2*a}, a, 1) == 0 and a > 2*2*gap(2, 0, 1)


def thresholds():
    panel = rows()
    assert len(panel) == 633 and max(abs(v) for v,s in panel) == 239
    for v,s in panel:
        assert abs(v)+2 < 256 and abs(s) == 1
        assert 16*2**15*gap(16, v, 2**64-1) < LOW
    for k in (1, 2, 4, 8, 12, 14, 15, 16, 17, 18, 19):
        scale = k*2**(k-1)
        allowance = (LOW-1)//scale
        bits = (allowance-gap(k, 239, 1))//2
        assert scale*(2*bits+gap(k, 239, 1)) < LOW <= scale*(2*bits+2+gap(k, 239, 1))
        print("Shifts, forbidden coefficient bits", k, bits)
    normal = gap(16, 239, 2**64-1)
    assert normal == 140
    print("16 shared shifts, gap, exponent ceiling", normal, 16*2**15*normal)
    assert 2*(2*20-1)+3+239/2 < 256
    assert 2*(2*20-1)+3+239 < 512
    ceiling = (19*7+8)*2**19
    assert ceiling < LOW
    print("20 unit shifts with C=1, ceiling", ceiling)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    thresholds()
    prefixes()
    incidence()
    examples()
    assert count(5**3)[1] == 1 and not fmpz(5**3).is_prime()
    assert value(7, 5, 1) == 270614529 and (5,-1) not in rows()
    assert compare({-55,-21,-8,-5,1,5,6,25,94}) == (56, 9, [270614529, 4276813825])
    compare({-17,-10,3,7,19})
