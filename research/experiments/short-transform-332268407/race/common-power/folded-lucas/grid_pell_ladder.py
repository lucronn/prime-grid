"""Check a CM necessary test for the Pell sextic and count its arithmetic."""

from math import factorial
from statistics import median
from time import process_time

from flint import arb, ctx, fmpq, fmpz, fmpz_poly

from grid_pell_six import FIRST, S, WIDTH, value

CURVE_A = -237_600
CURVE_B = 45_738_000
POINT = (264, 1188, 1)
INFINITY = (1, 1, 0)


def double(p, n):
    """Jacobian doubling with six squares and three variable products."""
    x, y, z = p
    xx = x*x % n
    yy = y*y % n
    yyyy = yy*yy % n
    zz = z*z % n
    slope = (3*xx+CURVE_A*(zz*zz % n)) % n
    side = 4*x*yy % n
    left = (slope*slope-2*side) % n
    top = (slope*(side-left)-8*yyyy) % n
    return left, top, 2*y*z % n


def multiply(p, k, n):
    """Short scalar prefix in Jacobian coordinates with a fixed input."""
    if not p[2]:
        return INFINITY
    result = p
    for digit in bin(k)[3:]:
        result = double(result, n)
        if digit == "1":
            result = add(result, p, n)
    return result


def add(p, q, n):
    """Jacobian addition in the short scalar parts of the test."""
    x, y, z = p
    u, v, w = q
    if not z:
        return q
    if not w:
        return p
    zz, ww = z*z % n, w*w % n
    left = x*ww % n
    top = y*(ww*w % n) % n
    dx = (u*zz-left) % n
    dy = (v*(zz*z % n)-top) % n
    if not dx:
        return double(p, n) if not dy else INFINITY
    square = dx*dx % n
    cube = square*dx % n
    side = left*square % n
    out = (dy*dy-cube-2*side) % n
    return out, (dy*(side-out)-top*cube) % n, dx*(z*w % n) % n


def shifted_x(p, root, n):
    x, _, z = p
    denominator = z*z % n
    return (x-root*denominator) % n, denominator


def cm_filter(s, u, n):
    """All primes pass. A positive result still needs the exact Euler test."""
    b = fmpz(u) << s
    a = 22*b*b
    delta = 22*b*(2*a-1)*(a+1) % n
    q = (-476_124 % n, 99_056_628*delta % n, 1)
    r = multiply(q, u, n)
    for _ in range(s):
        r = double(r, n)
    t = double(add(r, POINT, n), n)
    root = 30*(4+12*a-6*a*a) % n
    k = 3*root % n
    h = (3*root*root+CURVE_A) % n
    tx, tz = shifted_x(t, root, n)
    x, z = shifted_x(multiply(t, 22*u*u, n), root, n)
    for _ in range(2*s):
        xx = x*x % n
        zz = z*z % n
        xz = x*z % n
        scaled = h*zz % n
        difference = (xx-scaled) % n
        x = difference*difference % n
        z = 4*xz*((xx+k*xz+scaled) % n) % n
    return (x*tz-z*tx) % n == 0


def cubic_test(s, u, n):
    """Three identical scalar powers give the two terms of the Euler comparison."""
    a = fmpz(22*u*u) << (2*s)
    first = pow(fmpz(5), a, n)
    third = pow(pow(first, a, n), a, n)
    return (first+third) % n == 0


def common_rational_trajectory():
    """Advance u by ten over the quadratic field, storing y divided by sqrt(-11)."""
    def plus(p, q):
        x, y = p
        u, v = q
        if p == q:
            slope = (3*x*x+CURVE_A)/(-22*y)
        else:
            slope = (v-y)/(u-x)
        left = -11*slope*slope-x-u
        return left, slope*(x-left)-y

    def height(p):
        x = p[0]
        return max(abs(x.numerator), x.denominator).bit_length()-1

    q = fmpq(-476_124), fmpq(99_056_628)
    twice = plus(q, q)
    four = plus(twice, twice)
    five = plus(four, q)
    step = plus(five, five)
    assert (height(four), height(step)) == (196, 1201)
    assert CURVE_A**2 < 1 << 36 and 8*CURVE_B < 1 << 36
    assert 8*factorial(7)*(1 << (7*36)) < 1 << 268
    print("Heights at [4]Q and [10]Q, target increment bits exceed 2^",
          height(four), height(step), 2*S+10)
    largest = 0
    for s in range(3):
        p = q
        for u in (1, 11, 21, 31):
            if u > 1:
                p = plus(p, step)
            x, y = p
            largest = max(largest, height(p))
            b = u << s
            n = fmpz(value(b))
            a = 22*b*b
            delta = 22*b*(2*a-1)*(a+1) % n
            left, top, z = multiply((-476_124 % n, 99_056_628*delta % n, 1), b, n)
            assert (x.numerator*z*z-x.denominator*left) % n == 0
            assert (y.numerator*z**3*delta-y.denominator*top) % n == 0
        q = plus(q, q)
        step = plus(step, step)
    print("Common rational trajectory checks and maximum floor log2 height", 12, largest)


def identities():
    b = fmpz_poly([0, 1])
    k = 22*b*b
    n = value(b)
    delta = 22*b*(2*k-1)*(k+1)
    root = 30*(4+12*k-6*k*k)
    assert not (delta*delta+11) % n
    assert not (2*k-1+2*b*(k-1)*delta) % n
    assert (2*k-1)**2+11*(2*b*(k-1))**2 == n
    assert not (root**3+CURVE_A*root+CURVE_B) % n
    assert 1188**2 == 264**3+CURVE_A*264+CURVE_B
    assert -11*99_056_628**2 == (-476_124)**3-476_124*CURVE_A+CURVE_B
    assert 4*(k-1)**2*(1+11*b*b) == n+1-2*(2*k-1)

    # Velu quotient at the kernel abscissa r, with all denominators cleared.
    d = fmpz_poly([0, 1])
    mod = d*d+11
    r = 30*(11-d)
    t = 2*(3*r*r+CURVE_A)
    v = 4*(r**3+CURVE_A*r+CURVE_B)
    assert not (3*r**4+6*CURVE_A*r*r+12*CURVE_B*r-CURVE_A**2) % mod
    assert not (16*(CURVE_A-5*t)-CURVE_A*(1+d)**4) % mod
    assert not (64*(CURVE_B-7*(v+r*t))-CURVE_B*(1+d)**6) % mod
    x, y, _ = POINT
    gap = x-r
    left = 110+2*d
    top = -4576+44*d
    assert not (left*(1+d)**2*gap**2-4*(x*gap**2+t*gap+v)) % mod
    assert not (top*(1+d)**3*gap**3-8*y*(gap**3-t*gap-2*v)) % mod
    assert not ((208*d)**2-220+476_124) % mod
    assert not (208*d*(left+476_124)-top-99_056_628*d) % mod


def benchmark(s, rows, primes):
    start = process_time()
    direct = [pow(fmpz(5), (n-1)//2, n) == n-1 for _, n in rows]
    euler_ms = 1000*(process_time()-start)
    assert direct == primes
    start = process_time()
    cubic = [cubic_test(s, u, n) for u, n in rows]
    cubic_ms = 1000*(process_time()-start)
    assert cubic == primes
    start = process_time()
    keep = [bool(cm_filter(s, u, n)) for u, n in rows]
    filter_ms = 1000*(process_time()-start)
    result = [ok and pow(fmpz(5), (n-1)//2, n) == n-1
              for ok, (_, n) in zip(keep, rows)]
    full_ms = 1000*(process_time()-start)
    assert result == primes
    return sum(keep), euler_ms, cubic_ms, filter_ms, full_ms


def controls():
    for s in (80, 100):
        rows = [(u, fmpz(value(u << s))) for u in range(1, 2561, 10)]
        assert 12*(11*rows[-1][0]**2)**6 < 1 << (2*s+2)
        primes = [bool(n.is_prime()) for _, n in rows]
        stats = [benchmark(s, rows, primes) for _ in range(3)]
        print("s, labels, primes, passed, direct/cubic/filter/full CPU ms", s, len(rows),
              sum(primes), *(round(median(records), 3) for records in zip(*stats)))


def target():
    # The bounds increase with u, so the two endpoints enclose the range.
    for u in (FIRST, FIRST+10*(WIDTH-1)):
        b = arb(u)*arb(2)**S
        k = 22*b*b
        group = 4*(k-1)**2*(1+11*b*b)
        for label, degree in (("all nonresidues", k**3-k),
                              ("universal x-test", group/4),
                              ("explicit terminal map", 4*k*k*(1+11*b*b))):
            print(label, u, "lower bound on product depth",
                  (degree.log()/arb(2).log()).ceil().unique_fmpz())
    print("Squares in power-of-two branches, CM optimistic and ordinary products",
          6*S, 19*S, 23*S)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    identities()
    common_rational_trajectory()
    controls()
    target()
    print("CPU seconds", round(process_time()-start, 3))
