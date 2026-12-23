"""Reverse the two norm equations to build eighth roots and test deeper lifts."""
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_parallel_transfer import smooth_constant
from grid_strip_holdout import small_primes


BOUND = 2_000_000
BASE = 2_000_003
M = 160_044_210


def inverse_points():
    bad = bytearray(BOUND+1)
    for q in small_primes(BOUND):
        if q > 65_536:
            bad[q::q] = bytes([1])*(BOUND//q)
    points = []
    for t in range(1, isqrt(BOUND)+1, 2):
        for k in range(1, isqrt(BOUND//2)+1):
            a = t*t+2*k*k
            x = 4*t*k
            if a+x > BOUND:
                break
            if a <= x or t*k % 3 or gcd(t, k) > 1:
                continue
            if bad[a] or bad[a-x] or bad[a+x]:
                continue
            y = abs(t*t-2*k*k)
            b = a*a-x*x
            assert x*x+2*y*y == 2*a*a and 0 < y < a
            assert gcd(a*b, 6) == gcd(a, b) == gcd(a-x, a+x) == 1
            assert a*a > b and a*a < 2**18*b
            points.append((a, b, x, y))
    assert len(points) == len({(a,b) for a,b,x,y in points}) == 22_135
    return sorted(points)


def full_size(points):
    """Compute small reductions, never the large modulus or its full power."""
    scale = smooth_constant()
    common = scale*(fmpz.primorial_ui(BOUND)//6)
    assert common.bit_length() == 3_026_094 and fmpz(BASE).is_prime()
    t = pow(2, M//2, BASE)*int(common % BASE) % BASE
    c = t*t*(1+144*t*t) % BASE
    assert (t,c) == (673465,1936628)
    bits = M//2+common.bit_length()-1
    lower = (4*bits*arb(2).log()+2*arb(12*24).log())/arb(10).log()
    upper = (4*(bits+1)*arb(2).log()+2*arb(13*24*2**18).log())/arb(10).log()
    assert lower > 99_999_999
    passed = 0
    for a,b,x,y in points:
        assert scale % a == scale % b == 0
        n = (b*b+c*(24*a*a)**2) % BASE
        symbol = pow(n, (BASE-1)//2, BASE)
        assert symbol in (1, BASE-1)
        passed += symbol == BASE-1
    assert passed == 11_072
    print("Labels, negative symbols, example", len(points), passed, points[0])
    print("Decimal log bounds", float(lower), float(upper))


def reduced(points):
    positive = negative = primes = square_hits = 0
    seen = set()
    for a,b,x,y in points[::11]:
        # Keep every denominator a unit by including its odd factors in L.
        common = b*(x//(x & -x))*y
        w = 24*a*a*(common//b)
        u = 12*common*w
        m = (u*u+1).bit_length()
        m += (2-m) % 4
        t = common << (m//2)
        r = 1 << m
        big_w = 1+144*t*t
        n = 1+r*big_w*w*w
        assert n not in seen and n % 24 == 1
        seen.add(n)
        assert w*w < r and u*u+1 < r
        left = t*24*a*x//b
        right = t*24*a*y//b
        assert (1+r*u)**2+left**2 == n == (1-r*u)**2+2*right**2
        i = (1+r*u)*pow(left,-1,n) % n
        s = (1-r*u)*pow(right,-1,n) % n
        z = (i-1)*pow(s,-1,n) % n
        assert s*s % n == n-2 and z*z % n == i and i*i % n == n-1
        sign = fmpz(BASE).jacobi(n)
        assert sign in (-1, 1)
        if sign == 1:
            positive += 1
            continue
        negative += 1
        # Common multiplier here has odd ratio b to w/8.
        multiplier = 3*common*a*a
        assert multiplier*8 == b*w
        v = pow(BASE, r*big_w*multiplier**2*8, n)
        hit = v in (z,n-z,z*i % n,-z*i % n)
        prime = bool(fmpz(n).is_prime())
        assert hit == prime == (pow(BASE, n//2, n) == n-1)
        assert gcd(v**4+1, n) == (n if prime else 1)
        primes += prime
        if prime:
            # A concrete field does have 16th roots at a prime.
            root = pow(BASE, (n-1)//16, n)
            assert pow(root, 8, n) == n-1
            square_hits += root*root % n in (z,n-z,z*i % n,-z*i % n)
    assert square_hits == primes > 0
    print("Reduced labels, positive/negative signs, primes", len(seen), positive, negative, primes)


def descent_checks():
    for p, expected in ((3,2), (5,6), (7,8)):
        size = 1+sum((y*y-x*(x*x+8*x+8)) % p == 0 for x in range(p) for y in range(p))
        assert size == expected
    residues = {i*i % 16 for i in range(16)}
    for a in range(16):
        for b in range(16):
            if (a|b) % 2 == 1:
                assert (-a**4+8*a*a*b*b-8*b**4) % 16 not in residues
    # Test the second descent's parametrization and its square-class identity.
    for t in range(1, 256):
        for k in range(3*t, 3*t+10):
            h = 2*k*k-t*t
            x = 2*k*k+t*t
            a = 4*t*k
            assert a*a == 2*(x*x-h*h)
            assert 2*a*(x+a) == (2*t)*((2*t)**2+8*(2*t)*k+8*k*k)*k
    print("Descent curve reductions and square classes checked")


def local_test():
    """Every irreducible factor gets a simple root modulo a prime not 1 mod 16."""
    var = fmpz_poly([0,1])
    primes = [p for p in small_primes(5000) if p > 3 and p % 16 != 1]
    count = split = 0
    # Includes both orientations of the Q(zeta_8) field, the usual odd j,
    # and a separate case with x=9/7, y=sqrt(17)/7, N(x+y)=(8/7)^2.
    for a,b in ((24*19**2,217), (216,7), (1009,1), (49,1), (147,4)):
        for e in (1,2,4,8):
            for numerator, denominator in ((1,1), (2,3), (1,168)):
                u = numerator*var**e
                f = (b*denominator**2)**2+a*a*u*u*(denominator**2+144*u*u)
                _, factors = f.factor()
                split += len(factors) > 1
                for g, multiplicity in factors:
                    assert multiplicity == 1
                    derivative = g.derivative()
                    witness = next((p for p in primes if any(
                        g(x) % p == 0 and derivative(x) % p for x in range(p)
                    )), None)
                    assert witness is not None, (a,b,e,numerator,denominator,g)
                    count += 1
    print("Simple-root witnesses, reducible substitutions", count, split)


def coefficients():
    d = 32768
    for k in range(13):
        e = 1 << k
        steps = 4*d//e
        bits = 8*512+8*(d+1).bit_length()+1+368*steps
        assert (bits+240)*e < 83_048_000-60
    print("Specialization bounds checked through degree", d)


def single_case(points):
    """A prize-size specialization where all 4,096-fold lift bounds apply."""
    a,b,x,y = 163,25273,36,161
    assert (a,b,x,y) in points
    scale_bits = 4096*20276
    w = 24*a*a
    u = 12*b*w
    count = 0
    for p in small_primes(BOUND):
        r = pow(2,2*scale_bits,p)
        n = (1+r*w*w*(1+144*r*b*b)) % p
        assert n
        if p == 5:
            assert pow(n,2,p) == 4
        count += 1
    assert count == 148_933
    bottom = (4*scale_bits*arb(2).log()+2*arb(u).log())/arb(10).log()
    top = (4*scale_bits*arb(2).log()+arb(u*u+1).log())/arb(10).log()
    assert int(bottom.floor().unique_fmpz()) == int(top.floor().unique_fmpz())
    print("Checked small primes, w, u, log10 N", count, w, u, float(bottom))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 128
    ctx.threads = 1
    begin = process_time()
    rows = inverse_points()
    full_size(rows)
    reduced(rows)
    descent_checks()
    local_test()
    coefficients()
    single_case(rows)
    print("CPU seconds", round(process_time()-begin,4))
