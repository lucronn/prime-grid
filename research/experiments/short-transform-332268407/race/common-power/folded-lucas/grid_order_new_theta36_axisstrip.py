"""Exact public arithmetic-strip counts for the 13 modulo 24 prefix grid."""
from math import isqrt
from time import process_time_ns

from flint import ctx, fmpz


def modulus(n):
    """Least power of four M with M^3 >= 8n."""
    return 1 << (2*(((8*n-1).bit_length()+5)//6))


def strip_root(target, m):
    """Choose u = 1 mod 4 with u^2 equal to target modulo 2m."""
    assert target % 8 == 1
    # u = 1+4w, so w+2w^2 = (target-1)/8 modulo m/4.
    rhs = (target-1)//8
    w = rhs % 2
    precision = 2
    while precision < m//4:
        precision = min(precision**2, m//4)
        correction = (w+2*w*w-rhs)*pow(1+4*w, -1, precision)
        w = (w-correction) % precision
    return (1+4*w) % m


def strip_points(n, m, v):
    """Contributions from the two public horizontal residue classes ±v mod m."""
    target = n-12*v*v
    u = strip_root(target, m)
    assert (target-u*u) % (2*m) == 0
    inverse = pow(u+m//2, -1, m)
    a = 12*v*inverse % m
    c = ((target-u*u)//(2*m))*inverse % m

    # Find e = d*a mod m with both coefficients bounded by sqrt(m).
    previous, e = m, a
    last, d = 0, 1
    while e*e > m:
        quotient, remainder = divmod(previous, e)
        previous, e = e, remainder
        last, d = d, last-quotient*d
    assert 0 < d*d <= m and (d*a-e) % m == 0
    period = m*m
    intercept = (d*u+e*v+m*d*c+period//2) % period-period//2
    length = 12*d*d+e*e
    discriminant = length*n-12*intercept*intercept
    if discriminant < 0:
        return
    root = isqrt(discriminant)
    if root*root != discriminant:
        return
    for signed in (root, -root) if root else (0,):
        x, rx = divmod(12*d*intercept+e*signed, length)
        y, ry = divmod(e*intercept-d*signed, length)
        if not rx and not ry and x % m == u and y % m == v:
            assert x*x+12*y*y == n and x and y
            yield abs(x), abs(y)


def strips(n):
    assert n % 24 == 13
    m = modulus(n)
    assert m**3 >= 8*n > (m//4)**3
    return sorted(point for v in range(1, m//2, 2) for point in strip_points(n, m, v))


def rows(n):
    points = []
    for y in range(1, isqrt(n//12)+1, 2):
        square = n-12*y*y
        x = isqrt(square)
        if x*x == square:
            points.append((x, y))
    return sorted(points)


def horizontal_count(n):
    return (isqrt(n//12)+1)//2


def reduced():
    q = 503
    step, offset = 24*q, 1+12*q
    k = ((1 << 20)+step-1)//step
    labels = primes = points = marks = odd_prefixes = checks = ordinary = 0
    for stride in (2*k, 2*k+1, 3*k-1):
        for start in range(k, 2*k):
            parity = reference = 0
            for j in range(6):
                n = offset+step*(start+j*stride)
                assert 1 << 20 < n < q**3
                observed = strips(n)
                direct = rows(n)
                assert observed == direct
                prime = bool(fmpz(n).is_prime())
                assert not prime or len(observed) == 1
                parity ^= len(observed) % 2
                # Every label is nonsquare. Strict divisor pairs give the Euler bit.
                reference ^= sum(n % d == 0 for d in range(1, isqrt(n)+1, 2)) % 2
                assert parity == reference
                labels += 1
                primes += prime
                points += len(observed)
                marks += len(observed) % 2
                odd_prefixes += parity
                checks += modulus(n)//4
                ordinary += horizontal_count(n)
    print("Prefixes, primes, points, marks, odd prefixes, strips, ordinary rows",
          labels, primes, points, marks, odd_prefixes, checks, ordinary)


def prefix_fixture():
    """The certified prime from the 45-million-label binary prefix replay."""
    n = 226_582_736_017_597
    assert fmpz(n).is_prime()
    start = process_time_ns()
    observed = strips(n)
    middle = process_time_ns()
    direct = rows(n)
    end = process_time_ns()
    assert observed == direct and len(observed) == 1
    print("Fixture prime, pairs, strips, rows, strip CPU ms, row CPU ms", n, observed,
          modulus(n)//4, horizontal_count(n), (middle-start)/1e6, (end-middle)/1e6)
    # Count full-size strips by exponents alone, without allocating a large label.
    bits = 332_192_810
    lower = 2*((bits+3+5)//6)-2
    upper = 2*((bits+27+3+5)//6)-2
    assert (lower, upper) == (110_730_936, 110_730_946)
    print("Prize strip exponents, minimum and maximum", lower, upper)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    reduced()
    prefix_fixture()
