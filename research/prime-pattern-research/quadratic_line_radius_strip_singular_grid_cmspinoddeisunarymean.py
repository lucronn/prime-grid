"""Integer pair means for the two unary products on the centered wheel."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import comb, factorial, gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from structure import primes_through


SCALE = 1 << 112


def real(n):
    return 1 if n % 8 in (1, 7) else -1


def eisenstein(n):
    return 1 if n % 3 == 1 else -1


def character(n, discriminant):
    if gcd(n, 6) != 1:
        return 0
    return eisenstein(n)*(real(n) if discriminant == -24 else 1)


def ideals(factorization, chi):
    value = 1
    for prime, exponent in factorization:
        value *= exponent+1 if chi(prime) == 1 else 1-exponent % 2
    return value


def odd_pairs(n, a, b):
    count = 0
    for v in range(1, isqrt(n//b)+1, 2):
        u = isqrt((n-b*v*v)//a)
        count += u % 2 and a*u*u+b*v*v == n
    return count


def pair_counts(n):
    return odd_pairs(n, 1, 6), odd_pairs(n, 4, 3)


def miniature(wheel, k, d, s):
    size, q, power = wheel << k, 1 << s, 1 << d
    starts = list(grids(size, q, d, wheel))
    seen = Counter()
    totals = Counter()
    for x0, y0 in starts:
        for y in (y0, y0+3*size//8):
            for i in range(-q, q):
                x = x0+i*size//q
                n = 2*y*y-x*x
                if abs(x) >= y or not size*size//8 <= n < size*size:
                    continue
                counts = pair_counts(n)
                if not x % 3:
                    assert counts == (0, 0)
                    totals["holes"] += 1
                    continue
                assert counts[0] % 2 == counts[1] % 2
                seen[n] += 1
                totals["selected"] += 1
                totals["different"] += counts[0] != counts[1]
                totals["first"] += counts[0]
                totals["second"] += counts[1]

    predicted = Counter()
    first = second = 0
    for n in range(size*size//8+power-1, size*size, 2*power):
        if n % 3 != 1 or gcd(n, wheel) != 1:
            continue
        factorization = factors(n)
        a = ideals(factorization, real)
        b = ideals(factorization, lambda p: real(p)*eisenstein(p))
        c = ideals(factorization, eisenstein)
        assert a % 2 == b % 2 == c % 2 == 0
        if a:
            predicted[n] = a//2
            assert pair_counts(n) == (b//2, c//2)
        first += a*b//4
        second += a*c//4
    assert seen == predicted
    assert (first, second) == (totals["first"], totals["second"])
    print("Miniature, starts, distinct", (wheel, k, d, s), len(starts), len(seen), dict(totals))


def local_factors():
    checks = misses = 0
    for a in (-1, 1):
        for b in (-1, 1):
            series = [1]+[0]*8
            for multiplier in (1, a, b, a*b):
                for j in range(1, len(series)):
                    series[j] += multiplier*series[j-1]
            for j in range(9):
                expected = sum(a**i for i in range(j+1))*sum(b**i for i in range(j+1))
                below = series[j-2] if j >= 2 else 0
                assert series[j]-a*b*below == expected
                misses += series[j]-below != expected
                checks += 1
    assert misses > 0
    print("Local checks, wrong denominator", checks, misses)


def l_interval(discriminant):
    """Use periodic antiderivatives and positive finite differences of 1/n²."""
    start = 4096
    steps = 16
    lower = F(sum(character(n, discriminant)*SCALE//(n*n) for n in range(1, start)), SCALE)
    weights = [F(character(n, discriminant)) for n in range(1, 25)]
    for j in range(steps):
        partial = []
        total = 0
        for weight in weights:
            total += weight
            partial.append(total)
        assert total == 0
        mean = sum(partial)/24
        weights = [x-mean for x in partial]
        difference = sum(F((-1)**i*comb(j, i), (start+i)**2) for i in range(j+1))
        lower -= weights[(start-2) % 24]*difference
    error = F(24**steps*factorial(steps), start**(steps+1))
    assert error < F(1, 1 << 85)
    return lower-error, lower+error+F(start, SCALE)


def intervals():
    # The displayed decimal bounds are also checked below by converging series.
    pi_lower = F(3141592653589793238462643, 10**24)
    log_lower = F(881373587019543025232609, 10**24)
    eps = F(1, 10**24)
    def atan_inverse(n):
        return sum(F((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(24))

    approx = 16*atan_inverse(5)-4*atan_inverse(239)
    assert pi_lower < approx-20*F(1, 5**49) < approx+20*F(1, 5**49) < pi_lower+eps
    root = isqrt(2*10**60)
    t = F(root, 10**30)-1
    value = 2*sum(t**(2*i+1)/(2*i+1) for i in range(40))
    assert log_lower < value < value+F(4, 10**30)+4*t**81 < log_lower+eps
    return pi_lower, pi_lower+eps, log_lower, log_lower+eps


def display(x):
    with localcontext() as context:
        context.prec = 23
        return Decimal(x.numerator)/Decimal(x.denominator)


def bounds():
    pi, pi_up, log, log_up = intervals()
    primes = [p for p in primes_through(65536) if p > 3 and (real(p) == 1 or p <= 1024)]
    for discriminant, name in ((-3, "1,6"), (-24, "4,3")):
        l_min, l_max = l_interval(discriminant)
        bottom, top = SCALE, SCALE
        for p in primes:
            a, gamma = real(p), character(p, discriminant)
            b = a*gamma
            numerator = (p-1)*(p-a)*(p-b)*(p-gamma)
            denominator = (p*p-gamma)*((p-1)**2 if a == 1 else p*p-1)
            bottom = bottom*numerator//denominator
            top = (top*numerator+denominator-1)//denominator
        lower = 7*(1 << 15)*pi**2*log*bottom/(108*SCALE*l_max)-F(1, 1 << 256)
        upper = 7*(1 << 15)*pi_up**2*log_up*top/(108*SCALE*l_min)+F(1, 1 << 256)
        assert upper-lower < F(1, 10**17)
        print("Form, L value, mean, batch", name, display(l_min), display(lower), display(681*upper))
        for debit in (1, 3):
            cap = 681*upper*1000//debit+1
            print("Loss in thousandths, cap, milliseconds", debit, cap,
                  *(round(1000*seconds/cap, 6) for seconds in (15612801, 17612443)))
    k, d, wheel_count = 166490646, 111490646, len(primes)
    # Contour error relative to X/D, and smoothing error after normalization.
    assert 6*wheel_count+4000+(d+3)//3+1+d - 31*(2*k-2)//64 < -4_000_000
    print("Original wheel primes", wheel_count)


if __name__ == "__main__":
    assert pair_counts(7*5**2) == (3, 1)
    assert pair_counts(7*13**2) == (1, 3)
    local_factors()
    for params in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        miniature(*params)
    bounds()
