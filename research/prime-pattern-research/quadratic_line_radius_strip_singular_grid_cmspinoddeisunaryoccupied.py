"""Support of exact weighted wheel positions before counting multiplicity."""

from array import array
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import expm1, gcd, isqrt, log, log1p, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from structure import primes_through


def real(p):
    return 1 if p % 8 in (1, 7) else -1


def eisenstein(p):
    return 1 if p % 3 == 1 else -1


def odd_table(limit, a, b):
    counts = array("H", [0])*limit
    for u in range(1, isqrt((limit-1)//a)+1, 2):
        offset = a*u*u
        for v in range(1, isqrt((limit-1-offset)//b)+1, 2):
            counts[offset+b*v*v] += 1
    return counts


def miniature(wheel, k, d, s):
    size, q, power = wheel << k, 1 << s, 1 << d
    limit = size*size
    first, second = (odd_table(limit, a, b) for a, b in ((1, 6), (4, 3)))
    primes = set(primes_through(limit))
    step, stride = 3*size//8, size//q
    by_grid = {start: 0 for start in grids(size, q, d, wheel)}
    stats = Counter()
    for y in range(size//4, size, 2):
        if not y % 3:
            continue
        for x in range(1-size, size, 4):
            n = 2*y*y-x*x
            if not (abs(x) < y and limit//8 <= n < limit):
                continue
            if (n+1) % (2*power) != power or gcd(n, wheel) != 1:
                continue
            base = (x % stride, size//4 + (y-size//4) % step)
            left, right = first[n], second[n]
            assert bool(left) == bool(right) and (left-right) % 2 == 0
            assert gcd(x, y) > 1 or left == right
            if not x % 3:
                stats["holes"] += 1
                assert left == right == 0
                continue
            by_grid[base] += bool(left)
            stats["selected"] += 1
            stats["negative"] += (x < 0)
            stats["occupied"] += bool(left)
            stats["odd"] += left % 2
            stats["primes"] += (n in primes)
            stats["different"] += (left != right)
            stats["occupied not odd"] += (left > 0 and left % 2 == 0)
            if n in primes:
                assert left == right == 1
            for kind, count in (("1+6", left), ("4+3", right)):
                stats[kind+" subtotal"] += count
                stats[kind+" capped"] += min(count, 2)
                if count == 1 and n not in primes:
                    stats[kind+" false"] += 1
                    assert left % 2
                    assert sum(e % 2 for _, e in factors(n)) == 1
    expected = 0
    for n in range(limit//8+power-1, limit, 2*power):
        if n % 3 != 1 or gcd(n, wheel) != 1:
            continue
        powers = factors(n)
        multiplicity = prod(e+1 if real(p) == 1 else 1-e % 2 for p, e in powers)
        if all(e % 2 == 0 or eisenstein(p) == 1 for p, e in powers):
            assert multiplicity % 2 == 0
            expected += multiplicity//2
    assert expected == sum(by_grid.values()) == stats["occupied"]
    assert stats["occupied not odd"] and stats["different"]
    assert stats["1+6 subtotal"] > stats["occupied"] > stats["primes"]
    print("Miniature, grids, extrema", (wheel, k, d, s), len(by_grid),
          min(by_grid.values()), max(by_grid.values()), dict(stats))


def product(left, right):
    return [sum(left[i]*right[n-i] for i in range(n+1)) for n in range(len(left))]


def local_series():
    tests = omissions = 0
    for alpha in (1, -1):
        for beta in (1, -1):
            expected = [sum(alpha**i for i in range(e+1)) if beta == 1 or e % 2 == 0 else 0
                        for e in range(17)]
            raw = [1]+[0]*16
            for character in (1, alpha, beta, alpha*beta):
                raw = product(raw, [character**e for e in range(17)])
            correction = [1]+[2 if (alpha, beta) == (1, -1) and e % 2 == 0 else 0
                             for e in range(1, 17)]
            squared = product(expected, expected)
            assert squared == product(raw, product(correction, correction))
            omissions += sum(a != b for a, b in zip(squared, raw))
            tests += len(squared)
    assert omissions > 0
    print("Squared Euler coefficients, missed without extra factor", tests, omissions)


def hurwitz(a, count):
    bernoulli = ((1, 6), (-1, 30), (1, 42), (-1, 30), (5, 66),
                 (-691, 2730), (7, 6), (-3617, 510), (43867, 798))
    value = sum(D(1)/D(a+24*j)**2 for j in range(count))
    x = D(a+24*count)
    value += 1/(24*x)+1/(2*x*x)
    for k, (u, v) in enumerate(bernoulli, 1):
        term = D(u)*D(24)**(2*k-1)/(v*x**(2*k+1))
        value += term
    return value, abs(term)


def l_values(count):
    partials = {a: hurwitz(a, count) for a in (1, 5, 7, 11, 13, 17, 19, 23)}
    print("Terms per class, Euler-Maclaurin tail", count, sum(v[1] for v in partials.values()))
    return [sum(v[0]*eisenstein(a)*real(a)**k for a, v in partials.items()) for k in (1, 0)]


def independent_counts(primes):
    """Numerical cross-check using an independent L-value calculation."""
    with localcontext() as context:
        context.prec = 72
        pi = D("3.141592653589793238462643383279502884197169399375105820974944592307816406")
        log_unit = (D(1)+D(2).sqrt()).ln()
        control, values = l_values(32), l_values(64)
        assert all(abs(a-b) < D("1e-28") for a, b in zip(control, values))
        for k, denominator in enumerate(values):
            ratio = D(1)
            for p in primes:
                alpha, beta = real(p), eisenstein(p)*real(p)**k
                if alpha == beta == 1:
                    ratio *= D(p-1)/(p+1)
                elif alpha == 1:
                    ratio *= D((p+1)**2)/(p*p+1)
                elif beta == 1:
                    ratio *= D(p*p-1)/(p*p+1)
            mean = 7*D(2**15)*pi*pi*log_unit*ratio/(108*denominator)
            print("Integer reference, γ L(2), grid, batch", ("4+3", "1+6")[k],
                  f"{denominator:.25f}", f"{mean:.16f}", f"{681*mean:.14f}")


def occupancy(primes):
    k, d = 166_490_646, 111_490_646
    max_primes = 710_000
    assert len(primes)+2*((1 << 23)//24+1) < max_primes
    assert 23*max_primes < k-d-50
    assert 6*max_primes+4000+(d+3)//3+1+d - 31*(2*k-2)//64 < -8_000_000
    assert 2*(1 << 15)*7 < 1 << 20
    # Rational endpoints from the mean article and ln(2)=2 atanh(1/3).
    pi_lower = F(3141592653589793238462643, 10**24)
    log_lower = F(881373587019543025232609, 10**24)
    tiny = F(1, 10**24)
    series = 2*sum(F(1, (2*i+1)*3**(2*i+1)) for i in range(32))
    log2_low = F(6931471805599, 10**13)
    log2_high = F(6931471805600, 10**13)
    assert log2_low < series < series+F(3, 3**65) < log2_high
    tail = 4*(F(1, 65536**2)+F(1, 24*65536))
    special = [p for p in primes if p % 24 in (17, 23)]
    ratio = F(prod(p+1 for p in special), prod(p-1 for p in special))
    factor = (7*(1 << 14)*ratio)**2/27
    bottom = factor*pi_lower*log_lower/(2*k*log2_high+1024)
    top = factor*(pi_lower+tiny)*(log_lower+tiny)/((2*k-2)*log2_low-1024)/(1-tail)**2
    scale = 10**10
    def floor_root(v):
        return isqrt(v.numerator*scale*scale//v.denominator)
    low, high = floor_root(bottom)-1, floor_root(top)+2
    assert 4*scale < low < high < 7*scale
    print("Special primes, grid outward 1e-10, batch", len(special), low, high, 681*low, 681*high)
    for debit in (1, 3):
        cap = 681*high*1000//(debit*scale)+1
        print("Loss in thousandths, occupied cap, returned pair cap, seconds per returned pair",
              debit, cap, 2*cap, *(round(seconds/(2*cap), 7) for seconds in (15612801, 17612443)))


def maximum(q):
    sizes = []
    denominator = 2048
    for z in range(256):
        size = 0
        for row in (0, 1):
            lo = q*(512+3*(256*row+z))
            hi = lo+3*q
            radius = q*denominator
            inside = isqrt(max(0, 2*lo*lo-radius*radius))//denominator
            outside = 1+isqrt(min(hi*hi, 2*hi*hi-radius*radius//8)-1)//denominator
            size += 2*((2*(outside-inside)+2)//3)
        sizes.append(size)
    return max(sizes)


def power_bound(x, exponent, scale, upward):
    result = scale
    rounding = scale-1 if upward else 0
    while exponent:
        if exponent % 2:
            result = (result*x+rounding)//scale
        x = (x*x+rounding)//scale
        exponent //= 2
    return result


def exponential(n, b, p, debit):
    # Floating-point selection followed by a directed integer certificate.
    best = []
    for j in range(1, 3001):
        lv = log1p(j/10**6)
        log_moment = n*log1p(float(p)*expm1(b*lv))
        best.append(((log_moment+log(1000/debit))/lv, j))
    threshold, j = min(best)
    cap = int(threshold)
    scale = 1 << 144
    low = scale*(10**6+j)//10**6
    upper = power_bound(low+1, b, scale, True)
    moment = scale + ((upper-scale)*p.numerator+p.denominator-1)//p.denominator
    joint = power_bound(moment, n, scale, True)
    assert 1000*joint < debit*power_bound(low, cap+1, scale, False)
    return cap, j


def convex(n, b, p, debit):
    """Binomial probabilities and stop-loss means with one common denominator."""
    a, d = p.numerator, p.denominator
    denominator = d**n
    mass = (d-a)**n
    cdf = 0
    excess = n*a*(denominator//d)
    candidates = []
    for t in range(11):
        assert excess >= 0
        cap = t*b+1000*b*excess//(debit*denominator)
        candidates.append((cap, t))
        cdf += mass
        excess -= denominator-cdf
        mass = mass*(n-t)*a//((t+1)*(d-a))
    return min(candidates)


def finite_check():
    def extend(old, small):
        answer = [0]*(len(old)+len(small)-1)
        for i, mass in enumerate(old):
            for j, multiplier in enumerate(small):
                answer[i+j] += mass*multiplier
        return answer

    original = endpoints = [1]
    tests = strict = 0
    for n in range(1, 8):
        original = extend(original, (2, 1, 0, 1))
        endpoints = extend(endpoints, (2, 0, 0, 1))
        for threshold in range(3*n+1):
            def loss(distribution):
                return sum(max(0, i-threshold)*v for i, v in enumerate(distribution))
            left, right = 3**n*loss(original), 4**n*loss(endpoints)
            assert left <= right
            tests += 1
            strict += left < right
    assert strict
    print("Convex comparisons, strict", tests, strict)


def caps():
    for n, q, b in ((681, 16384, 22298), (603, 16384, 22298), (7997, 1024, 1396)):
        assert maximum(q) == b
        mean = F(5244096*q, 10**6*16384)
        p = mean/b
        print("Draws, q, active maximum, mean upper", n, q, b, float(mean))
        for debit in (1, 3):
            exp_bound = exponential(n, b, p, debit)
            cap, t = convex(n, b, p, debit)
            markov = int(1000*n*mean/debit)
            assert cap < markov and exp_bound[0] < markov
            print("Loss, Markov, exponential (cap,j), convex (cap,t), returned cap, seconds",
                  debit, markov, exp_bound, (cap, t), 2*cap,
                  *(round(seconds/(2*cap), 6) for seconds in (15612801, 17612443)))


if __name__ == "__main__":
    finite_check()
    caps()
    local_series()
    for params in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        miniature(*params)
    wheel = [p for p in range(5, 65537, 2) if (real(p) == 1 or p <= 1024)
             and all(p % n for n in range(3, isqrt(p)+1, 2))]
    assert len(wheel) == 3352
    independent_counts(wheel)
    occupancy(wheel)
