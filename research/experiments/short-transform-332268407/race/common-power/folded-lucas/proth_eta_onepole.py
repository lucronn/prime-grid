"""Check simple poles, the partial Bernoulli identities and held-out escapes."""

from itertools import product
from math import gcd, isqrt

from flint import ctx, fmpz, nmod_poly


X = nmod_poly([0, 1], 3)
QUARTIC = (0, 0, 1, 1, 0, 0, -1, -1)
NUM = (X**2 - 1) * (X**2 + 1)**2
DEN = X**6 - X**5 - X**3 - X + 1
OLD_MISSES = [161, 2369, 3521, 6785, 20225, 33281, 157697]


def coefficients(n, numerator, denominator, period):
    """Return the repeating coefficients at positions 1 through n-1."""
    assert pow(X, period, denominator) == 1
    quotient, remainder = divmod(numerator, denominator)
    assert quotient.degree() <= 0
    g, inverse, _ = (pow(X, n, denominator)-1).xgcd(denominator)
    assert g == 1
    h = (-inverse*remainder) % denominator
    block, rem = divmod((remainder-h)*(1-X**period), denominator)
    assert not rem and block.degree() < period
    assert block[0] + quotient[0] == 0
    table = tuple((0, 1, -1)[int(block[i])] for i in range(period))

    # Verify the wrapped coefficient equations directly. After the
    # numerator and denominator end, one period covers all later rows.
    size = denominator.degree()
    for i in range(min(n, size + period + 1)):
        value = 0
        for j in range(size+1):
            k = (i-j) % n
            if k:
                value += int(denominator[j]) * table[k % period]
        assert (value-int(numerator[i])) % 3 == 0
    return table


def tests(n):
    """Keep the first failing orbit and its signed integer sum for each probe."""
    assert n % 24 == 17
    assert coefficients(n, X**3-X, X**4+1, 8) == QUARTIC
    sextic = coefficients(n, NUM, DEN, 28)
    seen = bytearray(n)
    failures = [None, None, None]
    for start in range(1, n):
        if seen[start]:
            continue
        x = start
        first = second = third = 0
        while not seen[x]:
            seen[x] = 1
            first += 2*x-n
            second += QUARTIC[x % 8]
            third += sextic[x % 28]
            x = 3*x % n
        assert x == start and first % n == 0
        for i, value in enumerate((first//n, second, third)):
            if value % 3 and failures[i] is None:
                failures[i] = (start, value)
        if all(failures):
            break
    return failures


def benchmark():
    old = {1+(h << m) for m in range(4, 12) for h in range(1, min(100, 2**m))
           if (h << m) % 24 == 16}
    assert len(old) == 118
    controls = {n for n in range(17, 300_001, 24) if ((n-1) & (1-n))**2 > n-1}
    assert old <= controls and len(controls) == 267
    primes = 0
    escaped = {}
    for n in sorted(controls):
        first, second, third = tests(n)
        if all(n % i for i in range(2, isqrt(n)+1)):
            assert not (first or second or third)
            primes += 1
        elif first is None:
            escaped[n] = second, third
    assert primes == 77 and len(escaped) == 17
    assert sorted(old.intersection(escaped)) == OLD_MISSES
    assert [n for n, (second, _) in escaped.items() if not second] == [26369, 105473, 257537]
    assert all(third for _, third in escaped.values())
    print("Controls, primes, single-pole escapes", len(controls), primes, len(escaped))
    print("Quartic failing orbits on the original seven", [escaped[n][0] for n in OLD_MISSES])
    print("Single plus quartic escapes and their sextic rejections",
          [(n, third) for n, (second, third) in escaped.items() if not second])


def degree_five_controls():
    # Exhaust the trace quadratics. Compute the rational functions by
    # polynomial division and direct cyclic multiplication here.
    n = 257_537
    modulus = X**n - 1
    checked = 0
    for a, b in product(range(3), repeat=2):
        if any((t*t + b*t + a) % 3 == 0 for t in range(3)):
            continue
        denominator = (X**2+1)**2 + b*X*(X**2+1) + a*X**2
        g, inverse, _ = denominator.xgcd(modulus)
        assert g == 1
        for numerator in (X*(X**2-1), X**4-1):
            rhs = (inverse*numerator) % modulus
            assert denominator*rhs % modulus == numerator and rhs[0] == 0
            seen = bytearray(n)
            for start in range(1, n):
                if seen[start]:
                    continue
                x, total = start, 0
                while not seen[x]:
                    seen[x] = 1
                    total += int(rhs[x])
                    x = 3*x % n
                assert total % 3 == 0
            checked += 1
    assert checked == 6
    print("All six quadratic-trace probes pass", n)


def class_number(d):
    """Reduced forms for the fundamental discriminants -q and -8q."""
    count = 0
    for b in range(d % 2, isqrt(d//3)+1, 2):
        ac = (d + b*b)//4
        divisors = [1]
        for p, e in fmpz(ac).factor():
            divisors = [a*int(p)**k for a in divisors for k in range(e+1)]
        for a in divisors:
            if a < b or a*a > ac:
                continue
            assert gcd(a, b, ac//a) == 1
            count += 1 + (0 < b < a and a*a < ac)
    return count


def class_checks():
    chi8 = (0, 1, 0, -1, 0, -1, 0, 1)
    assert all(sum(t*chi8[(i+t) % 8] for t in range(8)) == 8*QUARTIC[i]
               for i in range(8))
    for q in (23, 503, 3767, 36791, 115127, 314807):
        n = 7*q
        order = (q-1)//2
        assert fmpz(q).is_prime() and q % 24 == 23 and gcd(order, 6) == 1
        assert pow(3, order, q) == 1
        assert all(pow(3, order//int(p), q) != 1 for p, _ in fmpz(order).factor())
        h, twist = class_number(q), class_number(8*q)
        sextic = coefficients(n, NUM, DEN, 28)
        sums = []
        for start in (1, 7):
            x, a, b, c = start, 0, 0, 0
            while True:
                a += 2*x-n
                b += QUARTIC[x % 8]
                c += sextic[x % 28]
                x = 3*x % n
                if x == start:
                    break
            factor = 1-int(fmpz(7).jacobi(q)) if start == 1 else 1
            assert a == -n*h*factor and 2*b == -twist*factor
            sums.append(c)
        print("n, class numbers, sextic sums", n, h, twist, sums)
        if n == 805889:
            assert h % 3 == 0 and twist % 3 and all(t % 3 == 0 for t in sums)
        if n == 2203649:
            assert (h, twist, sums) == (561, 492, [591, -561])
            assert tests(n) == [None, None, None]


if __name__ == "__main__":
    ctx.threads = 1
    assert pow(X, 14, DEN) == X*0-1 and DEN.gcd(X**4-1) == 1
    benchmark()
    degree_five_controls()
    class_checks()
