"""Integer and exact-rational checks for primitive aliases on a thin GFN arc."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, factorial, gcd, isqrt, prod


PERIODS = ((4, 6), (3, 5, 8), (6, 10, 15), (4, 9, 12))
BANS = ((3, 5), (5, 7), (3, 5, 7))


def physical():
    # Bound the physical sizes using short exponents, never constructing a target.
    x_bits = 166_096_403
    width = 26_000_000
    assert 6*(width+6) < x_bits
    assert x_bits//2-width-4 == 57_048_197
    step_bits = 3_157_899+(20_971_520+1)//4
    log_n = width-step_bits
    primes = 15_000_000
    assert (4*15_000_000)**15 > (1 << 334)*11**15
    assert 334_000_000 > 333_192_840
    assert log_n-primes > 2_599_000
    odd_primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
    assert 14*prod(p-1 for p in odd_primes) < 4*prod(odd_primes)
    tail = 12_840_000
    assert (56*tail)**1284 > 11**1284 * 2**33320
    tighter = tail+(2 << len(odd_primes))
    assert log_n-tighter == 4_726_453
    assert primes+1 < 2**24
    assert 17**128*2**192 < factorial(128)
    terms = sum(comb(primes, k) for k in range(128))
    s = 8_798_438
    assert terms.bit_length() == 2319
    assert 2*s+terms.bit_length() < log_n-25
    print("log n lower, exact exponent, terms bits, signed exponent",
          log_n, log_n-tighter, terms.bit_length(), s)


def cube_floor(x):
    lo, hi = 0, 1 << ((x.bit_length()+2)//3)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**3 <= x:
            lo = mid
        else:
            hi = mid
    return lo


def nearest(value):
    lo = isqrt(value)
    return lo+(value-lo*lo > lo)


def arcs():
    total = removed = fails = stricter = 0
    for base in range(10, 51, 2):
        y = base**8
        x = y*y
        n = x*x+1
        d = (y & -y).bit_length()-1
        top = cube_floor(y-1)
        for wheel in (1, 3, 15):
            step = wheel << ((d+1)//4)
            modulus = wheel << d
            assert 4*step**4 % modulus == 4*y*step % modulus == 0
            for t in range(top-top % step, 0, -step):
                if (64*t)**3 < 63**3*y:
                    break
                a, b = x-2*t*t, 2*y*t-1
                z = a*a+b*b-n
                assert z == 4*t*(t**3-y) < 0 and z % modulus == 0
                assert 1 < b < a < x and a % 2 == 0 and b % 2 == 1
                assert nearest(n-b*b) == a and nearest(n-a*a) == b
                assert gcd(a, b) == gcd(2*x*x-1, b)
                total += 1
                removed += gcd(a, b) != 1
                stricter += z % (wheel << (4*d)) != 0
        t = top//4
        fails += nearest(n-(x-2*t*t)**2) != 2*y*t-1
    assert 0 < removed < total and fails and stricter
    print("Arc pairs, nonprimitive, full dyadic failures, distant rounding failures",
          total, removed, stricter, fails)


def circles():
    rows = primes = positions = imprimitive = 0
    for base in range(98, 161, 2):
        x = base*base
        n = x*x+1
        if any(n % d == 0 for d in range(2, 33)):
            continue
        prime = all(n % d for d in range(33, x+1, 2))
        count = 0
        for a in range(2, x+1, 2):
            b = isqrt(n-a*a)
            positions += 1
            if a*a+b*b == n:
                count += gcd(a, b) == 1
                imprimitive += gcd(a, b) != 1
        assert count % 2 == prime
        rows += 1
        primes += prime
    print("Circles, prime, tested even coordinates, imprimitive solutions",
          rows, primes, positions, imprimitive)


def allowed(j, bans):
    return all(j % p != 1 for p in bans)


def spans_origin(periods, bans, field, start):
    """Directly test the forbidden-class recurrence implication by elimination."""
    def row(j):
        return [int(j % m == i) for m in periods for i in range(m)]

    basis = {}

    def reduce_row(values):
        for i, value in enumerate(values):
            if not value:
                continue
            if i not in basis:
                scale = pow(value, -1, field)
                basis[i] = [(v*scale) % field for v in values]
                return False
            for k in range(i, len(values)):
                values[k] = (values[k]-value*basis[i][k]) % field
        return True

    for j in range(start, start+(sum(periods) << len(bans))):
        if allowed(j, bans):
            reduce_row(row(j))
    return reduce_row(row(0))


def average_table(values, live, modulus):
    sums = defaultdict(int)
    counts = Counter()
    for j in live:
        sums[j % modulus] += values[j]
        counts[j % modulus] += 1
    return {a: Fraction(sums[a], counts[a]) for a in sums}


def projections(periods, bans):
    # A complete CRT period permits independent checks without sampling.
    length = prod(bans)
    for m in periods:
        length *= m//gcd(m, length)
    live = [j for j in range(length) if allowed(j, bans)]
    values = [sum(((j % m+2)**3+5*m) % 13-6 for m in periods)
              for j in range(length)]
    divisors = {d for m in periods for d in range(1, m+1) if m % d == 0}
    parts = {}
    for d in sorted(divisors):
        averages = average_table(values, live, d)
        parts[d] = {a: v-sum(f[a % e] for e, f in parts.items() if d % e == 0)
                    for a, v in averages.items()}
    assert all(sum(f[j % d] for d, f in parts.items()) == values[j] for j in live)

    residual = dict(enumerate(values))
    components = []
    for m in periods:
        mean = average_table(residual, live, m)
        component = [mean.get(j % m, 0) for j in range(length)]
        for j in live:
            residual[j] -= component[j]
        components.append(component)
    assert all(residual[j] == 0 for j in live)
    energy = Fraction(sum(values[j]**2 for j in live), len(live))
    assert energy > 0 and max(values[j]**2 for j in live) <= sum(periods)*energy
    cells = defaultdict(list)
    for j in range(length):
        cells[tuple(p for p in bans if j % p == 1)].append(j)
    crosses = 0
    for i, first in enumerate(components):
        for second in components[:i]:
            for cell in cells.values():
                assert sum(first[j]*second[j] for j in cell) == 0
                crosses += 1

    squares = [sum(column[j] for column in components)**2 for j in range(length)]
    for order in range(1, len(bans)+1, 2):
        def weight(j):
            hits = sum(j % p == 1 for p in bans)
            return sum((-1)**k*comb(hits, k) for k in range(order+1))

        terms = sum(comb(len(bans), k) for k in range(order+1))
        signed = [weight(j)*squares[j] for j in range(length)]
        mean = Fraction(sum(signed), length)
        loss = sum(Fraction(1, p) for p in bans)**(order+1)/factorial(order+1)
        density = Fraction(len(live), length)
        assert (density-loss)*energy <= mean <= density*energy
        start, n = 19, 2*length+37
        window = [(start+j) % length for j in range(n)]
        subtotal = sum(signed[j] for j in window)
        assert abs(subtotal-n*mean) <= terms*sum(periods)**2*energy
        assert subtotal <= sum(values[j]**2 for j in window if allowed(j, bans))
    return len(live), crosses


def main():
    physical()
    arcs()
    circles()
    ranks = classes = checks = 0
    for periods in PERIODS:
        for bans in BANS:
            for field in (2, 3, 5, 7):
                for start in (1, 31, 1009):
                    assert spans_origin(periods, bans, field, start)
                    ranks += 1
            live, cross = projections(periods, bans)
            classes += live
            checks += cross
    print("Row span tests, allowed CRT classes, orthogonal cell checks",
          ranks, classes, checks)
    # Period three. At j=0 the weight is one. The other two terms cancel.
    weights = [1, 7, -7]
    assert sum(weights) == 1 and sum(map(abs, weights[1:])) == 14


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    main()
