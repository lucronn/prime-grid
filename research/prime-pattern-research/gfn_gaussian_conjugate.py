"""Sign-folded split joins and a formal power-circuit supply bound."""

from bisect import bisect_left, bisect_right
from itertools import combinations
from math import gcd, isqrt

from flint import fmpz


LOW, HIGH, CUT = 77_137_927, 90_999_986, 17_952
M = 1 << 22
JOBS, BUDGET = 1_570_382, 13_246


def root(q):
    base = 2
    while pow(base, (q-1)//2, q) == 1:
        base += 1
    value = pow(base, (q-1)//4, q)
    assert (value*value+1) % q == 0
    return value


def physical_points():
    for a in range(isqrt(LOW//2), isqrt(HIGH)+1):
        first = 1+isqrt(max(0, LOW-1-a*a))
        for b in range(first, min(a, isqrt(HIGH-a*a)+1)):
            if a % 3 or b % 3:
                yield a, b


def panel(m, points):
    stop = 8192 if m < M else 2**32
    primes = []
    for q in range(1+4*m, stop+1, 4*m):
        if fmpz(q).is_prime():
            primes.append((q, root(q)))
            if m == M and len(primes) == 8:
                break
    checks = hits = missed = zero = 0
    for a, b in points:
        g = a*a+b*b
        h = 53
        if m != M:
            threshold = (1+g**(m//2))**2
            h = (threshold.bit_length()+m//2-1)//(m//2)
            assert 2**((h-1)*m//2) <= threshold < 2**(h*m//2)
        for q, i in primes:
            f = pow(2, h*m//2, q)
            real, imag = a, b
            for _ in range(m.bit_length()-1):
                real, imag = (real*real-imag*imag) % q, 2*real*imag % q
            x, y = pow(a+b*i, m, q), pow(a-b*i, m, q)
            assert x*y % q == pow(g, m, q)
            if x:
                assert y == pow(g, m, q)*pow(x, -1, q) % q
            zero += int(x == 0 or y == 0)
            direct = {s for s in (-1, 1) if ((f*real)**2+(f*imag+s)**2) % q == 0}
            projected = {s for s in (-1, 1) if (f*x+s*i) % q == 0}
            second = {s for s in (-1, 1) if (f*y-s*i) % q == 0}
            assert direct == projected | second
            target = min(i, q-i)
            for value, signs in ((x, projected), (y, second)):
                z = value*f % q
                assert (min(z, q-z) == target) == ((z*z+1) % q == 0) == bool(signs)
            hits += len(direct)
            missed += len(direct-projected)
            checks += 1
    print("Exponent, primes, pairs, strikes, missed, zero", m, len(primes), checks, hits, missed, zero)


def factors(cut):
    free = [2]
    charged = []
    for p in range(5, cut+1, 2):
        if not fmpz(p).is_prime():
            continue
        if p % 4 == 1:
            if p*p > cut:
                charged.append(p)
            else:
                free.extend((p, p))
        elif p*p <= cut:
            free.append(p*p)
    return sorted(free), charged


def monomials(free, high):
    """Keep each Gaussian prime as a separate generator, even for tied norms."""
    values = [1]
    for norm in free:
        new = []
        for value in values:
            value *= norm
            while value <= high:
                new.append(value)
                value *= norm
        values.extend(new)
    return sorted(values)


def supply(low, high, cut):
    free, charged = factors(cut)
    norms = monomials(free, high)

    def count(scale, start=low, end=high):
        return bisect_right(norms, end//scale)-bisect_right(norms, (start-1)//scale)

    first = (low+cut-1)//cut
    charged = [p for p in charged if count(p, first, cut)]
    uncharged = count(1)
    rows = []
    for p in charged:
        fixed = 2*count(p)+3*count(p*p)
        others = sorted((2*count(p*q) for q in charged if q != p), reverse=True)
        rows.append((fixed, others))

    def ceiling(primes):
        prices = sorted((base+sum(weights[:primes-1]) for base, weights in rows), reverse=True)
        return uncharged+sum(prices[:primes])

    vertices = count(1, first, cut)+2*sum(count(p, first, cut) for p in charged)
    return charged, uncharged, vertices, ceiling


def census(low, high, cuts):
    """For each product norm use the smallest possible maximum factor norm."""
    cap = max(cuts)
    counts = [0]*(cap+1)
    for x in range(1, isqrt(cap)+1):
        for y in range(isqrt(cap-x*x)+1):
            if x % 3 or y % 3:
                counts[x*x+y*y] += 1
    norms = [r for r, count in enumerate(counts) if count]
    split = [{} for _ in counts]
    for p in range(5, cap+1, 4):
        if not fmpz(p).is_prime():
            continue
        power = p
        while power <= cap:
            for n in range(power, cap+1, power):
                if counts[n]:
                    split[n][p] = split[n].get(p, 0)+1
            power *= p
    seen = bytearray(high-low+1)
    labels = [0]*(cap+1)
    for s in range(1, cap+1):
        labels[s] = labels[s-1]
        if not counts[s] or s*s < low:
            continue
        start = bisect_left(norms, (low+s-1)//s)
        stop = bisect_right(norms, min(s, high//s))
        for r in norms[start:stop]:
            g = r*s
            if seen[g-low]:
                continue
            seen[g-low] = 1
            ways = counts[r]*counts[s]
            if gcd(r, s) > 1:
                for p, e in split[r].items():
                    if p in split[s]:
                        f = split[s][p]
                        ways = ways//((e+1)*(f+1))*(e+f+1)
            if isqrt(g)**2 == g or 2*isqrt(g//2)**2 == g:
                ways -= 1
            assert ways % 2 == 0
            labels[s] += ways
    return labels


def controls():
    cases = 0
    for low, high, cut in ((13, 123, 13), (229, 413, 25), (425, 810, 37)):
        charged, _, vertices, ceiling = supply(low, high, cut)
        first = (low+cut-1)//cut
        points = [(a, b) for a in range(1, isqrt(cut)+1) for b in range(isqrt(cut-a*a)+1)
                  if (a % 3 or b % 3) and first <= a*a+b*b <= cut]
        assert vertices == len(points)
        for size in range(len(charged)+1):
            for choice in combinations(charged, size):
                allowed = [z for z in points if all((z[0]**2+z[1]**2) % p for p in charged if p not in choice)]
                products = set()
                for a, b in allowed:
                    for c, d in allowed:
                        x, y = a*c-b*d, a*d+b*c
                        if low <= x*x+y*y <= high:
                            products.add(min((x, y), (-y, x), (-x, -y), (y, -x)))
                assert len(products) <= ceiling(size)
                cases += 1
        observed = sum(x and y and abs(x) != abs(y) for x, y in products)
        assert observed == census(low, high, [cut])[cut]
    print("Small exhaustive choices", cases)


def main():
    for m, start in ((64, 33), (128, 41)):
        panel(m, ((a, b) for a in range(start, start+8) for b in range(1, a) if a % 3 or b % 3))
    points = physical_points()
    panel(M, [next(points) for _ in range(256)])
    # In F_257 the two projections can have the same first coordinate and
    # different second coordinates. A zero first coordinate needs a separate path.
    q, i = 257, root(257)
    for x in (0, 1):
        for y in (0, 1, 2, 3):
            a, b = (x+y)*pow(2, -1, q) % q, (x-y)*pow(2*i, -1, q) % q
            assert (a+b*i) % q == x and (a-b*i) % q == y
            assert (a*a+b*b) % q == x*y % q
    # Same norm 65, inequivalent representations under units and conjugation.
    assert 1+8**2 == 4**2+7**2
    assert pow(1+8*i, 64, q) != pow(4+7*i, 64, q)
    controls()
    charged, smooth, vertices, ceiling = supply(LOW, HIGH, CUT)
    print("Full shell, vertices, prime pairs, free products, ceiling",
          vertices, len(charged), smooth, ceiling(len(charged)))
    for steps in (20, 19):
        primes = BUDGET//(2*steps)
        total = ceiling(primes)
        print("Steps, full cost, affordable primes, ceiling", steps, 2*steps*len(charged), primes, total)
        for rate in (100, 50, 45, 40, 35):
            print("Survival %, jobs, clears", rate, total*rate//100, total*rate >= JOBS*100)
    cuts = [CUT, 22_000, 50_000]
    available = census(LOW, HIGH, cuts)
    assert available[CUT] <= ceiling(len(charged))
    for cut in cuts:
        print("Cut, exact signed inventory", cut, available[cut])
    for rate in (100, 50, 45, 40, 35):
        first = bisect_left(available, (JOBS*100+rate-1)//rate)
        print("Survival, first cut, previous and new count", rate, first, available[first-1:first+1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
