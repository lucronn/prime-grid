"""Exact one-prime densities for coprime Lucas exponents and band predictions."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm, log1p, expm1, prod
from time import process_time

from prime_norm_window_wheel_narrowfold import primes_to


SMALL = primes_to(730)
CELLS = list(product((0, 1), (False, True), (1, -1)))


def factors(n):
    for q in SMALL:
        if q*q > n:
            break
        if n % q:
            continue
        yield q
        while n % q == 0:
            n //= q
    if n > 1:
        yield n


def trace(j, p):
    # The roots of X^2-3X+1 are inverses. Track their j and j+1 traces.
    a, b = 2, 3
    for bit in bin(j)[2:]:
        if bit == "0":
            a, b = (a*a-2) % p, (a*b-3) % p
        else:
            a, b = (a*b-3) % p, (b*b-2) % p
    return a


def orders(p):
    split = p % 5 in (1, 4)
    d, e = p-1, p-1 if split else p+1
    for q in factors(d):
        while d % q == 0 and pow(2, d//q, p) == 1:
            d //= q
    for q in factors(e):
        while e % q == 0 and trace(e//q, p) == 2:
            e //= q
    assert pow(2, d, p) == 1 and trace(e, p) == 2
    return split, d, e


def denominator(n):
    # Replace the first copy of each prime at least five by its successor.
    result = n
    for q in factors(n):
        if q >= 5:
            result = (result//q)*(q+1)
    return result


def valuation(n, q):
    count = 0
    while n % q == 0:
        n //= q
        count += 1
    return count


def laws(p):
    split, d, e = orders(p)
    x, y = valuation(d, 2), valuation(e, 2)
    a, b = valuation(d, 3), valuation(e, 3)
    d0, e0 = d >> x, e >> y
    j = lcm(d//gcd(d, 4), e//gcd(e, 6))
    for parity in (0, 1):
        # The 2-part of (-1) times a root of 2-order 2^y.
        required = 1-y if y <= 1 else y
        compatible = (max(x-parity, 0) == required and a >= b)
        branch = j if split and compatible else 0
        overlap = d0*e0 if compatible and y <= 1 and b == 0 else 0
        primitive_overlap = 0
        if overlap and gcd(d0, e0) == 1:
            primitive_overlap = denominator(d0)*denominator(e0)
        sign = 0
        if branch and y >= 3:
            power = ((p-1) >> valuation(p-1, 2)) << (y-3)
            z = pow(2, power << parity, p)
            ta = (z+pow(z, -1, p)) % p
            tb = trace(power, p)
            assert ta*ta % p == tb*tb % p == 2
            sign = (1 if ta == tb else -1)*(-1 if y == 3 else 1)
        yield parity, split, branch, overlap, primitive_overlap, a, b, sign


def density(law, coprime=True, exact=False):
    _, split, branch, overlap, prim, a, b, sign = law
    reciprocal = Fraction if exact else float

    def mass(n):
        if not n:
            return reciprocal(0)
        return reciprocal(1)/(denominator(n) if coprime else n)

    content = reciprocal(0)
    divisor = prim if coprime else overlap
    if divisor:
        content = reciprocal(1)/divisor
    hit = 2*mass(branch)-content if split else content
    assert 0 <= content <= hit <= 1
    return hit, content


def scale(law, divisible, symbol):
    _, _, _, _, _, a, b, sign = law
    factor = 1
    if a > b:
        factor = 3 if divisible else 0
    elif a == b and b:
        factor = 0 if divisible else Fraction(3, 2)
    if sign:
        factor *= 2 if symbol == sign else 0
    return factor


def enumeration():
    stats = Counter()
    examples = {}
    for p in primes_to(127)[3:]+[241, 449]:
        split, d, e = orders(p)
        period = lcm(48, d, e)
        if period > 768:
            continue
        tables = list(laws(p))
        stats["split" if split else "inert"] += 1
        # Ordinary Lucas addition, independent of binary doubling and both roots.
        u, v = 2, 1
        multipliers = []
        for m in range(period):
            if m % 6 in (1, 5):
                multipliers.append((m, u))
                assert u == trace(m, p)
            u, v = (u+v) % p, (u+2*v) % p
        totals = {}
        x = 1
        for r in range(period):
            if r % 4:
                odd = r if r % 2 else r//2
                for m, value in multipliers:
                    symbol = 1 if m*odd % 8 in (1, 7) else -1
                    key = (r % 4, m % 6, r % 3 == 0, symbol)
                    row = totals.setdefault(key, [0]*6)
                    hit = (x*x+value*x+1) % p == 0
                    content = hit and (value*value-4) % p == 0
                    row[0] += 1
                    row[1] += hit
                    row[2] += content
                    if gcd(gcd(r, m), period) == 1:
                        row[3] += 1
                        row[4] += hit
                        row[5] += content
            x = 2*x % p
        assert len(totals) == 24
        for (r, m, three, symbol), row in totals.items():
            law = tables[int(r == 2)]
            for coprime, offset in ((False, 0), (True, 3)):
                factor = scale(law, three, symbol)
                for j, value in enumerate(density(law, coprime, True), 1):
                    expected = value*factor
                    observed = Fraction(row[offset+j], row[offset])
                    assert expected == observed, (p, law, three, symbol, expected, observed)
                    stats["exact"] += 1
            if row[4]*row[0] != row[1]*row[3]:
                stats["gcd changes"] += 1
                examples.setdefault("gcd", (p, r, m, three, symbol, row))
            stats["overlap cells"] += bool(row[5])
            stats["sign cells"] += bool(law[-1])
    print("controls", dict(stats), examples)


def inert_grid():
    p = 73
    split, d, e = orders(p)
    period = lcm(48, d, e)
    assert not split and period == 5328
    by_value = {}
    for r in range(period):
        if r % 4:
            by_value.setdefault(pow(2, r, p), []).append(r)
    counts = Counter()
    u, v = 2, 1
    for m in range(period):
        if m % 6 in (1, 5):
            for x, exponents in by_value.items():
                if (x*x+x*u+1) % p:
                    continue
                assert (u*u-4) % p == 0
                for r in exponents:
                    odd = r if r % 2 else r//2
                    symbol = 1 if m*odd % 8 in (1, 7) else -1
                    key = (r % 4, m % 6, r % 3 == 0, symbol)
                    counts[key, False] += 1
                    if gcd(gcd(r, m), period) == 1:
                        counts[key, True] += 1
        u, v = (u+v) % p, (u+2*v) % p
    allowed = prod(1-Fraction(1, q*q) for q in factors(period) if q >= 5)
    cells = 0
    for key in product((1, 2, 3), (1, 5), (False, True), (1, -1)):
        r, _, three, symbol = key
        law = list(laws(p))[int(r == 2)]
        population = (period//4)*(period//6)//6*(1 if three else 2)
        for coprime in (False, True):
            size = population*allowed if coprime else population
            hit, overlap = density(law, coprime, True)
            assert size*hit*scale(law, three, symbol) == counts[key, coprime]
            assert hit == overlap
            cells += 1
    print("inert full cells and coprime hits", cells, sum(v for (k, c), v in counts.items() if c))


def band(primes, low):
    start = process_time()
    values = [p for p in primes if 1 << low < p <= 2 << low]
    conventional = -expm1(sum(log1p(-1/p) for p in values))
    logs, masses, counts = Counter(), Counter(), Counter()
    for p in values:
        for law in laws(p):
            parity, split, branch, _, _, _, _, sign = law
            crude, _ = density(law, False)
            hit, content = density(law)
            counts[parity, "active"] += hit > 0
            counts[parity, "signed"] += sign != 0
            for tag, value in (("raw", crude), ("coprime", hit), ("ordinary", hit-content)):
                logs[parity, tag] += log1p(-value)
                masses[parity, tag] += value
            masses[parity, "inert" if not split else "split"] += content
            for three, symbol in product((False, True), (1, -1)):
                logs[parity, three, symbol] += log1p(-hit*float(scale(law, three, symbol)))
    print("band", low, len(values), "ordinary control", conventional)
    for parity in (0, 1):
        hazards = [-expm1(logs[parity, tag]) for tag in ("raw", "coprime", "ordinary")]
        print("parity, active, signed, hazards", parity, counts[parity, "active"],
              counts[parity, "signed"], hazards)
        print("hit mass, split content, inert content", *(masses[parity, tag]
              for tag in ("coprime", "split", "inert")))
        if low == 17:
            observed = (641329/12128981, 662701/13205368)[parity]
            print("relative errors %", *(100*(x/observed-1) for x in [conventional]+hazards))
    forecasts = [-expm1(logs[cell]) for cell in CELLS]
    print("strata", *(round(x, 10) for x in forecasts))
    print("largest survivor ratio", (1-min(forecasts))/(1-max(forecasts)),
          "band CPU s", round(process_time()-start, 5))


if __name__ == "__main__":
    enumeration()
    inert_grid()
    primes = primes_to(1 << 19)
    for low in (17, 18):
        band(primes, low)
