"""Exact ideal counts and a fixed-pivot construction without a large prime test."""

from collections import Counter
from functools import cache
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, log2, prod
from random import Random
from sys import argv

from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_primitive_hecke import eta
from quadratic_line_radius_strip_ternary_line import log_interval, pairs
from structure import primes_through


P = 109
DEPTH = 1024
HEIGHT = 209_590_328
PERIOD = 63
WITNESS = 0xca90453ed3b1b886fc34bf675794bbc0bdbb49736b1cc090460ee2e041d6c4a73


def reduced(p):
    forms = []
    for a in range(1, isqrt(p)+1):
        for b in range(1, a+1, 2):
            c, r = divmod(b*b+3*p, 4*a)
            if not r and c >= a:
                forms.append((a, b, c))
                if b < a < c:
                    forms.append((a, -b, c))
    return forms


def factors(n, primes):
    values = Counter()
    for q in primes:
        if q*q > n:
            break
        while n % q == 0:
            values[q] += 1
            n //= q
    if n > 1:
        values[n] += 1
    return values


def element(p, q, j):
    """A generator of norm 2^j q primitive at two, oriented at (2,omega)."""
    target = q << (j+2)
    for b in range(1, isqrt(target//(3*p))+1, 2 if j else 1):
        square = target-3*p*b*b
        a = isqrt(square)
        if a*a == square:
            if (a-b) % 4:
                a = -a
            return a, b


@cache
def exponent(p, q, order):
    return next(j for j in range(order//2+1) if element(p, q, j))


def ideal_count(p, factors, order, primitive):
    counts = Counter({0: 1})
    for q, e in factors.items():
        j = exponent(p, q, order)
        updated = Counter()
        for k, multiplicity in counts.items():
            choices = (0, e) if primitive else range(e+1)
            for s in choices:
                updated[(k+j*(2*s-e)) % order] += multiplicity
        counts = updated
    return counts[order//2-1]


def representations(p, m):
    for y in range(1, isqrt(8*m//p)+1, 2):
        w = isqrt((8*m-p*y*y)//3)
        if 3*w*w+p*y*y == 8*m:
            yield w, y


def tiny(p):
    order = len(reduced(p))
    primes = primes_through(1300)
    counts = Counter()
    examples = {}
    for v in range(1, 2048, 2):
        m = (3*v*v+p)//8
        if m % 2 == 0 or gcd(v, 3*p) > 1:
            continue
        fs = factors(m, primes)
        solutions = list(representations(p, m))
        primitive = sum(gcd(w, m) == 1 for w, _ in solutions)
        assert (v, 1) in solutions and prod(q**e for q, e in fs.items()) == m
        assert len(solutions) == ideal_count(p, fs, order, False)
        assert primitive == ideal_count(p, fs, order, True)
        if p == 13:
            assert len(solutions) % 2 == pairs(m) % 2
        if len(solutions) % 2 != primitive % 2:
            examples.setdefault("primitive", (v, m, solutions))
            counts["primitive changed"] += 1
        if v >= p:
            counts["large v"] += 1
            counts["unique"] += len(solutions) == 1
            counts["odd"] += len(solutions) % 2
        counts["total"] += 1
    print("Small pivot", p, order, dict(counts), examples)


def screened(p, v):
    """Check the complete positive sum after deleting every known factor."""
    m = (3*v*v+p)//8
    center = 8*m*p*p
    primes = primes_through(isqrt(center))
    removed = [p, *factors(m, primes)]
    support = prod(removed)
    shifted = Counter()
    direct = 0
    for u in range(1, isqrt(center//3)+1, 2):
        n = center-3*u*u
        if gcd(u, support) == 1:
            direct ^= (prod(e+1 for e in factors(n, primes).values())//2) % 2
        elif u % p:
            for q in removed[1:]:
                if q % 24 == 13 and gcd(u, support//q) == 1 and n % q == 0:
                    shifted[q] += isqrt(n//q)**2 == n//q
    correction = sum(gcd(w, m) == 1 for w, _ in representations(p, m))
    assert direct == (correction+sum(shifted.values())) % 2
    return direct, dict(shifted)


def shifted_controls():
    for p, v in ((13, 77), (37, 89)):
        assert screened(p, v)[0] == 0
    direct, extra = screened(13, 523)
    assert extra == {373: 1}
    print("Additional correction at 13, 523", direct, extra)
    raw = eta(29)
    assert raw[5] == 1 and raw[29] == 0


def times(left, right):
    a, b = left
    c, d = right
    return (a*c-327*b*d) % 27, (a*d+b*c) % 27


def scale(a, b, denominator):
    k = pow(denominator, -1, 27)
    return a*k % 27, b*k % 27


GAMMA = scale(19, 7, 2)
INVERSE = scale(19, -7, 2**13)


def sign_classes(records):
    states = {(0, (1, 0))}
    peak = 1
    for q, j, a, b in records:
        assert a*a+327*b*b == q << (j+2) and (a-b) % 4 == 0 and b % 2
        updated = set()
        for shift, weight in ((j, scale(a, b, 2)), (-j, scale(a, -b, 2 << j))):
            for i, value in states:
                carry, u = divmod(i+shift, 12)
                factor = times(weight, GAMMA if carry < 0 else INVERSE) if carry else weight
                state = u, times(value, factor)
                if state in updated:
                    updated.remove(state)
                else:
                    updated.add(state)
        states = updated
        peak = max(peak, len(states))
    rows = Counter()
    for j, (r, s) in states:
        if j == 7:
            w = (7*r+109*s)*pow(64, -1, 27) % 27
            rows[min(w, -w % 27)] += 1
    assert peak <= 648
    return {w for w in rows if rows[w] % 2}, peak


def independent_classes(records):
    """Use exact negative-orientation exponent sums and the norm-one group."""
    # Coordinates r+s*t with t=(1+sqrt(-327))/2 and t*t=t-82.
    def mul(x, y):
        a, b = x
        c, d = y
        return (a*c-82*b*d) % 27, (a*d+b*c+b*d) % 27

    def power(z, n):
        if n < 0:
            a, b = z
            inv = pow(a*a+a*b+82*b*b, -1, 27)
            z = (a+b)*inv, -b*inv
            n = -n
        result = (1, 0)
        while n:
            if n & 1:
                result = mul(result, z)
            z = mul(z, z)
            n //= 2
        return result

    units = {mul(power((0, 1), i), power((-2, 6), j)): (i, j)
             for i in range(6) for j in range(9)}
    assert len(units) == 54
    weights = {(0, 0): 1}
    total = 0
    base = (1, 0)
    for q, j, a, b in records:
        value = (a-b)//2, b
        conjugate = (a+b)//2, -b
        shift_i, shift_j = units[mul(conjugate, power(value, -1))]
        total += j
        base = mul(base, value)
        new = weights.copy()
        for (i, k), polynomial in weights.items():
            key = (i+shift_i) % 6, (k+shift_j) % 9
            new[key] = new.get(key, 0) ^ (polynomial << j)
        weights = new
    rows = Counter()
    for unit, key in units.items():
        for negative in bits(weights.get(key, 0)):
            exponent, rem = divmod(total-2*negative+5, 12)
            if rem:
                continue
            product = mul(mul(base, unit), power((2, 0), -negative))
            r, s = mul(product, power((6, 7), -exponent))
            # Multiply by 10+t after cancelling the known factor 3 in 3w.
            w = (7*r-51*s) % 27
            rows[min(w, -w % 27)] += 1
    return {w for w in rows if rows[w] % 2}


def candidates(bound):
    for q in primes_through(bound):
        if q <= DEPTH or q % 3 != 2:
            continue
        for j in (1, 5):
            pair = element(P, q, j)
            if pair:
                yield q, j, *pair
                break


def compare_states(records):
    assert len(reduced(P)) == 12 and times(GAMMA, INVERSE) == (1, 0)
    tested = 0
    for size in (1, 3):
        for group in combinations(records[:6], size):
            m = prod(row[0] for row in group)
            counts = Counter(min(w % 27, -w % 27) for w, y in representations(P, m))
            assert sign_classes(group)[0] == {r for r, v in counts.items() if v % 2}
            assert independent_classes(group) == sign_classes(group)[0]
            if size == 3:
                assert sum(counts.values()) % 2 == sum(j == 5 for q, j, a, b in group) % 2
            tested += 1
    print("Sign comparisons", tested)


def bits(mask):
    while mask:
        lowest = mask & -mask
        yield lowest.bit_length()-1
        mask ^= lowest


def selection(records, wheel):
    def signs(n):
        return sum((pow(n, (q-1)//2, q) == q-1) << i for i, q in enumerate(wheel))

    def reduce_column(column, mask):
        while column:
            bit = column & -column
            if bit not in basis:
                basis[bit] = column, mask
                return None
            x, y = basis[bit]
            column ^= x
            mask ^= y
        return mask

    basis, free = {}, []
    for i, (q, *_) in enumerate(records):
        dependency = reduce_column(signs(q) | (1 << len(wheel)), 1 << i)
        if dependency:
            free.append(dependency)
    target = reduce_column(((1 << (len(wheel)+1))-1) ^ signs(24), 0)
    assert target is not None
    print("Wheel size, rank, free columns", len(wheel), len(basis), len(free))
    return target, free


def size_check(m, e):
    lc, hc = log_interval(2)
    l2, h2 = log_interval(3)
    # Compare A/X by reducing m to a mantissa in [1,2).
    k = m.bit_length()-1
    top = m >> (k-64)
    lm, _ = log_bounds(F(top, 2**64))
    _, hm = log_bounds(F(top+1, 2**64))
    lp, hp = log_bounds(F(P, 64))
    power = k+3+12*e
    lower = power*l2+lm+2*e*lp-HEIGHT*hc
    upper = power*h2+hm+2*e*hp-HEIGHT*lc
    assert hc-2*l2 < lower < upper < 0
    print("Center log(A/X)", float(lower), float(upper))


def search(records, wheel):
    target, free = selection(records, wheel)
    rng = Random(109)
    step = 2*PERIOD*log2(P)
    tried = Counter()
    for attempt in range(1, 150_001):
        mask = target
        for i in bits(rng.getrandbits(len(free))):
            mask ^= free[i]
        group = [records[i] for i in bits(mask)]
        m = prod(x[0] for x in group)
        if m % 9 != 5 or m % 7 != 1:
            continue
        t = (HEIGHT*log2(3)-3-log2(m))/step
        e = int(t)*PERIOD
        if (t-int(t))*step >= log2(4/3):
            continue
        rows, _ = sign_classes(group)
        total = len(rows) % 2
        five = sum(j == 5 for q, j, a, b in group)
        assert total == (five % 2 == (len(group)-1)//2 % 2)
        tried["band"] += 1
        tried["odd overall"] += total
        if not total or sum(w % 3 != 0 for w in rows) % 2 == 0:
            continue
        tried["odd unit"] += 1
        if not any((8*m-3*w*w) % 81 == 1 for w in rows):
            continue
        assert e % PERIOD == 0 and pow(P, 2*e, 81) == 1
        print("Construction", attempt, e, len(group), m.bit_length(), hex(mask))
        print("Prior filters, class-five count", dict(tried), five)
        return mask
    raise AssertionError("no center within the fixed search")


def verify(records, wheel):
    group = [records[i] for i in bits(WITNESS)]
    e = 24_540_642
    m = prod(q for q, j, a, b in group)
    assert e % PERIOD == 0 and pow(P, 2*e, 81) == 1
    assert m % 9 == 5 and m % 7 == 1 and m % P
    assert all(q > DEPTH and q % 3 == 2 and all(q % i for i in range(2, isqrt(q)+1))
               for q, j, a, b in group)
    assert len({q for q, j, a, b in group}) == len(group) == 129
    assert sum(j == 5 for q, j, a, b in group) == 68
    assert m.bit_length() == 1631
    assert 3*isqrt((8*m-P)//3)**2 != 8*m-P
    # A correction label p^(2e+1)y² needs a root in the small physical y range.
    level = 600
    modulus = 3**level
    target = pow(P, -2*e-1, modulus)
    root = pow(target, (3**(level-1)+1)//2, modulus)
    assert root*root % modulus == target
    smallest = min(root, modulus-root)
    limit = isqrt(8*m//P)
    assert limit < smallest
    print("Correction y and smallest lifted root bits", limit.bit_length(), smallest.bit_length())
    size_check(m, e)
    rows, peak = sign_classes(group)
    assert independent_classes(group) == rows
    assert len(rows) % 2 == sum(w % 3 != 0 for w in rows) % 2 == 1
    assert [w for w in rows if (8*m-3*w*w) % 81 == 1] == [10]
    assert all(pow(24*m, (q-1)//2, q) == q-1 for q in wheel)
    missed = Counter()
    for q in wheel:
        center = 8*m*pow(P, 2*e, q)
        difference = 3*(center-(2 if q == 7 else 1))
        symbol = pow(difference, (q-1)//2, q)
        if symbol != 1:
            missed["singular" if symbol == 0 else "nonsquare"] += 1
    first = next(q for q in primes_through(4096) if q > DEPTH
                 and pow(24*m, (q-1)//2, q) == 1)
    print("Odd correction classes, target class, peak", sorted(rows), 10, peak)
    assert first == 1039
    print("Original step and first larger root", dict(missed), first)


if __name__ == "__main__":
    for pivot in (13, 37):
        tiny(pivot)
    shifted_controls()
    records = list(candidates(40_000))[:260]
    compare_states(records)
    wheel = [q for q in primes_through(DEPTH) if q > 3 and q != P]
    if "--search" in argv:
        assert search(records, wheel) == WITNESS
    verify(records, wheel)
