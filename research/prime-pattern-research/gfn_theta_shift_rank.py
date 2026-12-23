"""Finite translation minors and uniform singleton decompositions."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, isqrt, prod

from structure import primes_through, progression_primes


L = 1 << 22
S = 44 * L
NSIDE = 2766


def physical():
    # A full 32-bit wheel on the shorter powers. Use bounding bit
    # lengths instead of constructing large CRT products or powers.
    wheel = progression_primes(2 * L, 2**32 - 1)
    wheel_bits = prod(p*p for p in wheel).bit_length()
    assert len(wheel) == 44
    assert 2**35 < 409237*96509 < 444557*104803 < 2**36
    print("Wheel length, bits", len(wheel), wheel_bits)
    stop = 1 << 23
    flags = bytearray([1]) * stop
    flags[:2] = bytes(2)
    for p in range(2, isqrt(stop - 1) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((stop - 1 - p*p)//p + 1)
    populations = {0: flags[3::4].count(1), 1: flags[1::4].count(1),
                   8: flags[1::512].count(1)}
    for u in (0, 1, 8, 12, 16, 20, 22):
        m = 1 << u
        parameter = 35 * (L // m)
        fixed = {0: 100_000_024, 1: 50_000_024, 8: 250_024,
                 12: 16_024}.get(u, 24)
        reserved = wheel_bits if u <= 12 else 0
        # The perturbation at the input to the m-th power is
        # below 2^(-130-u) in relative value.
        room = parameter - fixed - reserved - 130 - u
        if u in populations:
            d = min(populations[u], room // 46)
            cost = 46 * d
            last = 23
        else:
            bound = (1 << (25 if u == 12 else 31)) - 1
            choices = progression_primes(2*m, bound)
            cost = d = last = 0
            for p in choices:
                if (reserved and p in wheel) or cost + (p*p).bit_length() > room:
                    continue
                cost += (p*p).bit_length()
                d += 1
                last = p.bit_length()
            populations[u] = len(choices)
        print("u, available, fixed, space, d, charged, max bits",
              u, populations[u], fixed, room, d, cost, last)
        assert d == 0 or cost <= room
        assert d >= {0: 100000, 1: 50000, 12: 128}.get(u, 0)
        assert last <= 31 and S//2 > 2**15 * 35
    # Check roots and simple lifts on physical odd inputs, including
    # a center whose residue is itself a root.
    tested = 0
    for u in (1, 8, 12, 16, 20, 22):
        m = 1 << u
        p = progression_primes(2*m, min((2*m)**2 - 1, 2**31 - 1))[0]
        a = 2
        while pow(a, (p-1)//2, p) == 1:
            a += 1
        root = pow(a, (p-1)//(2*m), p) * pow(2, -S//m, p) % p
        for b in (pow(409237*96509, L//m, p*p), root, p-root, 0):
            first = root if b % p != root else p-root
            values = [(1 + pow(2, S, p*p)*pow(first + k*p, m, p*p)) % (p*p)
                      for k in (0, 1)]
            assert first % p != b % p and all(v % p == 0 for v in values)
            assert values[0] != values[1] and any(values)
            tested += 1
    print("Physical modular lift controls", tested)
    return populations


def circle(n):
    assert n % 4 == 1
    total = 0
    for y in range(2, isqrt(n)+1, 2):
        a = isqrt(n-y*y)
        total += a*a == n-y*y
    return total % 2


def ordinary(n, primes):
    # Only used on one plus a nonzero even square.
    assert isqrt(n-1)**2 == n-1
    divisors = 1
    for p in primes:
        if p*p > n:
            break
        exponent = 0
        while n % p == 0:
            exponent += 1
            n //= p
        divisors *= exponent + 1
    else:
        assert (primes[-1]+1)**2 > n
    if n > 1:
        divisors *= 2
    assert divisors % 2 == 0
    return divisors//2 % 2


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            col = row.bit_length()
            if col not in pivots:
                pivots[col] = row
                break
            row ^= pivots[col]
    return len(pivots)


def small_minor(m, depth, guards):
    modulus = prod(p*p for p in guards)
    step = 2
    scale = 1 << depth

    def norm(b):
        return 1 + scale*b**m

    limit = isqrt(norm(5*modulus)) + 100
    primes = primes_through(limit)
    first = 2*modulus + 1 if m == 2 else isqrt(2*modulus) | 1
    for r in range(first, 4*modulus, 2):
        center = r**(2//m)
        if center > 2*modulus and ordinary(norm(center), primes):
            break
    else:
        raise AssertionError("missing positive center")
    assert center < 3*modulus
    residues = [0]
    for p in guards:
        square = p*p
        part = modulus//square
        target = next(i for i in range(1, square)
                      if i % p and norm(center + step*i) % p == 0
                      and norm(center + step*i) % square)
        digit = target * part * pow(part, -1, square)
        residues += [(a+digit) % modulus for a in residues]
    assert len(set(residues)) == 1 << len(guards)
    rows = []
    for i, x in enumerate(residues):
        row = 0
        for j, y in enumerate(residues):
            n = norm(center + step*(x-y))
            actual = circle(n)
            if m == 2:
                assert actual == ordinary(n, primes)
            if i == j:
                assert actual
            for bit, p in enumerate(guards):
                if (i & ~j) >> bit & 1:
                    assert n % p == 0 and n % (p*p) and not actual
            row |= actual << j
        rows.append(row)
    assert rank(rows) == len(residues)
    print("Literal m, depth, center, rank, ones", m, depth, center,
          rank(rows), sum(r.bit_count() for r in rows))


def masks(n, chosen, count, missing):
    # Column zero is the distinguished entry. Each block is assigned
    # to consecutive rows, so cyclic allocation equalizes row counts.
    holes = count*(n-chosen)
    triples = (holes - missing - (n-1))//2
    assert 0 <= triples <= n-1
    rows = [(1 << n)-1 for _ in range(count)]
    offset = 0
    for index in range(n):
        copies = missing if index == 0 else (3 if index <= triples else 1)
        assert copies <= count
        for _ in range(copies):
            rows[offset % count] ^= 1 << index
            offset += 1
    assert offset == holes
    parity = 0
    for row in rows:
        assert row.bit_count() == chosen
        parity ^= row
    assert parity == 1
    return rows


def distributions():
    for n, chosen, count in ((NSIDE, 1743, 3), (NSIDE, 2193, 5),
                             (NSIDE, 1847, 5), (NSIDE, 2069, 5),
                             (4, 3, 5), (6, 3, 3), (6, 5, 7)):
        probability = F(count*(n-chosen), 2*n)
        assert 0 < probability < 1 and chosen % 2
        weights = Counter()
        for missing, mass in ((0, 1-probability), (2, probability)):
            rows = masks(n, chosen, count, missing)
            if n > 6:
                continue
            for perm in permutations(range(1, n)):
                for row in rows:
                    mask = (row & 1) + sum(1 << target for i, target in enumerate(perm, 1)
                                           if (row >> i) & 1)
                    weights[mask] += mass
        if n <= 6:
            assert len(weights) == comb(n, chosen) and len(set(weights.values())) == 1
        print("Uniform draws n, chosen, count, mix", n, chosen, count, probability)
    even = [sum(1 << i for i in pair) for pair in combinations(range(4), 2)]
    assert rank(even) == 3 and rank(even + [1]) == 4


def row_extension(populations):
    count = 100*NSIDE
    wheel = progression_primes(2*L, 2**40-1)
    assert len(wheel) == 9748
    # Charge the complete upper bound, without multiplying all moduli.
    for u, low, residue in ((0, 60_000_024, 3), (1, 24_000_024, 1)):
        guards = sum(p % 4 == residue for p in primes_through(104803))
        population = populations[u] - guards
        room = 18*(L >> u) - low - 80*len(wheel) - 46*count
        assert population >= count and room >= 130+u
        print("Row u, guards, relative input bits", u, population, room)

    # Full row at a small square center, then additive auxiliaries.
    ys = (1, 5)
    guards = ((3, 7), (11, 19))
    modulus = prod(p*p for row in guards for p in row)

    def norm(t, y):
        return 1 + 16*t*y*y

    def parity(t):
        return sum(circle(norm(t, y)) for y in ys) % 2

    first = isqrt(2*modulus) | 1
    center = next(x*x for x in range(first, first+80, 2)
                  if x*x > 2*modulus and parity(x*x))
    offsets = [0]
    for row in guards:
        shift = 0
        for p, y in zip(row, ys):
            other = modulus//(p*p)
            target = (p-norm(center, y))*pow(32*y*y*other, -1, p*p)
            shift += other*target
        offsets += [(v+shift) % modulus for v in offsets]
    matrix = []
    for i, a in enumerate(offsets):
        row = 0
        for j, c in enumerate(offsets):
            t = center+2*(a-c)
            value = parity(t)
            for k, group in enumerate(guards):
                if (i & ~j) >> k & 1:
                    assert all(norm(t, y) % (p*p) == p for p, y in zip(group, ys))
                    assert value == 0
            row |= value << j
        matrix.append(row)
    assert rank(matrix) == 4
    print("Toy full-row center, rank", center, rank(matrix))

    for s in (1, 3, 921):
        n = NSIDE if s == 921 else 3*s+1
        pairs = ((s+1)//2, (s-1)//2, (s-1)//2)
        choices = [1, 0, 0]
        index = 1
        for missing, copies in enumerate(pairs):
            for j in range(3):
                if j != missing:
                    choices[j] |= ((1 << copies)-1) << index
            index += copies
        assert index <= n and all(item.bit_count() == s for item in choices)
        assert choices[0] ^ choices[1] ^ choices[2] == 1
        if n > 16:
            continue
        # Exhaust distinct placements on the nondistinguished coordinates.
        count = 0
        for included in combinations(range(1, n), s-1):
            remainder = sorted(set(range(1, n)).difference(included))
            for shared in combinations(remainder, (s+1)//2):
                for half in combinations(included, (s-1)//2):
                    first = {0, *included}
                    second = {*shared, *half}
                    third = set(shared).union(first.difference(half, {0}))
                    assert len(first) == len(second) == len(third) == s
                    assert first ^ second ^ third == {0}
                    count += 1
        print("Singleton placements", n, s, count)


if __name__ == "__main__":
    populations = physical()
    distributions()
    small_minor(1, 4, [3, 7, 11])
    small_minor(2, 8, [5, 13])
    row_extension(populations)
    assert (32**2+1) % 25 == 0 and circle(32**2+1) == 1
    assert 16**2+1 == 257 and circle(257) == 1
