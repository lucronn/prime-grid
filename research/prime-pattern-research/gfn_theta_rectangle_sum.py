"""Finite guards for multiplicative sections at the shifted rectangle."""

from math import gcd, isqrt


L = 1 << 22


def primes(limit):
    live = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if live[p]:
            live[p * p::p] = bytes((limit - p * p) // p + 1)
    return [p for p in range(2, limit + 1) if live[p]]


def factors(value, small):
    out = []
    for p in small:
        if p * p > value:
            break
        if value % p == 0:
            out.append(p)
            while value % p == 0:
                value //= p
    if value > 1:
        out.append(value)
    return out


def guards(axis, q):
    """Pair masks where q has exact valuation one in the power difference."""
    power = (q - 1) & (1 - q)
    assert L % power == 0
    residues = [pow(a, power, q * q) for a in axis]
    first, second = {}, {}
    for i, b in enumerate(residues):
        first[b % q] = first.get(b % q, 0) | (1 << i)
        second[b] = second.get(b, 0) | (1 << i)
    result = [first[b % q] ^ second[b] if b % q else 0 for b in residues]
    powers = [pow(a, L, q * q) for a in axis[:32]]
    for i, x in enumerate(powers):
        expected = sum(1 << j for j, y in enumerate(powers)
                       if x != y and (x - y) % q == 0)
        assert result[i] & ((1 << len(powers)) - 1) == expected
    return result


def check(axis, fixed, ps):
    side = len(axis)
    assert side == 2766
    fermat = [3, 5, 17, 257, 65537]
    extra = [p for p in ps if 2 < p <= 193 and p not in fermat]
    unresolved = [((1 << side) - 1) ^ (1 << i) for i in range(side)]
    split = [0] * side
    count = 0
    for q in fermat + extra:
        assert fixed % q and q in ps
        rows = guards(axis, q)
        count += 1
        for i, hits in enumerate(rows):
            if q % 4 == 3:
                unresolved[i] &= ~hits
            else:
                unresolved[i] &= ~(split[i] & hits)
                split[i] |= hits
        if count == len(fermat):
            print("Fermat misses", sum(row.bit_count() for row in unresolved))
        if count >= len(fermat) and not any(unresolved):
            break
    print("Guards, residual pairs, max per target", count,
          sum(row.bit_count() for row in unresolved), max(row.bit_count() for row in unresolved))
    pool = [p for p in ps if p > 1_000_000 and p % 8 == 1
            and pow(p, (fixed - 1) // 2, fixed) == 1]
    private = [p for p in ps if 450_000 < p < 600_000 and p % 4 == 3]
    assert len(private) > side
    assert max(row.bit_count() for row in unresolved) <= 5 and count <= 45
    used, max_probe = set(), 0
    for i, a in enumerate(axis):
        divisors = factors(a, ps)
        witness = next(p for p in pool if all(pow(p, (q - 1) // 2, q) == 1
                                               for q in divisors))
        used.add(witness)
        row = unresolved[i]
        probe = 0
        while row:
            bit = row & -row
            b = axis[bit.bit_length() - 1]
            while True:
                prime = private[probe]
                probe += 1
                ratio = pow(a * pow(b, -1, prime), L, prime)
                root_square = (1 - ratio) * pow(witness, -1, prime) % prime
                if root_square and pow(root_square, (prime - 1) // 2, prime) == 1:
                    break
            root = pow(root_square, (prime + 1) // 4, prime)
            mod = prime * prime
            ratio = pow(b * pow(a, -1, mod), L, mod)
            values = [(1 + ratio * (witness * u * u - 1)) % mod
                      for u in (root, root + prime)]
            assert all(value % prime == 0 for value in values) and values[0] != values[1]
            row ^= bit
        max_probe = max(max_probe, probe)
    print("Witness primes, largest, max private probes", len(used), max(used), max_probe)


def circle(n):
    count = 0
    for a in range(2, isqrt(n) + 1, 2):
        other = n - a * a
        if other % 2 and isqrt(other) ** 2 == other:
            count += 1
    return count % 2


def small():
    masks = errors = 0
    for xs, ys, power, shift in (((7, 11, 13), (1, 3, 5), 4, 16),
                                 ((5, 7), (1, 3), 8, 4)):
        direct = {}
        sections = {}
        for i, x in enumerate(xs):
            for j, y in enumerate(ys):
                value = shift * (x * y) ** power + 1
                direct[i, j] = circle(value)
                n = 1 + (shift * x**power) * y**power
                sections[i, j] = sum(n % d == 0 for d in range(1, isqrt(n) + 1)) % 2
                assert circle(n - 1) == 0
        for a in range(1 << len(xs)):
            for b in range(1 << len(ys)):
                keys = [key for key in direct if (a >> key[0]) & (b >> key[1]) & 1]
                answer = sum(direct[key] for key in keys) % 2
                assert answer == sum(sections[key] for key in keys) % 2
                errors += answer
                masks += 1
    assert errors
    # A prime times a square is a one despite the first split divisor.
    u = next(u for u in range(3, 10_000, 6) if u % 41 and (41 * u * u - 1) % (8 * 5**4) == 0)
    n = (41 * u * u - 1) // 5**4
    target, off = 1 + 5**4 * n, 1 + 7**4 * n
    assert off % 3 == 0 and off % 9 and circle(target) == 1 and circle(off) == 0
    print("Small masks, missed shift, auxiliary u and n", masks, errors, u, n)


if __name__ == "__main__":
    ps = primes(1_100_000)
    xs = [p for p in ps if 409_237 <= p <= 444_557]
    ys = [n for n in range(96_509, 104_804) if gcd(n, 6) == 1]
    first_y = next(p for p in ps if p >= 96_509)
    assert first_y in ys
    print("Fixed primes", first_y, xs[0])
    check(xs, first_y, ps)
    check(ys, xs[0], ps)
    small()
