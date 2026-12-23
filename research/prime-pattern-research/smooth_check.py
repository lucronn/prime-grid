"""Independent certificate checks for the narrow common-checkpoint test."""

from math import gcd, isqrt, lcm, prod
from pathlib import Path
from time import process_time


def primes_through(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes((limit - p * p) // p + 1)
    return [p for p in range(2, limit + 1) if sieve[p]]


PRIMES = primes_through(509)
DEGREE = 1 << 22
PAIRS = ((31, 97), (37, 83), (47, 71), (53, 59))
EXTRA = [
    (284575137793, 5, 998838323123962494582784),
    (350023057409, 3, 1200937358525370455818240),
]
MAX_T = 335_544_320


def odd_power(x):
    """An odd perfect power has a prime exponent dividing the 2-adic valuation."""
    valuation = (x & -x).bit_length() - 1
    for p in PRIMES[1:]:
        if p > valuation:
            break
        if valuation % p:
            continue
        lo, hi = 1, 1 << ((x.bit_length() + p - 1) // p)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mid**p <= x:
                lo = mid
            else:
                hi = mid
        if lo**p == x:
            return True
    return False


def check_rows(rows):
    # Every trial prime is 1 mod 2d and passes Fermat in base 2. Checking
    # a superset is sufficient, since each exclusion is actual divisibility.
    trial = [q for q in range(2 * DEGREE + 1, 1 << 38, 2 * DEGREE)
             if pow(2, q - 1, q) == 1]
    assert len({x for _, _, x in rows}) == len(rows)
    for q, base, x in rows:
        assert 1 << 38 < q < (2 * DEGREE)**2 and (q - 1) % (2 * DEGREE) == 0
        # Proth: a prime factor of q must exceed sqrt(q).
        assert pow(base, (q - 1) // 2, q) == q - 1
        assert 3 << 78 <= x < 1 << 80 and x % (1 << 40) == 0
        assert x % 3 and not odd_power(x)
        assert pow(x, DEGREE, q) == q - 1
        assert all(pow(x, DEGREE, p) != p - 1 for p in trial)
    print("Verified certificates:", len(rows), "trial moduli per x:", len(trial))


def dyadic_rank(rows):
    """Columns are all odd-prime signs, the sign of x and the quartic sign of 2."""
    columns = [0] * (len(PRIMES) + 1)
    for bit, (q, _, x) in enumerate(rows):
        assert (q - 1) % (2 * DEGREE) == 0
        signs = [pow(p, (q - 1) // 2, q) for p in PRIMES[1:]]
        signs.append(pow(x, (q - 1) // 2, q))
        assert signs[-1] == pow(-1, (q - 1) // (2 * DEGREE), q)
        signs.append(pow(2, (q - 1) // 4, q))
        for i, sign in enumerate(signs):
            assert sign in (1, q - 1)
            if sign != 1:
                columns[i] |= 1 << bit
    pivots = {}
    for column in columns:
        while column:
            low = column & -column
            if low not in pivots:
                pivots[low] = column
                break
            column ^= pivots[low]
    return len(pivots)


def odd_ranks(rows, ell):
    """Project small primes to order ell and reduce from right to left online."""
    pivots = {}
    for index, (q, base, x) in enumerate(rows, 1):
        power = (q - 1) // ell
        assert pow(x, power, q) == 1 and pow(base, power, q) != 1
        values = [pow(p, power, q) for p in PRIMES]
        generator = next(v for v in values if v != 1)
        logs = {}
        value = 1
        for i in range(ell):
            logs[value] = i
            value = value * generator % q
        assert len(logs) == ell and value == 1
        row = [logs[v] for v in values]
        while row:
            if not row[-1]:
                row.pop()
                continue
            j = len(row) - 1
            if j not in pivots:
                inverse = pow(row[-1], -1, ell)
                pivots[j] = [v * inverse % ell for v in row]
                break
            row = [(v - row[-1] * w) % ell for v, w in zip(row, pivots[j])]
        if index >= 97:
            yield len(pivots)


def times(moduli):
    """Lift an exponent orbit, keeping only residues with a short signed lift."""
    seed = (31, 97, 37, 71)
    product = prod(seed)
    assert set(seed) <= set(moduli) and product > 2**15
    period, residue = 0, 1
    offsets = []
    while True:
        z = (residue + product // 2) % product - product // 2
        if abs(z) < 1 << 14:
            offsets.append((period, z))
        period += 1
        residue = 2 * residue % product
        if residue == 1:
            break
    for ell in moduli:
        if ell in seed:
            continue
        stride = pow(2, period, ell)
        repeats = next(k for k in range(1, ell) if pow(stride, k, ell) == 1)
        offsets = [(j, z) for i, z in offsets
                   for j in range(i, i + repeats * period, period)
                   if pow(2, j, ell) == z % ell]
        period *= repeats
    return sorted((t, z) for i, z in offsets
                  for t in range(i + 23, MAX_T + 1, period))


def prime_powers(n):
    """Factor the smooth group orders as pairs (p, p^k)."""
    p = 2
    while p*p <= n:
        power = 1
        while n % p == 0:
            n //= p
            power *= p
        if power > 1:
            yield p, power
        p += 1
    if n > 1:
        yield n, n


def order(base, modulus, multiple):
    assert pow(base, multiple, modulus) == 1
    for p, _ in prime_powers(multiple):
        while multiple % p == 0 and pow(base, multiple // p, modulus) == 1:
            multiple //= p
    return multiple


def symbolic(rows, moduli):
    for (q, _, _), ell in zip(EXTRA, (257, 673)):
        step = 2 * DEGREE * ell
        j, rest = divmod(q - 1, step)
        assert not rest and j <= 4096 and pow(3, (q-1)//ell, q) != 1
        # Every earlier in-range progression entry is provably composite.
        assert all(pow(2, k*step, k*step + 1) != 1
                   for k in range((1 << 38) // step + 1, j))

    orders = [order(3, q, q - 1) for q, _, _ in rows + EXTRA]
    auxiliary = (1 << 48) - 1
    assert auxiliary // gcd(auxiliary, lcm(*orders[:-2])) == 257 * 673
    joint = lcm(*orders)
    assert joint % auxiliary == 0
    product = prod(moduli)
    assert product << 22 > 1 << 68
    period = lcm(*(order(2, p, p - 1) for p in moduli))
    assert period == 1_791_775_440 and period % 48 == 0 and period > MAX_T

    # Additional dyadic lift after removing x: 200 rows have x sign +1,
    # so rank 97 is full on all the remaining columns.
    lifted = [row for row in rows if (row[0] - 1) % (1 << 24) == 0]
    assert len(lifted) == 200 and dyadic_rank(lifted) == 97
    assert product << 24 > 1 << 70
    # The odd exponents other than 3 now vanish at 70 bits. At level 25
    # only the pair (2, 3) is needed, despite a deficient larger matrix.
    last = [row for row in lifted if (row[0] - 1) % (1 << 25) == 0]
    assert len(last) == 95 and dyadic_rank(last) == 94
    signs = {(pow(2, (q-1)//4, q) == 1, pow(3, (q-1)//2, q) == 1)
             for q, _, _ in last}
    assert len(signs) == 4
    print("Dyadic ranks at levels 24 and 25: 97/97 and 94/97, restricted pair 2/2")

    # For k=t-23, the auxiliary modulus fixes 2^k by k mod 48.
    # Each signed z with |z| < 2^47 has a unique centered representative.
    for bits in (64, 68, 69, 70):
        possible = []
        for j in range(48):
            z = (pow(2, j, auxiliary) + auxiliary//2) % auxiliary - auxiliary//2
            if abs(z) >= 1 << (bits - 23):
                continue
            if z < 0:
                assert z == 1 - (1 << 47)
                assert z % 31 not in {pow(2, i, 31) for i in range(5)}
                continue
            assert z == 1 << j
            # Since z=2^j, the eight old congruences force k=j mod period.
            possible.extend(range(j + 23, MAX_T + 1, period))
        assert possible == list(range(23, bits))
        print("Exponent bound in bits:", bits, "feasible times from 23:", possible[0], possible[-1])

    # Distinguish the alias of the short proof from one for every actual q.
    dyadic = joint & -joint
    odd = joint // dyadic
    full_period = lcm(*(order(2, pp, pp - pp//p) for p, pp in prime_powers(odd)))
    assert full_period % period == 0 and pow(2, period, odd) != 1
    t0 = dyadic.bit_length() - 1
    assert 23 <= t0 < 64 and pow(2, t0 + full_period, joint) == dyadic
    print("Alias period for the two moduli:", period,
          "full order alias starts at", t0, "with period", full_period)


def main():
    start = process_time()
    path = Path(__file__).with_name("smooth_certificates.txt")
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
    assert len(rows) == 389 and len(PRIMES) == 97
    check_rows(rows + EXTRA)
    rank = dyadic_rank(rows)
    print("Dyadic rank including x and the quartic sign of 2:", rank)
    assert rank == 98
    moduli = []
    for i, pair in enumerate(PAIRS):
        block = rows[97*i:97*(i+1)] if i < 3 else rows[291:]
        step = 2 * DEGREE * prod(pair)
        for q, _, _ in block:
            assert (q - 1) % step == 0 and 1 <= (q - 1) // step <= 4096
        for ell in pair:
            ranks = list(odd_ranks(block, ell))
            print("ell", ell, "ranks after 97 and any extra row:", ranks)
            assert ranks[0] == (96 if ell == 59 else 97) and ranks[-1] == 97
            if ranks[0] == 97:
                moduli.append(ell)
    first = times(moduli)
    assert first == [(23 + j + 61_785_360*k, 1 << j) for k in range(6) for j in range(14)]
    final = times(moduli + [59])
    assert final == [(23 + j, 1 << j) for j in range(14)]
    print("Feasible pairs before and after the final row:", len(first), len(final))
    print("Final pairs:", final)
    symbolic(rows, moduli + [59])
    print("CPU seconds:", process_time() - start)


if __name__ == "__main__":
    main()
