"""Finite Hankel minors and independent recurrence checks for dyadic_tail.md."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import gcd, isqrt, prod

from dyadic import B, N_BITS
from primitive import divisors
from reciprocal_check import complexity
from structure import primes_through
from theta_decode import Field, poly_gcd, powers, trim


RATIOS = ((241, 247), (241, 399), (433, 247), (433, 399),
          (433, 669), (433, 687), (1217, 703), (1217, 1083),
          (1217, 1387), (1217, 1729), (1217, 1937), (1217, 2223))
SURVIVORS = {92_658_418, 10_578_690, 51_093_874, 112_825_978,
             86_022_970, 4_719_706, 116_968_290}  # dyadic_sieve.c --inspect
T_BITS = (N_BITS+1)//2


def companion_witness(a, c):
    """Find a nonsquare discriminant for the other possible deficit product."""
    for p in primes_through(97)[1:]:
        if (a*c) % p == 0:
            continue
        t = pow(2, T_BITS, p)
        u = a*(t-1)*pow(c, -1, p)
        v = c*(t+1)*pow(a, -1, p)
        disc = ((u+v-1)**2-4*(pow(2, N_BITS, p)-1)) % p
        if pow(disc, (p-1)//2, p) == p-1:
            return p, disc
    raise ArithmeticError("No small discriminant witness")


def target():
    assert 2*T_BITS == N_BITS+1
    candidates = []
    for a, c in RATIOS:
        assert gcd(a, c) == 1
        assert pow(2, T_BITS, a) == a-1 and pow(2, T_BITS, c) == 1
        ratio = Q(a, c)
        assert abs(ratio-1/ratio) > Q(1, 32) and ratio+1/ratio < Q(243, 100)
        tag = (2+a*pow(c, -1, B)-c*pow(a, -1, B)) % B or B
        resultant = abs(c*c+2*a*c-a*a)
        assert gcd(resultant, pow(2, N_BITS, resultant)-1) == 1
        p, disc = companion_witness(a, c)
        candidates.append(tag)
        if (a, c) == RATIOS[0]:
            assert tag in SURVIVORS and (p, disc) == (7, 6)
            assert Q(20006, 10000) < ratio+1/ratio < Q(2001, 1000)
    assert SURVIVORS.issubset(candidates)
    # Use T > 2^100. The endpoint slack controls a whole block in s/T.
    c = Q(241, 247)
    assert Q(20006, 10000)+Q(B+4, 2**100) < c+1/c < Q(2001, 1000)-Q(B+4, 2**100)
    assert Q(20006, 10000)**2 > 4*Q(41**2, 41**2-1)
    assert 16_000*B**3 < 2**100
    print("inspect multipliers", *candidates)
    print("surviving anchors, first tag, log2 Hankel order",
          len(SURVIVORS), candidates[0], T_BITS-27)


def clipped_table(n, size, unitary):
    """Encode each consecutive block by the parity bits of its coefficients."""
    h = 1 << n
    blocks = bytearray(h//size)
    for d in range(1, h, 4):
        e = -pow(d, -1, h) % h
        if unitary and gcd(d, e) != 1:
            continue
        k = (d*e+1)//h
        block, bit = divmod(k-1, size)
        blocks[block] ^= 1 << bit
    return blocks


def finite_checks():
    field = Field(8)
    tags = powers(field, field.generator(17), 8)
    lookup = [0]
    for tag in tags:
        lookup += [x ^ tag for x in lookup]
    for unitary in (False, True):
        totals = Counter()
        for n in (9, 11, 13, 15, 17):
            t = 1 << ((n+1)//2)
            for size in (4, 8):
                blocks = clipped_table(n, size, unitary)
                width = t//size
                assert not any(blocks[-width:])
                for mask in range(1, 1 << size):
                    totals["masks"] += 1
                    last = next((i for i in range(len(blocks)-1, -1, -1)
                                 if lookup[blocks[i] & mask]), None)
                    if last is None:
                        totals["all zero"] += 1
                        continue
                    if last+1 < width:
                        totals["too early"] += 1
                        continue
                    # Reverse the columns. Row i must have i leading zeros
                    # in reverse row order, then a nonzero pivot.
                    tail = [lookup[mask & x] for x in blocks[last-width+1:last+width]]
                    assert len(tail) == 2*width-1
                    for i in range(width):
                        row = tail[i:i+width][::-1]
                        assert not any(row[:i]) and row[i]
                    totals["minors"] += 1
                    totals["pivots"] += width
        print("unitary, finite controls", unitary, dict(totals))


def surviving_orders(ds, unitary):
    """Collect primitive orders with odd multiplicity after inclusion-exclusion."""
    orders = set()
    for d in ds:
        radical = prod(p for p in primes_through(d) if d % p == 0)
        for u in divisors(radical) if unitary else (1,):
            orders.symmetric_difference_update(divisors(d*u))
    return orders


@cache
def modes(order, mask):
    field = Field(4)
    weights = powers(field, field.generator(5), 4)
    polynomial = trim([x if mask >> i & 1 else 0 for i, x in enumerate(weights)])
    common = poly_gcd(field, polynomial, [1]+[0]*(order-1)+[1])
    nonzero = order-(len(common)-1)
    return nonzero-sum(modes(j, mask) for j in divisors(order)[:-1])


def translated_checks():
    field = Field(4)
    tags = powers(field, field.generator(5), 4)
    for limit in (8, 16, 32):
        ds = [d for d in range(1, limit, 4) if d % 3]
        for unitary in (False, True):
            orders = surviving_orders(ds, unitary)
            # Count directly, without expanding the coprimality indicator.
            length = 2*sum(d*d if unitary else d for d in ds)
            positions = []
            for j in range(length):
                support = 0
                for i in range(4):
                    value = 4096*(4*j+i+1)-1
                    count = sum(value % d == 0 and (not unitary or gcd(d, value//d) == 1)
                                for d in ds)
                    support |= (count % 2) << i
                positions.append(support)
            observed = []
            for mask in range(1, 16):
                table = [0]
                for i, tag in enumerate(tags):
                    weight = tag if mask >> i & 1 else 0
                    table += [x ^ weight for x in table]
                predicted = sum(modes(j, mask) for j in orders)
                actual = complexity([table[x] for x in positions])
                assert actual == predicted
                observed.append(actual)
            print("divisor limit, unitary, masks, minimum and maximum order",
                  limit, unitary, len(observed), min(observed), max(observed))


if __name__ == "__main__":
    target()
    finite_checks()
    translated_checks()
