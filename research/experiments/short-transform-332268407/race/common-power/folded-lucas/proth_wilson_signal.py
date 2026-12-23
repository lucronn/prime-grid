"""Wilson and Bernoulli fractional signals, low 2-adic digits and shared weights."""

from collections import Counter
from functools import cache
from itertools import islice
from math import gcd, prod

from flint import arb, fmpq, fmpz, nmod_poly

from proth_subfield import M, MAX_V, proth_mask


FIELD = 7_826_561
BITS = 123


def code(label):
    assert 1 <= label < FIELD
    return 1 + sum(pow(label, j, FIELD) << (23 + 25 * (j - 1)) for j in range(1, 5))


def decode(packed):
    count = packed % (1 << 23)
    if count > 4:
        return count, None
    powers = [(packed >> (23 + 25 * j)) % (1 << 25) for j in range(4)]
    # Coefficients in descending order of the monic polynomial with these power sums.
    coefficients = [1]
    for j in range(1, count + 1):
        total = sum(coefficients[j - k] * powers[k - 1] for k in range(1, j + 1))
        coefficients.append(-total * pow(j, -1, FIELD) % FIELD)
    roots = nmod_poly(coefficients[::-1], FIELD).roots()
    labels = sorted(int(x) for x, multiplicity in roots)
    assert len(labels) == count and sum(code(x) for x in labels) == packed
    return count, labels


def read(value, bits):
    """Read the first bits + 1 binary places, then round on the circle."""
    fractional = value - value.floor()
    window = int((fractional * (1 << (bits + 1))).floor())
    return ((window + 1) // 2) % (1 << bits)


def squarefree_divisors(primes):
    terms = [(1, 1)]
    for p in primes:
        terms.extend([(d * p, -sign) for d, sign in terms])
    return terms


@cache
def bernoulli(index):
    return fmpq.bernoulli(index)


def filtered(index):
    factors = [int(p) for p, e in fmpz(index).factor()]
    terms = squarefree_divisors(factors)
    return sum(sign * bernoulli(index // t) for t, sign in terms)


def valuation(x):
    def order(n):
        return (n & -n).bit_length() - 1
    assert x
    return order(int(x.numerator)) - order(int(x.denominator))


@cache
def local_constant(last):
    constant = fmpq(-3, 5)
    for j in range(6, last + 1, 2):
        constant -= bernoulli(j) * (1 << (j - 1)) / j
    assert valuation(constant) == 0
    return constant


def check_local(index, m, signal):
    """All small indices use N=5*2^m*v. The missing Taylor tail starts above bit 55."""
    constant = local_constant(64)
    phi = prod((int(p) - 1) * int(p)**(e - 1) for p, e in fmpz(index).factor())
    assert valuation(signal - constant * phi) >= 2 * m - 1
    assert valuation(signal) == valuation(fmpq(phi))


def shifted_weights(rows):
    """Return integer coefficients of Bernoulli numbers at multiples of B/10."""
    table = Counter()
    updates = 0
    for v, value in rows:
        primes = [int(p) for p, e in fmpz(v).factor() if p != 5]
        for t, sign in squarefree_divisors(primes):
            table[v // t] += sign * value
            updates += 1
    combined = Counter()
    for w, weight in table.items():
        combined[10 * w] += weight
        combined[5 * w] -= weight
        combined[2 * w] -= weight
        combined[w] += weight
    return table, combined, updates


def small_signals():
    totals = Counter()
    for m, length in ((5, 11), (6, 5), (7, 5)):
        base = 5 << m
        rows = []
        labels = []
        for label in range(1, length + 1):
            v = 6 * label - 5
            index = base * v
            n = index + 1
            wilson = fmpq(fmpz.fac_ui(index), n)
            signal = filtered(index)
            assert (signal - wilson).denominator == 1
            check_local(index, m, signal)
            block = (bernoulli(index) - bernoulli(index // 2)
                     - bernoulli(index // 5) + bernoulli(index // 10))
            count = sum(fmpz(base * h + 1).is_prime() for h in range(1, v + 1)
                        if v % h == 0 and (v // h) % 5 != 0)
            assert int((block + fmpq(1, 2)).floor()) % (1 << m) == count
            rows.append((v, code(label), wilson, signal))
            if fmpz(n).is_prime():
                labels.append(label)
            # Small base permits three bits at a time. Recover each code bit's sum.
            bit_sums = []
            for col in (2, 3):
                packed = 0
                for bit in range(BITS):
                    value = sum((row[col] for row in rows if row[1] >> bit & 1),
                                start=fmpq(0))
                    packed += read(value / 8, 3) << bit
                bit_sums.append(packed)
            assert bit_sums[0] == bit_sums[1] == sum(code(x) for x in labels)
            assert decode(bit_sums[0]) == (len(labels), labels)
            totals[len(labels)] += 1
        _, weights, _ = shifted_weights((v, c) for v, c, _, _ in rows)
        shared = sum(weight * bernoulli((base // 10) * k) for k, weight in weights.items())
        assert shared == sum(c * signal for v, c, _, signal in rows)
    print("small prefixes by prime count", dict(totals))


def planted():
    base = 5**24 << 160
    # These labels supply synthetic fractions, independent of any primality claim.
    labels = [FIELD - 2, 1, 123_456, 6_543_210, 42]
    for count in range(len(labels) + 1):
        value = fmpq(0)
        for x in labels[:count]:
            v = 6 * x - 5
            value += fmpq((base >> BITS) * v * code(x), base * v + 1)
        packed = read(value, BITS)
        expected = sorted(labels[:count]) if count <= 4 else None
        assert decode(packed) == (count, expected)
    print("planted full-width codes", len(labels) + 1)


def positions(mask):
    for index, byte in enumerate(mask):
        while byte:
            lowest = byte & -byte
            yield 8 * index + lowest.bit_length() - 1
            byte -= lowest


def interval_check():
    for v, digits in ((1, 100_000_000), (7, 100_000_001), (MAX_V, 100_000_009)):
        lower = (arb(5**24 * v).log() + M * arb(2).log()) / arb(10).log()
        # The shift in the logarithm from adding one is below 1/B.
        assert digits - 1 < lower and lower + arb(2)**-100 < digits
    assert (5**24 * pow(2, M, 17) + 1) % 17 == 0
    length = 32
    end = 6 * length - 5
    for k in range(5):
        table, _, _ = shifted_weights((6 * j + 1, j**k) for j in range(length))
        for w in range(1, end + 1):
            if gcd(w, 6) == 1:
                direct = sum(int(fmpz(t).moebius_mu()) * ((w * t - 1) // 6)**k
                             for t in range(1, end // w + 1) if t % 6 == w % 6 and t % 5)
                assert table[w] == direct


def archive_prefix():
    mask = proth_mask()
    rows = []
    for label, j in enumerate(islice(positions(mask), 8192), start=1):
        v = 6 * j + 1
        rows.append((v, code(label)))
    table, weights, updates = shifted_weights(rows)
    assert sum(weights.values()) == 0
    # Check three moments independently via Jordan totients of the small multipliers.
    for a in (1, 2, 3):
        expected = 0
        for v, coefficient in rows:
            jordan = prod((int(p)**a - 1) * int(p)**(a * (e - 1))
                          for p, e in fmpz(10 * v).factor())
            expected += coefficient * jordan
        assert expected == sum(weight * k**a for k, weight in weights.items())
    assert all(gcd(w, 6) == 1 for w in table)
    print("archive prefix, last v, updates, A entries, nonzero merged weights, max A bits",
          len(rows), rows[-1][0], updates, len(table), sum(bool(x) for x in weights.values()),
          max(abs(value).bit_length() for value in table.values()))
    constant = local_constant(272)
    assert valuation(constant - local_constant(320)) >= 256
    modulus = 1 << 256
    slope = int(constant.numerator) * pow(int(constant.denominator), -1, modulus)
    first = sum(weight * k for k, weight in weights.items())
    residue = slope * 5**23 * first % modulus
    print("low 256 bits of scaled 2-adic sum", f"{residue:064x}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    assert fmpz(FIELD).is_prime() and 4 * FIELD < 2**25
    assert prod((7, 11, 13, 17, 19, 23, 29, 31)) > MAX_V
    small_signals()
    planted()
    interval_check()
    archive_prefix()
