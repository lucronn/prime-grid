"""Decode two addresses on the ternary grid from a 92-bit sum of powers."""

from functools import cache
from itertools import combinations_with_replacement, product
from math import gcd, prod
from random import Random

from flint import ctx, fmpq, fmpz

T = (1 << 26) - 1
PERIODS = (3, 295, 53, 173, 17)
PRIMES = (13, 739_861, 24_169, 762_239, 1_871)
CHECK_PRIME = 8_161_817
MODULUS = prod(PRIMES) * CHECK_PRIME
PERIOD = prod(PERIODS)
CRT_WEIGHTS = tuple(PERIOD // r * pow(PERIOD // r, -1, r) for r in PERIODS)


@cache
def _tables():
    """Enumerate all local sums once, including equal exponent residues."""
    tables = []
    for r, p in zip(PERIODS, PRIMES, strict=True):
        values = [pow(3, x, p) for x in range(r)]
        table = {0: ()}
        table.update((value, (x,)) for x, value in enumerate(values))
        for x, y in combinations_with_replacement(range(r), 2):
            table[(values[x] + values[y]) % p] = (x, y)
        if len(table) != 1 + r + r * (r + 1) // 2:
            raise ArithmeticError(f"Local sum collision modulo {p}")
        tables.append(table)
    return tuple(tables)


def _crt(values):
    return sum(w * x for w, x in zip(CRT_WEIGHTS, values, strict=True)) % PERIOD


def _residue(addresses):
    return sum(pow(3, k, MODULUS) for k in addresses) % MODULUS


def decode(residue, count):
    """Recover sorted k = T - j in [0,T) from sum(3**k) mod MODULUS."""
    if count not in (0, 1, 2):
        raise ValueError("The address decoder accepts zero, one or two hits")
    residue = int(residue) % MODULUS
    if count == 0:
        if residue:
            raise ValueError("An empty set must have residue zero")
        return ()

    local = []
    for table, p in zip(_tables(), PRIMES, strict=True):
        item = table.get(residue % p)
        if item is None or len(item) != count:
            raise ValueError(f"No local match for {count} hits modulo {p}")
        local.append(item)

    total = _crt(sum(item) for item in local)
    if count == 1:
        if total >= T or _residue((total,)) != residue:
            raise ValueError("No matching singleton address")
        return (total,)

    # Each table gives an unordered pair. The total is already exact.
    for orientation in product(*local):
        x = _crt(orientation)
        y = total - x
        if x <= y < T and _residue((x, y)) == residue:
            return (x, y)
    raise ValueError("No matching pair of addresses")


def verify_constants():
    for r, p, table in zip(PERIODS, PRIMES, _tables(), strict=True):
        assert fmpz(p).is_prime() and pow(3, r, p) == 1
        assert all(table[pow(3, i, p)] == (i,) for i in range(r))
        print("Prime, period, unordered pairs", p, r, len(table) - 1 - r)

    q = CHECK_PRIME
    d = q - 1
    assert fmpz(q).is_prime() and fmpz(78_479).is_prime()
    assert d == 2**3 * 13 * 78_479
    tests = [pow(3, d // p, q) for p in (2, 13, 78_479)]
    assert tests == [8_161_816, 3_095_375, 5_033_679]
    assert gcd(d, PERIOD) == 1 and PERIOD > 2 * T
    assert PERIOD * d > T**2 // 4
    assert MODULUS.bit_length() == 92
    print("Check prime, powers", q, tests)
    print("Combined period, lower bound to exceed", PERIOD * d, T**2 // 4)
    print("Address modulus, bits", MODULUS, MODULUS.bit_length())


def address_controls():
    rng = Random(1219)
    largest = T - 1
    cases = [(), (0,), (largest,), (0, largest), (0, 0), (largest, largest)]
    for _ in range(1200):
        cases.append(tuple(sorted((rng.randrange(T), rng.randrange(T)))))
    for addresses in cases:
        assert decode(_residue(addresses), len(addresses)) == addresses
    print("Synthetic cases at the target width", len(cases))

    # These two interpretations agree in every small table.
    for r in PERIODS:
        left = (0, r + PERIOD // r)
        right = (r, PERIOD // r)
        a, b = _residue(left), _residue(right)
        assert (a - b) % prod(PRIMES) == 0 and (a - b) % CHECK_PRIME
        assert decode(a, 2) == left and decode(b, 2) == right
    print("Ambiguities resolved by the check prime", len(PERIODS))


def nearest(value):
    return (2 * value.numerator + value.denominator) // (2 * value.denominator)


def bernoulli_controls():
    """Compute exact small Bernoulli differences and compare with primality."""
    for s, t in ((5, 3), (6, 2), (7, 3), (9, 2)):
        step = (3**t) << s
        assert not fmpz((1 << s) + 1).is_prime()
        hits = tuple(k for k in range(t) if fmpz(1 + step // 3**k).is_prime())
        delta = fmpq.bernoulli(step // 2) - fmpq.bernoulli(step)
        total = nearest(step * delta) - step * nearest(delta)
        assert total == sum(3**k for k in hits)
        assert decode(total, len(hits)) == hits
        # Here step < MODULUS. Exercise the single-round formula modulo 13.
        first = nearest((step - step % 13) * delta) % 13
        assert _tables()[0][int(first)] == hits
        print("Small s, t, addresses, residue modulo 13", s, t, hits, first)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    verify_constants()
    address_controls()
    bernoulli_controls()
