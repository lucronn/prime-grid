"""Check the single-P signed criterion for the quartic grid."""

from math import gcd, isqrt, prod

from flint import ctx, fmpz

from grid_inspector_union import ARCHIVE, VARIABLE, P


def small_orders(limit):
    """All odd primes <= limit dividing 2**(P-1)-1."""
    assert P - 1 == 4 * 103 * 200461
    assert all(fmpz(r).is_prime() for r in (103, 200461))
    result = {3, 5}
    for step in (206, 400922):
        for r in range(step + 1, limit + 1, step):
            if pow(2, P - 1, r) == 1 and fmpz(r).is_prime():
                result.add(r)
    return sorted(result)


def grid_bounds():
    upper_bits = 12 + 4 * (sum(ARCHIVE) + prod(VARIABLE).bit_length())
    # Loose upper bound suffices to make the same short list.
    d_bits = upper_bits - 4 * P
    assert d_bits + 4 < P - 1
    deep = small_orders(upper_bits // 21 + 1)
    screened = small_orders(upper_bits // 12 + 1)
    full = small_orders(upper_bits // 4 + 1)
    assert deep == [3, 5, 41201, 3207377]
    assert screened == deep + [17325013]
    assert full == screened + [81788089, 82589933]
    for primes in (deep, screened, full):
        modulus = 2 * prod(primes)
        print("Pair-count modulus", modulus, "bits", modulus.bit_length())


def squarefree_table(limit):
    possible = bytearray([1]) * (limit + 1)
    for i in range(2, isqrt(limit) + 1):
        square = i * i
        possible[square::square] = bytes(limit // square)
    return possible


def measure(n):
    """Use complementary pairs to obtain both count and ordinary sum."""
    assert n % 3 == 2
    pairs = [d for d in range(1, isqrt(n) + 1) if n % d == 0]
    signed = sum((d - n // d) * (1 if d % 3 == 1 else -1) for d in pairs)
    return pairs, signed


def squarefree_sum(n, pairs, flags):
    # Both members of a pair can be large. A repeated prime in either
    # member also has square dividing n, hence occurs among these pairs.
    repeated = [d for d in pairs if d > 1 and n % (d * d) == 0]
    total = 0
    for d in pairs:
        sign = 1 if d % 3 == 1 else -1
        if flags[d]:
            total += sign * d
        other = n // d
        if all(other % (a * a) for a in repeated):
            total -= sign * other
    return total


def controls():
    rows = [
        (p, d)
        for p in range(67, 350)
        if fmpz(p).is_prime()
        for d in range(4, p // 16 + 1, 6)
    ]
    rows.append((941, 34))
    flags = squarefree_table(isqrt(max(1 + d * p**4 for p, d in rows)))
    primes = false_signed = false_count = 0
    for p, d in rows:
        assert p > 16 * d
        n = 1 + d * p**4
        prime = bool(fmpz(n).is_prime())
        pairs, signed = measure(n)
        count = 2 * len(pairs)
        light = squarefree_sum(n, pairs, flags)
        count_ok = count % 4 == 2 and gcd(count // 2, p - 1) == 1
        assert (count_ok and signed % p == 0) == prime
        assert (count % 4 == 2 and light % p == 0) == prime
        primes += prime
        false_signed += not prime and signed % p == 0
        false_count += not prime and count_ok
    print(
        "Labels, primes, signed-only and count-only false hits",
        len(rows),
        primes,
        false_signed,
        false_count,
    )
    # Outside the claimed size hypothesis both criteria can accept a composite.
    p, d = 5, 388
    n = 1 + d * p**4
    assert n == 7**4 * 101
    pairs, signed = measure(n)
    assert len(pairs) == 5 and gcd(len(pairs), p - 1) == 1
    assert signed % p == squarefree_sum(n, pairs, flags) % p == 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    ctx.threads = 1
    grid_bounds()
    controls()
