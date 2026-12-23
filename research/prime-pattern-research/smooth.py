"""Test small-prime product representations of shared GFN power residues."""

from collections import Counter
from itertools import chain
from math import log2
from time import process_time

from character import first_root_at_least
from structure import primes_through, progression_primes, strong_prime_check


DEGREE = 1 << 22
ORDER = 2 * DEGREE
LOW, STOP = 3 << 38, 1 << 40
PRIMES = primes_through(509)[1:]
SPECIAL = {17: 8, 97: 4, 193: 8, 257: 128}


def split_symbol(p, m, y):
    """Oriented order-m symbol at p, when p splits in Q(zeta_m)."""
    assert (p - 1) % m == 0
    z = next(i for i in range(2, p) if pow(i, m // 2, p) == p - 1)
    result = 1
    for c in range(1, m, 2):
        beta = 1 - y * pow(z, -c, p)
        result = result * pow(beta, (p-1)//m * pow(c, -1, m), p) % p
    codes = {pow(z, j, p): j for j in range(m)}
    return codes[result]


def columns():
    tables = {}
    for p in PRIMES:
        m = 2
        while True:
            exponent = ORDER // m
            residues = {pow(x, exponent, p) for x in range(int(p == 3), p)}
            codes = {y: split_symbol(p, m, y) for y in residues}
            if any(codes.values()):
                assert m == SPECIAL.get(p, 2) and set(codes.values()) <= {0, m//2}
                tables[p] = [int(codes.get(pow(x, exponent, p), 0) != 0)
                             for x in range(p)]
                break
            m *= 2
    return tables


def independently_negative(x, p):
    if p in (17, 257):
        return x % p != 0
    if p in (97, 193):
        return pow(x, (p-1)//3, p) not in (0, 1)
    # Squaring in the small field, then checking membership in its square set.
    a = x % p
    for _ in range(22):
        a = a*a % p
    return (a + 1) % p not in SQUARES[p]


SQUARES = {p: {j*j % p for j in range(p)} for p in PRIMES}


def row_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            col = row.bit_length() - 1
            if col not in pivots:
                pivots[col] = row
                break
            row ^= pivots[col]
    return len(pivots)


def verify_rank(bases, tables):
    ranks = []
    for primes in ([p for p in PRIMES if p not in SPECIAL], PRIMES):
        rows = [sum(tables[p][x % p] << i for i, p in enumerate(primes)) for x in bases]
        rank = row_rank(rows)
        # Independently form column bitsets; retain dependencies explicitly.
        basis = {}
        relations = []
        for i, p in enumerate(primes):
            column = sum(int(independently_negative(x, p)) << j for j, x in enumerate(bases))
            assert column == sum(((v >> i) & 1) << j for j, v in enumerate(rows))
            mask = 1 << i
            while column:
                bit = column & -column
                if bit not in basis:
                    basis[bit] = column, mask
                    break
                old, used = basis[bit]
                column ^= old
                mask ^= used
            else:
                relations.append([p for j, p in enumerate(primes) if mask & (1 << j)])
        assert rank == len(basis)
        ranks.append((rank, len(primes), relations))
    return ranks


def algebraic_bases():
    bases = set()
    for odd in primes_through(79)[1:]:
        step = 1 << ((40 + odd - 1)//odd)
        start = first_root_at_least(LOW << 40, odd, step)
        stop = first_root_at_least(STOP << 40, odd, step)
        bases.update(y**odd for y in range(start, stop, step))
    assert len(bases) == 609
    return bases


def survivors(indices, count, excluded, trial):
    result = []
    for r in indices:
        x = r << 40
        if x in excluded or r % 3 == 0:
            continue
        if all(pow(x, DEGREE, p) != p - 1 for p in trial):
            result.append(x)
            if len(result) == count:
                return result
    raise ArithmeticError("insufficient survivors")


def cubic_witness(excluded, trial):
    """Construct a surviving composite whose q detects powers of three."""
    for k in range(32769, 65536, 3):
        q = k*ORDER + 1
        if not strong_prime_check(q) or pow(2, q//3, q) != 1 or pow(3, q//3, q) == 1:
            continue
        scale = pow(2, -40, q)
        for base in range(2, 256):
            root = pow(base, k, q)
            if pow(root, DEGREE, q) != q - 1:
                continue
            r = LOW + (root * scale - LOW) % q
            x = r << 40
            if r >= STOP or r % 3 == 0 or x in excluded:
                continue
            if all(pow(x, DEGREE, p) != p-1 for p in trial):
                assert pow(x, DEGREE, q) == q-1 and pow(x, q//3, q) == 1
                return x, q
    raise ArithmeticError("no cubic witness")


def controls():
    counts = Counter()
    trial = [q for q in primes_through(1 << 16) if q % 32 == 1]
    for x in range(128, 1600, 128):
        factors = [q for q in trial if (x**16 + 1) % q == 0]
        counts["verified_prime_divisors"] += len(factors)
        for q in factors:
            for p in PRIMES:
                if q == p:
                    continue
                for m in (2, 4, 8, 16, 32):
                    symbol = pow(p, (q-1)//m, q)
                    assert pow(symbol, m//2, q) == pow(p, q//2, q)
                    counts["local_reductions"] += 1
    small = [q for q in trial if q % 128 == 1]
    batches = chain(((512, r) for r in range(1, 512)),
                    ((4096, r) for r in range(1, 1025)))
    for multiple, r in batches:
        if multiple == 4096 and counts["proth_primes"] >= 5:
            break
        if r % 3 == 0:
            continue
        x = multiple * r
        n = x**64 + 1
        assert r < multiple and n % 12 == 5
        counts["proth_checked"] += 1
        if any(n % p == 0 for p in small):
            continue
        if pow(3, n//2, n) != n-1:
            continue
        counts["proth_primes"] += 1
        for p in SPECIAL:
            for m in (2, 4, 8, 16, 32, 64, 128):
                if (p-1) % m:
                    continue
                y = x**(128//m)
                code = split_symbol(p, m, y % p)
                assert pow(p, (n-1)//m, n) == pow(y, code, n)
                counts["full_prime_symbols"] += 1
    assert counts["full_prime_symbols"] > 0
    print("Controls:", dict(counts))


def main():
    start = process_time()
    controls()
    tables = columns()
    trial = progression_primes(ORDER, 1 << 38)
    excluded = algebraic_bases()
    print("Control and table CPU seconds:", process_time() - start)
    start = process_time()
    low = survivors(range(LOW, STOP), 192, excluded, trial)
    high = survivors(range(STOP-1, LOW-1, -1), 192, excluded, trial)
    assert len(set(low + high)) == 384
    extra = []
    for p in (17, 257):
        r = LOW + (-LOW) % p
        extra.extend(survivors(range(r, STOP, p), 1, excluded | set(low + high + extra), trial))
    x, q = cubic_witness(excluded | set(low + high + extra), trial)
    print("Added r:", [v >> 40 for v in extra], "cubic witness r,q:", x >> 40, q)
    print("Screen CPU seconds:", process_time() - start)
    start = process_time()
    augmented = low + high + extra + [x]
    for name, values in (("low", low), ("high", high), ("union", low+high),
                         ("augmented", augmented)):
        print(name, len(values), verify_rank(values, tables))
    print("Rank and check CPU seconds:", process_time() - start)
    print("Minimum odd log-height:", min(
        (2 * ORDER // SPECIAL.get(p, 2) * log2(p), p) for p in PRIMES))


if __name__ == "__main__":
    main()
