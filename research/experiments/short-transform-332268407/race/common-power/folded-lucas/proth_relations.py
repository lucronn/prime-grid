"""Can short continued fractions supply a square root of -1 for the Proth screen?"""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod

from flint import fmpz

from proth_unit import jacobi


def relations(n, v, t, terms):
    """Return (residue, signed norm) with residue^2 equal to the norm modulo n."""
    assert n == 1 + v*t*t
    yield v*t, -v
    initial = isqrt(n)
    shift, denominator, digit = 0, 1, initial
    previous, current = 0, 1
    for i in range(terms):
        previous, current = current, (previous + digit*current) % n
        shift = digit*denominator - shift
        denominator = (n - shift*shift) // denominator
        digit = (initial + shift) // denominator
        signed = denominator if i % 2 else -denominator
        assert current*current % n == signed % n
        yield current, signed


def square_rows(values):
    """Split by gcd until the surviving nonsquare bases are pairwise coprime."""
    pending = [(abs(v), 1 << i) for i, v in enumerate(values)]
    basis = []
    while pending:
        value, mask = pending.pop()
        if not mask or isqrt(value)**2 == value:
            continue
        for i, (other, row) in enumerate(basis):
            d = gcd(other, value)
            if d == 1:
                continue
            basis.pop(i)
            pending.extend([(value//d, mask), (other//d, row), (d, row ^ mask)])
            break
        else:
            basis.append((value, mask))
    return [row for _, row in basis]


def solve(values):
    """Find a subset whose product is a negative square, or certify none exists."""
    negative = sum(1 << i for i, val in enumerate(values) if val < 0)
    basis = {}
    equations = [(negative, 1)]
    equations.extend((row, 0) for row in square_rows(values))
    for mask, rhs in equations:
        while mask:
            bit = mask.bit_length() - 1
            if bit not in basis:
                basis[bit] = mask, rhs
                break
            pivot, target = basis[bit]
            mask ^= pivot
            rhs ^= target
        if not mask and rhs:
            return None
    selected = 0
    for bit, (row, rhs) in sorted(basis.items()):
        if (selected & row).bit_count() % 2 != rhs:
            selected |= 1 << bit
    return selected


def symbol_tables():
    """Legendre bits at small primes. Exclude zero residues when selecting rows."""
    tables = []
    for q in range(3, 2000, 2):
        if any(q % d == 0 for d in range(2, isqrt(q) + 1)):
            continue
        table = bytearray([1]) * q
        for x in range(1, q):
            table[x*x % q] = 0
        tables.append((q, table))
    return tables


def exclusion(values, tables):
    """Exhibit a single Jacobi character that rejects every negative-square product."""
    basis = {}
    for q, table in tables:
        row = table[-1]
        for value in values:
            residue = value % q
            if not residue:
                break
            row = (row << 1) | table[residue]
        else:
            # The low bits are the norm characters, the high bit is for -1.
            modulus = q
            while row:
                pivot = row & -row
                if pivot == 1 << len(values):
                    assert jacobi(-1, modulus) == -1
                    assert all(jacobi(v, modulus) == 1 for v in values)
                    return modulus
                if pivot not in basis:
                    basis[pivot] = row, modulus
                    break
                previous, earlier = basis[pivot]
                row ^= previous
                modulus = modulus * earlier // gcd(modulus, earlier)**2
    raise AssertionError("no independent exclusion certificate")


def attempt(n, v, t, terms):
    rows = list(relations(n, v, t, terms))
    selected = solve([norm for x, norm in rows])
    if selected is None:
        return None
    product = 1
    residue = 1
    for i, (x, norm) in enumerate(rows):
        if selected >> i & 1:
            product *= norm
            residue = residue * x % n
    divisor = isqrt(-product)
    assert divisor*divisor == -product
    root = residue * pow(divisor, -1, n) % n
    assert root*root % n == n-1
    return selected.bit_count()


def controls():
    count = 0
    for values in combinations((-1, -4, -12, -45, -75, -98, -147, 7, 10, 12, 18, 21, 25, 32), 6):
        selected = solve(values)
        valid = []
        for bits in range(1, 1 << len(values)):
            value = prod(v for i, v in enumerate(values) if bits >> i & 1)
            if value < 0 and isqrt(-value)**2 == -value:
                valid.append(bits)
        assert selected in valid if valid else selected is None
        count += 1
    return count


def primes(m, fifth, count):
    t = (5**fifth) << (m//2)
    found = 0
    for j in range(1, 1 << 27):
        v = 1 + 6*j
        if isqrt(v)**2 == v:
            continue
        n = 1 + v*t*t
        if not fmpz(n).is_prime():
            continue
        assert v * 5**(2*fifth) < 1 << m
        assert pow(3, (n-1)//2, n) == n-1
        yield n, v, t
        found += 1
        if found == count:
            return
    raise AssertionError("sample exhausted")


def run():
    print("exhaustive subset controls", controls())
    tables = symbol_tables()
    excluded = 0
    largest = 0
    for m, fifth in ((16, 0), (32, 0), (64, 0), (80, 12), (160, 12), (320, 12)):
        samples = list(primes(m, fifth, 64))
        results = Counter()
        for n, v, t in samples:
            for terms in (8, 32, 128):
                weight = attempt(n, v, t, terms)
                if weight is not None:
                    results[terms] += 1
                    if terms == 128 and weight > 1:
                        results["multiple"] += 1
                else:
                    values = [val for _, val in relations(n, v, t, terms)]
                    modulus = exclusion(values, tables)
                    excluded += 1
                    largest = max(largest, modulus.bit_length())
        sizes = [n.bit_length() for n, _, _ in samples]
        print(m, fifth, len(samples), min(sizes), max(sizes),
              [results[k] for k in (8, 32, 128, "multiple")], flush=True)
    print("independent exclusions and largest certificate in bits", excluded, largest)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    run()
