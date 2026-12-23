"""Finite checks of oriented symbol aggregate support on small GFN examples."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, prod
from struct import pack

from flint import fmpz

from character import factors, jacobi
from structure import primes_through


A = 8


def axes_of(base):
    entries = fmpz(base).factor()
    return tuple(int(p) for p, _ in entries), tuple(int(v) for _, v in entries)


def cells(base, modulus):
    axes, powers = axes_of(base)
    assert modulus % (A*A) == modulus % (8*prod(axes)) == 0
    rows = set()
    classes = 0
    for c in range(1, modulus, A):
        if gcd(c, modulus) != 1:
            continue
        k = (c-1)//A
        if jacobi(base, c) != (-1)**k:
            continue
        classes += 1
        choices = [range(int(jacobi(p, c) == -1), A, 2) for p in axes]
        for symbols in product(*choices):
            if sum(v*s for v, s in zip(powers, symbols, strict=True)) % A == k % A:
                rows.add((c, symbols))
    phi = sum(gcd(c, modulus) == 1 for c in range(modulus))
    assert classes == phi//A
    if gcd(*powers) == 1:
        assert len(rows) == classes*(A//2)**(len(axes)-1)
    return rows


def projected_row(q, base, axes, small):
    rough = q-1
    for p in small:
        while rough % p == 0:
            rough //= p
    image = pow(base, rough, q)
    if pow(image, A//2, q) != q-1:
        return None
    beta = pow(image, pow(rough, -1, A), q)
    assert pow(beta, A//2, q) == q-1 and pow(beta, rough, q) == image
    # Recover the three bits by stripping low bits and testing the remaining sign.
    symbols = []
    for p in axes:
        value = pow(p, (q-1)//A, q)
        exponent = 0
        for bit in (1, 2, 4):
            sign = pow(value, A//(2*bit), q)
            assert sign in (1, q-1)
            if sign == q-1:
                exponent += bit
                value = value*pow(beta, -bit, q) % q
        assert value == 1
        assert pow(beta, exponent, q) == pow(p, (q-1)//A, q)
        symbols.append(exponent)
    return beta, tuple(symbols)


def actual(base, modulus, small):
    n = base**4+1
    axes, _ = axes_of(base)
    decomposition = factors(base, 2)
    assert gcd(n, modulus) == 1 and prod(decomposition.elements()) == n
    rows = []
    for q in decomposition.elements():
        assert fmpz(q).is_prime()
        beta, row = projected_row(q, base, axes, small)
        assert beta == base % q
        rows.append(row)
    target = n % modulus, tuple(sum(col) % A for col in zip(*rows, strict=True))
    print("Candidate, prime, factors, rows, target", n, bool(fmpz(n).is_prime()),
          list(decomposition.elements()), rows, target)
    return target


def complement(target, first, modulus):
    c, row = target
    d, other = first
    return c*pow(d, -1, modulus) % modulus, tuple(
        (x-y) % A for x, y in zip(row, other, strict=True))


def pass_density(c, modulus, small):
    """Limiting smooth-projection pass fraction inside a compatible class."""
    result = Fraction(A)
    for p in small:
        if modulus % p:
            result *= 1-Fraction(p, p*p-1)
            continue
        power = 1
        while modulus % (power*p) == 0 and (c-1) % (power*p) == 0:
            power *= p
        result /= power
        if modulus % (power*p):
            result *= Fraction(p, p+1)
    return result


def lift_controls():
    """Count every parity-compatible Frobenius vector on a small two-axis base."""
    base, modulus = 24, 192
    axes, powers = axes_of(base)
    assert powers == (3, 1)
    allowed = cells(base, modulus)
    assert [pass_density(c, modulus, (2, 3)) for c in (1, 41, 49)] == [
        Fraction(1, 48), 1, Fraction(1, 8)]
    for m, rough in ((8, 5), (48, 5), (576, 1)):
        c = (1+m*rough) % modulus
        logs = [range(int(jacobi(p, c) == -1), m, 2) for p in axes]
        rows = Counter()
        for a, b in product(*logs):
            total = (3*a+b) % m
            if gcd(total, m) != m//A:
                continue
            orientation = total//(m//A)
            scale = rough*pow(orientation, -1, A)
            rows[a*scale % A, b*scale % A] += 1
        assert set(rows) == {row for d, row in allowed if d == c}
        assert set(rows.values()) == {4*(m//A)}
        print("Smooth part, class, row count, lifts per row", m, c, len(rows), min(rows.values()))


def completions(target, allowed, modulus, length):
    counts = Counter()
    for start in product(allowed, repeat=length-1):
        last = target
        classes = []
        for cell in start:
            classes.append(cell[0])
            last = complement(last, cell, modulus)
        assert last in allowed
        counts[tuple(classes)] += 1
    panel = (A//2)**(len(target[1])-1)
    assert set(counts.values()) == {panel**(length-1)}
    assert len(counts) == (len(allowed)//panel)**(length-1)
    return sum(counts.values())


def scan(base, modulus, smooth, primes, low, high):
    axes, _ = axes_of(base)
    small = primes_through(smooth)
    target = actual(base, modulus, small)
    allowed = cells(base, modulus)
    assert target in allowed
    counts = [completions(target, allowed, modulus, r) for r in range(1, 3+(base != 70))]
    print("Allowed cells and completion counts", len(allowed), counts)
    present = Counter()
    digest = sha256()
    tried = true_factors = 0
    for q in primes:
        if not low < q <= high or q % A != 1:
            continue
        tried += 1
        answer = projected_row(q, base, axes, small)
        if answer is None:
            continue
        beta, row = answer
        cell = (q % modulus, row)
        assert cell in allowed
        present[cell] += 1
        true_factors += beta == base % q
        digest.update(pack("<II"+"B"*len(row), q, beta, *row))
    missing = sorted(allowed-set(present))
    missing_classes = {c for c, _ in allowed}-{c for c, _ in present}
    print("Tried, passes, true factors, observed, missing, absent classes, target observed",
          tried, present.total(), true_factors, len(present), len(missing),
          sorted(missing_classes), target in present)
    print("Pass and missing-cell digests", digest.hexdigest(),
          sha256(b"".join(pack("<I"+"B"*len(row), c, *row) for c, row in missing)).hexdigest())
    if base == 70:
        assert digest.hexdigest() == "9cd22fa3c723cbe1ed49299485086739bc7614b541492e63da1759e019b68800"
        print("Absent class densities", {c: str(pass_density(c, modulus, small))
                                         for c in sorted(missing_classes)})
        pairs = distinct = 0
        for cell, size in present.items():
            other = complement(target, cell, modulus)
            pairs += other in present
            distinct += size*(present[other]-(cell == other))
        print("Complementary cell pairs, distinct ordered prime pairs", pairs, distinct)
        for bad in ((4, 0, 0), (3, 7, 0)):
            assert all(complement((target[0], bad), cell, modulus) not in allowed for cell in allowed)
    else:
        assert not missing and (present.total(), true_factors) == ({10: 6577, 20: 6615}[base], 0)


def near_pair():
    base, modulus = 320, 320
    n = base**4+1
    small = primes_through(5)
    axes, _ = axes_of(base)
    assert fmpz(n).is_prime()
    target = actual(base, modulus, small)
    first, second = 88873, 117977
    cells_seen = []
    for q in (first, second):
        assert fmpz(q).is_prime()
        beta, row = projected_row(q, base, axes, small)
        assert beta != base % q and n % q
        cells_seen.append((q % modulus, row))
        print("Formal prime, projected base and row", q, beta, row)
    assert complement(target, cells_seen[0], modulus) == cells_seen[1]
    print("Product gap, relative ppm", n-first*second, (n-first*second)*1e6/n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    assert jacobi(4, 17) == 1 and not any(c == 17 for c, _ in cells(4, 64))
    assert (1, (2, 2)) in cells(36, 384)
    assert all((2*a+2*b) % 16 == 8 for a, b in product(range(2, 128, 8), repeat=2))
    lift_controls()
    primes = primes_through(1 << 21)
    for base in (10, 20):
        scan(base, 320, 5, primes, 160001, 1 << 21)
    scan(70, 2240, 7, primes, 0, 1 << 20)
    near_pair()
