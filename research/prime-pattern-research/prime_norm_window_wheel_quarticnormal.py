"""Nonlinear combinations of degree-four mod-two Hecke data, with direct labels."""

from collections import Counter
from math import isqrt
from sys import argv
from time import process_time

from flint import fmpz

from prime_norm_window_wheel_quarticgaussian import value, rows
from quadratic_line_radius_strip_singular_grid_cmhecke import (
    apply, discriminants, hecke, positions,
)


PAIRS = [(n-j, j) for n in range(5) for j in range(n+1)]


def spread(value):
    return sum(1 << (2*i) for i in positions(value))


def dual():
    degrees = [1+8*spread(i)+16*spread(j) for i, j in PAIRS]
    top = max(degrees)
    series = discriminants(top, 5*top)
    x, y = (hecke(p, series, top) for p in (3, 5))
    pivots = {}
    for d in degrees:
        column = 0
        for index, (i, j) in enumerate(PAIRS):
            entry = 1 << d
            for op in (x,)*(2*i)+(y,)*(2*j):
                entry = apply(op, entry)
            column |= (entry >> 1 & 1) << index
        poly = 1 << d
        while column:
            pivot = column.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = (column, poly)
                break
            row, correction = pivots[pivot]
            column ^= row
            poly ^= correction
    assert len(pivots) == len(PAIRS)
    adapted = {}
    for index, pair in enumerate(PAIRS):
        column, poly = 1 << index, 0
        while column:
            row, correction = pivots[column.bit_length()-1]
            column ^= row
            poly ^= correction
        adapted[pair] = poly
        for t, op in enumerate((x, y)):
            lowered = list(pair)
            lowered[t] -= 1
            assert apply(op, apply(op, poly)) == adapted.get(tuple(lowered), 0)
        assert bool(poly & 2) == (pair == (0, 0))
    print("Dual coordinates", {ij: list(positions(m)) for ij, m in adapted.items()})
    return adapted


def coefficients(adapted, bound):
    # At addresses 1 mod 8, each increase of degree by eight multiplies
    # the compressed series by the odd-square series.
    limit = bound//8
    terms = [j*j for j in range(1, isqrt(limit)+1, 2)]
    mask = (1 << (limit+1))-1
    base = sum(1 << ((j*j-1)//8) for j in range(1, isqrt(bound)+1, 2))
    basis = {1: base}
    for d in range(9, 258, 8):
        high = 0
        for shift in terms:
            high ^= base << shift
        base = high & mask
        basis[d] = base
    tables = {}
    for key, polynomial in adapted.items():
        bits = 0
        for d in positions(polynomial):
            bits ^= basis[d]
        tables[key] = bits.to_bytes(limit//8+1, "little")
    return tables


def read(tables, n):
    assert n % 8 == 1
    byte, bit = divmod(n//8, 8)
    return {ij: (data[byte] >> bit) & 1 for ij, data in tables.items()}


def classify(n, tables, stats, examples):
    if isqrt(n)**2 == n:
        stats["squares"] += 1
        return
    factors = [(int(p), e) for p, e in fmpz(n).factor()]
    prime = factors == [(n, 1)]
    squarefree = all(e == 1 for _, e in factors)
    kind = "prime" if prime else "squarefree" if squarefree else "repeated"
    stats["total", kind] += 1
    c = read(tables, n)
    assert not c[0, 0]
    old = c[1, 0] and c[0, 1]
    pair = c[2, 0] and c[0, 2]
    quadratic = pair and not (c[1, 0] or c[0, 1])
    normal = c[3, 0] ^ c[1, 2]
    next_normal = c[3, 1] ^ c[1, 3]
    last = c[4, 0] ^ c[2, 2] ^ c[0, 4]
    cubic = quadratic and normal
    short = pair and c[1, 2]
    tightened = cubic and not c[1, 1]
    fourth = quadratic and not normal and next_normal and last
    if prime:
        assert c[1, 0] == c[0, 1]
        assert c[2, 0] ^ c[1, 1] ^ c[0, 2] == 0
        assert not c[1, 0] or not (c[2, 0] or c[0, 2])
        if quadratic:
            assert not c[3, 0] and not c[0, 3]
    if squarefree:
        assert short == cubic
        assert prime or not (old or cubic or fourth)
    odd = [(p, e) for p, e in factors if e % 2]
    if fourth or old:
        assert len(odd) == 1 and odd[0][1] % 4 == 1
    if quadratic and len(odd) > 1:
        assert len(odd) == 2
        assert all(p % 16 == 1 and e % 4 == 1 for p, e in odd)
        assert normal == sum(p % 32 == 17 for p, _ in odd) % 2
    for label, hit in (("old", old), ("pair", quadratic), ("cubic", cubic),
                       ("short", short), ("tight", tightened), ("fourth", fourth),
                       ("union", old or cubic or fourth)):
        if hit:
            stats[label, kind] += 1
            examples.setdefault((label, kind), (n, factors))


def test(numbers, bound, adapted):
    start = process_time()
    tables = coefficients(adapted, bound)
    print("Coefficient CPU", process_time()-start)
    stats = Counter()
    examples = {}
    for n in numbers:
        assert n % 32 == 1 and 1 < n <= bound
        classify(n, tables, stats, examples)
    for label in ("total", "old", "pair", "cubic", "short", "tight", "fourth", "union"):
        print(label, [stats[label, k] for k in ("prime", "squarefree", "repeated")])
    print("Squares skipped", stats["squares"], "examples", examples)
    return tables


def counterexamples(tables):
    count = Counter()
    for p in (17, 97, 113, 193, 241, 257, 337, 353, 401):
        for q in (17, 97, 113, 193, 241, 257, 337, 353, 401):
            if p >= q:
                continue
            assert fmpz(p).is_prime() and fmpz(q).is_prime()
            c = read(tables, p*q)
            if c[2, 0] and c[0, 2]:
                assert c[3, 0] ^ c[1, 2] == int(p*q % 32 == 17)
                count[p*q % 32] += 1
    assert set(count) == {1, 17}
    print("Two-prime quadratic hits at both residues", dict(count))


def invisible(adapted):
    # 31^14 = 1 mod 64, and T_31^8 kills all coordinates in this finite space.
    op = hecke(31, discriminants(257, 31*257), 257)
    for vector in adapted.values():
        prior, current = 0, vector
        for _ in range(14):
            prior, current = current, apply(op, current) ^ prior
        assert current == vector
    assert pow(31, 14, 64) == 1
    print("Unchanged coordinates at exponent 14", len(adapted))


def parities():
    counts = Counter()
    for vector in range(256):
        if vector.bit_count() % 2:
            continue
        # Multiplicity mod (s+1) of the occurrence polynomial.
        polynomial = vector
        order = 0
        while polynomial:
            if polynomial.bit_count() % 2:
                break
            quotient = 0
            while polynomial:
                lead = polynomial.bit_length()-2
                quotient ^= 1 << lead
                polynomial ^= 3 << lead
            polynomial = quotient
            order += 1
        reduced = (vector ^ (vector >> 4)) & 15
        assert (order == 3) == (reduced == 15)
        assert (order == 4) == (reduced == 0 and (vector & 15).bit_count() % 2 == 1)
        counts[order if vector else 8] += 1
    assert counts[3] == 16 and counts[4] == 8
    print("Eight-conjugate parities by capped order", dict(sorted(counts.items())))


if __name__ == "__main__":
    basis = dual()
    if argv[1:] == ["panel"]:
        panel = [value(5, v, -s) for v, s in rows()]
        print("Labels, distinct", len(panel), len(set(panel)))
        test(sorted(set(panel)), max(panel), basis)
    else:
        assert len(argv) == 1
        data = test(range(33, 2**18+1, 32), 2**18, basis)
        counterexamples(data)
        invisible(basis)
        parities()
