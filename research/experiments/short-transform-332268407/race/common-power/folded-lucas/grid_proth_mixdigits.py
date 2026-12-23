"""Decimate the mixed Laurent product while keeping the two high indices separate."""

from collections import Counter, defaultdict
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_proth_mix import bands, independent, labels
from grid_proth_mixearly import interval_count, mixed_product


def squares(bits):
    """Number of distinct square residues including zero modulo 2**bits."""
    return 1 + sum(1 << max(0, left - 3) for left in range(bits, 0, -2))


def sections(length, plus, minus):
    first = defaultdict(Counter)
    for x in range(1, isqrt(2*minus) + 1):
        a, r = divmod(x*x, length)
        first[r][a] += 1
    # An isolated high block in each row gives the first matrix full column rank.
    for x in range(length, 2*length):
        a, r = divmod(x*x, length)
        assert first[r][a] == 1
    assert len(first) == squares(length.bit_length()-1)

    right = {1: defaultdict(Counter), -1: defaultdict(Counter)}
    for sign, cap, step, forms in (
        (1, plus, 1, ((16, 2), (8, 3), (-8, 2))),
        (-1, minus, 2, ((3, 2), (6, 3), (-2, 2))),
    ):
        for c, weight in forms:
            for y in range(1, isqrt(cap // abs(c)) + 1, step):
                shift = c*y*y
                r = (sign - shift) % length
                if r in first:
                    b = (shift + r - sign) // length
                    right[sign][r][b] += weight
    return first, right


def rank(rows, p):
    """Sparse elimination of the high-index rows modulo a prime."""
    basis = {}
    for entries in rows.values():
        row = {b: w % p for b, w in entries.items() if w % p}
        while row:
            key = min(row)
            if key not in basis:
                inv = pow(row[key], -1, p)
                basis[key] = {b: v*inv % p for b, v in row.items()}
                break
            scale = row[key]
            for b, w in basis[key].items():
                v = (row.get(b, 0) - w*scale) % p
                if v:
                    row[b] = v
                else:
                    row.pop(b, None)
    return len(basis)


def check_pivots(length, right):
    # Every observed high index b records the competing low residues.
    columns = defaultdict(Counter)
    for sign, rows in right.items():
        for r, row in rows.items():
            for b, v in row.items():
                columns[b][r] += v
    known = set()
    for c, weight in ((-2, 2), (6, 3)):
        for y in range(length+1, 2*length, 2):
            r = (-1 - c*y*y) % length
            b = (c*y*y + r + 1) // length
            assert columns[b][r] == weight
            assert all(t == r or t % 32 == 4 for t in columns[b])
            known.add(r)
    assert len(known) == length // 8
    hits = []
    for y in range(9*length//4+3, 11*length//4, 16):
        r = (-1 - 3*y*y) % length
        b = (3*y*y + r + 1) // length
        assert r % 32 == 4 and columns[b][r] == 2
        hits.append(len(columns[b]) > 1)
        known.add(r)
    assert len(known) == 5*length // 32
    assert all(sum(hits[i:i+29]) <= 2 for i in range(len(hits)))
    return len(known) - sum(hits)


def decimate(first, rows):
    result = Counter()
    for r, row in rows.items():
        for a, x in first[r].items():
            for b, y in row.items():
                result[a+b] += x*y
    return result


def trial(bits):
    length = 1 << bits
    m = 2*bits - 3
    sample = list(labels(m, sum(bands(3), [])))
    plus = max(n for n, _, sign in sample if sign == 1)
    minus = max(n for n, _, sign in sample if sign == -1)
    assert 5*length**2 < plus < 6*length**2 < 24*length**2 < minus
    first, right = sections(length, plus, minus)
    assert right[1].keys() <= right[-1].keys()
    both = {r: row + right[1].get(r, Counter()) for r, row in right[-1].items()}
    pivots = check_pivots(length, right)
    binary = [rank(rows, 2) for rows in (right[1], right[-1], both)]
    full = [rank(rows, 101) for rows in (right[1], right[-1], both)]
    extra = squares(bits-5)
    assert binary == [length//64 + extra, length//16, length//16 + extra]
    assert pivots >= 5*length//32 - 2*((length//32 + 28)//29)
    assert pivots <= min(full[1:]) <= max(full[1:]) <= 5*length//32
    scores = {sign: decimate(first, row) for sign, row in right.items()}
    if bits == 6:
        product, shift = mixed_product(plus, minus)
        for sign, column in scores.items():
            for i in range(-minus//length, 3*minus//length + 1):
                j = shift + i*length + sign
                expected = int(product[j]) if 0 <= j < len(product) else 0
                assert column[i] == expected
    primes = 0
    for n, d, sign in sample:
        k = interval_count(n, plus if sign == 1 else minus)
        score = scores[sign][(n-sign)//length]
        prime = min(score, 30) in (5+2*k, 7+2*k)
        assert prime == bool(fmpz(n).is_prime()) == independent(m, n, d, sign)
        primes += prime
    print(bits, "pivots", pivots, "binary", binary, "mod 101", full,
          "labels", len(sample), "primes", primes)
    return len(sample), primes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    distances = [(j, h) for j in range(1, 29) for h in range(1, 161)
                 if (208*j-2)**2 < 2*(26*h)**2 < (208*j+2)**2]
    assert distances == [(3, 17)]
    assert all(squares(t) == len({x*x % (1 << t) for x in range(1 << t)})
               for t in range(1, 13))
    totals = [trial(bits) for bits in (6, 7, 8, 9, 10, 11)]
    print("Labels, primes", tuple(map(sum, zip(*totals))), "CPU seconds", process_time()-start)
