"""Level-five divisor-pair parity, with signed rows through modulus 105."""
from collections import Counter
from itertools import product
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_run_theta import odd_pairs
from grid_sphere_orbitsigns import remaining_labels
from grid_sphere_tracegroup import LAST, cells, pixels, seven_bit, solve, tiled, traces
from grid_sphere_traceodd import apply, power_x, recurrence
from grid_strip_holdout import small_primes

D = 332192839
M = (D-1)//2
R = 166096393


def numerator(x, y, t, sign):
    """Twice the integer child in the new ternary quadratic form."""
    return -3*sign*x-5*sign*y-2*t, sign*(x-y)-2*t, sign*(x-5*y)+2*t


def color(point, sign, p):
    inverse = pow(4, -1, p)
    return tuple(v*inverse % p for v in numerator(*point, sign))


def cell(t, m, p, width):
    z = t*pow(2, -m, p) % p
    if z % 5 not in (0, 1, 4):
        return 0
    return 1 << (z*width+t//4 % width)


def indices(word):
    while word:
        unit = word & -word
        yield unit.bit_length()-1
        word ^= unit


def fold(word, p, width):
    """Project 15 rows by 8 columns to their indicated divisors."""
    out = 0
    for i in indices(word):
        z, col = divmod(i, 8)
        out ^= 1 << ((z % p)*width+col % width)
    return out


def mixed_table():
    """Normalized color mod 15, coupled to original signed y,t mod 32."""
    roots = {x*x % 128: x for x in range(1, 64, 4)}
    low = {}
    for depth, y, t, sign in product(range(3), range(1, 32, 4), range(1, 32, 4), (-1, 1)):
        x = roots[((16 << (2*depth))-5*y*y-2*t*t) % 128]
        _, u, v = numerator(x, y, t, sign)
        low[depth, y, t, sign] = u//2 % 32, v//2 % 32
    points = {((12, 1, 1), 1, 1)}
    projections = []
    start = set()
    for m in range(67):
        if m == 18:
            start = points
        if m == 66:
            assert points == start
            break
        bits = 0
        next_points = set()
        for c, y, t in points:
            bits ^= 1 << (8*c[2]+t//4)
            for sign in (-1, 1):
                node = (color(c, sign, 15), *low[min(m, 2), y, t, sign])
                if node in next_points:
                    next_points.remove(node)
                else:
                    next_points.add(node)
        points = next_points
        projections.append(bits)

    def read(m):
        return projections[m if m < 18 else 18+(m-18) % 48]

    for m in range(8, 66):
        for p, width in ((5, 8), (15, 4)):
            assert fold(read(m), p, width) == fold(read(m+4), p, width)
    for m in range(16, 66):
        assert read(m) == read(m+8)
    return read


def odd_table():
    """Use the full vector recurrence to reach large depths in the 105 colors."""
    states = [(102, 1, 1)]
    table = {states[0]: 0}
    rows = []
    for point in states:
        word = 0
        for sign in (-1, 1):
            target = color(point, sign, 105)
            if target not in table:
                table[target] = len(states)
                states.append(target)
            word ^= 1 << table[target]
        rows.append(word)
    relation, vectors = recurrence(rows)
    assert len(states) == 10080 and relation.bit_length()-1 == 204
    labels = [1 << z for x, y, z in states]
    print("105 colors, state count, binary recurrence", len(states), hex(relation))

    def read(m):
        return apply(apply(power_x(m, relation), vectors), labels)

    return read


def small_checks(mixed, odd):
    points = {(-3, 1, 1)}
    total = 0
    for m in range(12):
        parity = Counter()
        nxt = set()
        for x, y, t in points:
            assert x*x+5*y*y+2*t*t == 16 << (2*m)
            assert x % 4 == y % 4 == t % 4 == 1
            parity[t] ^= 1
            for sign in (-1, 1):
                a, b, c = (u//2 for u in numerator(x, y, t, sign))
                assert (-3*a+5*b+2*c, -a-b-2*c, -a-5*b+2*c) == (
                    8*sign*x, 8*sign*y, 8*t)
                nxt.add((a, b, c))
        assert len(nxt) == 2*len(points)
        points = nxt
        w15 = w105 = 0
        for t, n in traces(2*m+3):
            hit = odd_pairs(n) and n % 5 in (2, 3)
            assert parity[t] == int(hit)
            if hit:
                w15 ^= cell(t, m, 15, 8)
                w105 ^= cell(t, m, 105, 1)
            total += 1
        assert mixed(m) == w15 and odd(m) == w105
    print("Direct form and table checks, labels", total)


def extras(t, e):
    m = (e-3)//2
    return (seven_bit(e, t) | (int(t % 3 == 2) << 24)
            | (cell(t, m, 5, 8) << 25) | (cell(t, m, 15, 4) << 65))


def edge_predictions():
    """Build the input tables from visible labels only. Withhold every edge mark."""
    visible = {e: list(traces(e, high=LAST)) for e in (13, 21, 29)}
    flags = pixels([n for seq in visible.values() for _, n in seq])
    assert len(flags) == 12263
    words = {}
    for e, seq in visible.items():
        main = extra = corrections = 0
        for t, n in seq:
            if not flags[n]:
                if not odd_pairs(n):
                    continue
                corrections += 1
            main ^= cells(t, 8 if e == 13 else 16)
            extra ^= extras(t, e)
        print("Source E, visible labels, composite marks", e, len(seq), corrections)
        words[e] = main, extra
    complete = tiled(words[13][0], 8, 16) ^ words[29][0]
    prediction = complete | ((words[21][1] ^ words[29][1]) << 64)
    print("Withheld mark equations", hex(prediction))
    unknown = list(traces(29, LAST+1))
    columns = [cells(t, 16) | (extras(t, 29) << 64) for t, n in unknown]
    for size in (88, 89, 129, 189):
        mask = (1 << size)-1
        rank, fixed = solve(unknown, [value & mask for value in columns], prediction & mask)
        print("Equation slots, rank, fixed marks", size, rank, len(fixed))
    assert rank == len(unknown) == len(fixed) == 91 and sum(fixed.values()) == 16
    # Determine primality only after predicting all marks, by checking squares on the ones.
    square_hits = {}
    for n, bit in fixed.items():
        if bit:
            for p in small_primes(isqrt(n//7)):
                if n % (p*p) == 0:
                    square_hits[n] = p
                    break
    answers = {n: bit and n not in square_hits for n, bit in fixed.items()}
    print("Withheld squares and predicted primes", square_hits, sum(answers.values()))
    assert sum(answers.values()) == 14
    assert all(odd_pairs(n) == bit for n, bit in fixed.items())
    assert all(fmpz(n).is_prime() == bit for n, bit in answers.items())


def powered_trace(t, d, k, mod):
    """Trace doubling with determinant 2^d, computed at the joint modulus."""
    x, y, q = 2, t, 1
    base = pow(2, d, mod)
    for bit in bin(k)[2:]:
        mid = (x*y-t*q) % mod
        if bit == "0":
            x, y, q = (x*x-2*q) % mod, mid, q*q % mod
        else:
            x, y, q = mid, (y*y-2*q*base) % mod, q*q*base % mod
    return x if x % 4 == 1 else -x


def exact(degree, primes, read, p, width):
    """Remove proper orders using squarefree divisors of the degree."""
    bits = 0
    for choices in product(*((1, prime) for prime in primes)):
        k = prod(choices)
        d = degree//k
        mod = p*4*width
        for index in indices(read((d-1)//2)):
            z, column = divmod(index, width)
            t = 1+4*column
            t += 4*width*((pow(2, (d-1)//2, p)*z-t)*pow(4*width, -1, p) % p)
            raised = powered_trace(t, d, k, mod)
            row = cell(raised, (degree-1)//2, p, width)
            assert row
            bits ^= row
    return bits


def check_exact(mixed, odd):
    prior = {7}
    for degree in (5, 11, 13, 17, 19, 25):
        exclude = prior if degree == 25 else {7}
        seen = set()
        words = [0, 0]
        for t, n in traces(degree+2):
            if n % 5 not in (2, 3) or not odd_pairs(n):
                continue
            core, = [int(p) for p, v in fmpz(n).factor() if v % 2]
            assert core not in seen
            seen.add(core)
            if core in exclude:
                continue
            words[0] ^= cell(t, (degree-1)//2, 15, 8)
            words[1] ^= cell(t, (degree-1)//2, 105, 1)
        if degree == 5:
            prior = seen
        factors = (5 if degree == 25 else degree,)
        assert exact(degree, factors, mixed, 15, 8) == words[0]
        assert exact(degree, factors, odd, 105, 1) == words[1]


def large(mixed, odd):
    factors = (11, 2389, 12641)
    assert D == prod(factors)
    fine = exact(D, factors, mixed, 15, 8)
    wide = exact(D, factors, odd, 105, 1)
    print("15 rows, raw and exact", hex(mixed(M)), hex(fine))
    print("105 rows, raw and exact", hex(odd(M)), hex(wide))
    hist = np.zeros(105, np.int64)
    for residue, labels in remaining_labels():
        for chunk in np.array_split(labels, 8):
            hist += np.bincount(chunk % 105, minlength=105)
    signatures = Counter()
    by15 = Counter()
    by105 = Counter()
    for j, count in enumerate(hist):
        if not count:
            continue
        z = ((1+pow(2, R, 105)*j)*pow(2, -M, 105)) % 105
        assert z % 3 and z % 7 not in (1, 6)
        by15[z % 15] += int(count)
        by105[z] += int(count)
        seven = z % 7
        mask = 1 | (int(z % 3 == 2) << 1)
        if seven in (0, 2, 5):
            mask |= 1 << (2+(0, 2, 5).index(seven))
        if z % 5 in (0, 1, 4):
            mask |= 1 << (5+z)
        signatures[mask] += int(count)
    fine_rows = [z for z in sorted(by15) if (fine >> (8*z)) & 1]
    wide_rows = [z for z in sorted(by105) if (wide >> z) & 1]
    print("Exact-order eligible odd rows mod 15, column zero", fine_rows,
          sum(by15[z] for z in fine_rows))
    print("Exact-order eligible odd rows mod 105", wide_rows, sum(by105[z] for z in wide_rows))
    rank, _ = solve([(0, j) for j in signatures], list(signatures), 0)
    print("Groups, rank, smallest, largest, total", len(signatures), rank,
          min(signatures.values()), max(signatures.values()), sum(signatures.values()))
    assert (len(signatures), rank, sum(signatures.values())) == (38, 35, 12266645)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    mixed = mixed_table()
    odd = odd_table()
    small_checks(mixed, odd)
    edge_predictions()
    check_exact(mixed, odd)
    large(mixed, odd)
    print("Python CPU seconds excluding Node", round(process_time()-start, 3))
