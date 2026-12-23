"""Interleave Pell signs, check their negacyclic norm and test short observations."""
from math import lcm, prod
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz, fmpz_poly

from grid_census import extended_labels, range_data, read, verified_tests
from grid_census_pole import mersenne
from grid_census_stream import (
    ANCHOR, KNOWN, basis, build, columns, folded, odd_parts, pack, solve, xor_columns,
)


def trace_row(p, length):
    q = mersenne(p)
    t = fmpz(1) << ((p+1)//2)
    a, b = fmpz(2), t
    row = []
    for _ in range(length):
        row.append(int(a.jacobi(q)))
        a, b = b, (t*b+a) % q
    return row


def norm(row):
    s = fmpz_poly(row)
    conjugate = fmpz_poly([x if i % 2 == 0 else -x for i, x in enumerate(row)])
    product = s*conjugate
    return product.truncate(len(row))-product.right_shift(len(row))


def dyadic_words(p, row):
    """Vary the norm-minus-one trace, sampling one index at each binary scale."""
    n = 1 << p
    table = np.asarray(row+[-s for s in row], dtype=np.int8)
    # Conjugate exponents t and n-t have the same trace. Exactly one is 1 mod 4.
    rotations = np.arange(1, 2*n, 4, dtype=np.int64)
    for multipliers in (range(1, 2), range(1, 2*p, 2)):
        words = np.zeros(len(rotations), dtype=np.int32)
        for j in range(p-1):
            offset = multipliers[j % len(multipliers)] << j
            observed = table[rotations*offset % (2*n)]
            assert not np.any(observed == 0)
            words = 2*words+(observed < 0)
        assert np.all(np.bincount(words, minlength=n//2) == 1)
    print("p, complete sign words in each of two ladders", p, len(rotations))


def complete(prefix):
    """Extend any first quarter to a reflected mod-eight solution."""
    k = len(prefix)
    h = 2*k
    assert k >= 2 and k & (k-1) == 0 and all(x in (-1, 1) for x in prefix)
    row = [1]+prefix+[0]*(4*k-k-1)
    for r in range(k-1, 0, -1):
        row[h-r] = (-1)**r * row[r] * row[h-2*r]
    for r in range(1, h):
        row[2*h-r] = (-1)**(r+1)*row[r]
    return row


def exact_checks():
    for p in range(3, 20, 2):
        q = mersenne(p)
        row = trace_row(p, 1 << p)
        product = norm(row)
        exact = product == fmpz_poly([int(q)])
        modular = all(c % q == 0 for c in product.coeffs())
        assert exact == modular == bool(q.is_prime())
        print("p, zero entries, exact norm, modular norm", p, row.count(0), exact, modular)
        k = 1 << (p-2)
        if exact:
            dyadic_words(p, row)
            assert row == complete(row[1:k+1])
            if p <= 13:
                for d in range(1, 2*k+1, max(1, k//16)):
                    shifted = row[d:]+[-x for x in row[:d]]
                    assert sum(x*y for x, y in zip(row, shifted)) == 0
        elif 0 not in row[1:k+1]:
            other = norm(complete(row[1:k+1]))
            assert other != fmpz_poly([int(q)])
            assert all(c % 8 == 0 for c in (other-int(q)).coeffs())
    for k in (2, 4, 8):
        solutions = 0
        for mask in range(1 << (2*k-1)):
            first = [1-2*((mask >> i) & 1) for i in range(2*k-1)]
            row = [1]+first+[0]+[(-1)**(j+1)*first[j-1] for j in range(2*k-1, 0, -1)]
            if all(c % 8 == 0 for c in (norm(row)-(4*k-1)).coeffs()):
                solutions += 1
                assert row == complete(first[:k])
        assert solutions == 1 << k
        print("N, reflected solutions modulo 8", 4*k, solutions)


def patterns(p, indices):
    """All possible trace choices for a prime. Count the requested sign words."""
    q = (1 << p)-1
    assert fmpz(q).is_prime() and len(set(indices)) == len(indices)
    chi = [-1]*q
    for x in range(1, (q+1)//2):
        chi[x*x % q] = 1
    chi[0] = 0
    hist = [0]*(1 << len(indices))
    for x in range(q):
        if chi[(x*x+4) % q] != -1:
            continue
        a, b = 2, x
        word = 0
        for n in range(1, max(indices)+1):
            if n in indices:
                assert chi[b] != 0
                word = 2*word+int(chi[b] == -1)
            a, b = b, (x*b+a) % q
        hist[word] += 1
    assert sum(hist) == (q+1)//2
    print("p, indices, distinct words, minimum and maximum counts",
          p, indices, len(hist)-hist.count(0), min(hist), max(hist))
    if (1 << (len(indices)+1))*(2+sum(indices))*(1+(1 << ((p+1)//2))) < q:
        assert min(hist) > 0


def short_roots(p, h):
    """Enumerate B(Y)^2=Y mod Y^m+1 via explicit traces, over a small prime."""
    q = (1 << p)-1
    d = 1 << h
    m = d//2
    assert fmpz(q).is_prime() and 2 <= h < p and m <= 32
    # zeta = (2+sqrt(3))^((q+1)/(2*d)) has exact order 2*d.
    t = 4
    for _ in range(p-h-1):
        t = (t*t-2) % q
    traces = [2, t]
    for _ in range(2, 2*d):
        traces.append((t*traces[-1]-traces[-2]) % q)
    assert traces[d] == q-2
    matrix = np.array([[traces[(2*j+1)*(1-2*i) % (2*d)]
                        for i in range(m)] for j in range(m//2)], dtype=np.int64)
    matrix = matrix*pow(m, -1, q) % q
    best = m+1
    for first in range(0, 1 << (m//2), 1024):
        ids = np.arange(first, min(first+1024, 1 << (m//2)))
        signs = 1-2*((ids[:, None] >> np.arange(m//2)) & 1)
        coefficients = signs @ matrix % q
        sizes = np.count_nonzero(coefficients, axis=1)
        if sizes.min() < best:
            best = int(sizes.min())
            witness = coefficients[sizes.argmin()].tolist()
    y = fmpz_poly([0, 1])
    root = fmpz_poly(witness)
    remainder = (root*root-y) % (y**m+1)
    assert all(x % q == 0 for x in remainder.coeffs())
    assert q**(m-best)*2**(m-1) <= m**(m//2)
    print("p, degree D, roots, minimum B support", p, d, 1 << (m//2), best)


def interleave(size):
    even = list(odd_parts(size))
    a, b = 1, 5
    odd = []
    for _ in range(size):
        odd.append(a)
        a, b = b, 4*b-a
    return [x for pair in zip(odd, even) for x in pair]


def archive_signs(sweep, parts):
    # A complete check for zeros at the extra odd positions.
    odd = parts[:128:2]
    primes = set()
    for value in odd:
        factors = fmpz(value).factor()
        assert prod(int(q)**e for q, e in factors) == value
        primes.update(int(q) for q, _ in factors)
    assert all(fmpz(q).is_prime() for q in primes)
    for q in primes:
        e = q-1
        for k in range(2, 2268):
            while e % k == 0:
                e //= k
        assert e < 100000 or pow(2, e, q) != 1
    print("Odd times, distinct primes, modulus bits", len(odd), len(primes), lcm(*odd).bit_length())
    for p in (7, 9, 11, 13, 17, 19):
        row = trace_row(p, 129)
        assert row[1:] == [int(fmpz(d).jacobi(mersenne(p))) for d in parts[:128]]
    labels, bits, extra, _ = range_data()
    labels, _ = extended_labels(labels, bits, extra)
    assert len(labels) == 2_329_806
    signs, value = folded(sweep, labels, odd)
    assert 0 not in signs
    # Compare archive products independently at three positions, one residue at a time.
    for i in (2, 23, 62):
        assert sweep(labels, odd[i])[1] == value % odd[i]
    old = 0xD4A5D100B9E50D70
    assert pack(signs) == 0x3625AA37F6091268
    target = pack([s for i, a in enumerate(signs) for s in (a, 1-2*((old >> i) & 1))])
    print("New odd bits, interleaved archive prefix", hex(pack(signs)), hex(target))
    return target


def twins(sweep, parts, target):
    records = verified_tests(read("all-prp.csv.gz"))
    negative = sorted(p for (p, kind), word in records.items()
                      if kind == 1 and int(word, 16) > 1 and p < 4*ANCHOR and fmpz(p).is_prime())
    assert pow(2, ANCHOR, 2*ANCHOR+1) == 1
    words = columns(sweep, sorted([ANCHOR, KNOWN]+negative), parts)
    # Express the known winner in terms of an odd number of negative controls.
    n = len(parts)
    pool = negative[:n+16]
    rows = basis([(words[p] << 1) | 1 for p in pool])
    support, error = solve(rows, (words[KNOWN] << 1) | 1)
    assert not error
    selected = [p for j, p in enumerate(pool) if support >> j & 1]
    # Make the two batches equally large, then realize the measured archive prefix.
    left, right = [KNOWN]+selected[1::2], selected[::2]
    shared = [ANCHOR, negative[-1]]
    rest = negative[len(pool):-1]
    pairs = list(zip(rest[:2*(n+16):2], rest[1:2*(n+16):2]))
    if (len(shared)+len(pairs)+len(left)) % 2:
        shared.append(rest[-1])
    switches = basis([words[a]^words[b] for a, b in pairs])
    missing = [i+1 for i in range(n) if 1 << i not in switches]
    assert missing == [1, 2, 6]
    print("Positions, switch rank, missing pivots", n, len(switches), missing)
    desired = xor_columns(words, shared+left+[a for a, _ in pairs]) ^ target
    # Only the first 128 coordinates were read from the archive.
    change, error = solve(switches, desired)
    assert error == 0
    shared.extend(pair[(change >> i) & 1] for i, pair in enumerate(pairs))
    check = []
    for unique in (left, right):
        group = sorted(shared+unique)
        assert len(group) == len(set(group)) and [group[0], group[-1]] == [ANCHOR, negative[-1]]
        assert len(group) % 2 == 0
        replay = [sweep(group, d)[0] for d in parts]
        assert 0 not in replay
        value = pack(replay)
        assert value == xor_columns(words, group)
        assert value % (1 << 128) == target
        check.append((len(group), value))
    assert check[0] == check[1]
    assert check[0] == (334, target)
    print("Equal group size, matched bits, whole word", check[0][0], n, hex(check[0][1]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    exact_checks()
    patterns(13, [1, 2, 3, 4, 5, 6, 7, 8])
    patterns(17, [1, 2, 4, 8, 16, 32, 64, 128])
    patterns(19, [1, 2, 3, 4])
    for p in (3, 5, 7, 13, 17, 19):
        for h in range(2, min(p, 7)):
            short_roots(p, h)
    parts = interleave(128)
    with TemporaryDirectory() as directory:
        sweep = build(directory)
        target = archive_signs(sweep, parts)
        twins(sweep, parts, target)
    print("CPU seconds", process_time()-start)
