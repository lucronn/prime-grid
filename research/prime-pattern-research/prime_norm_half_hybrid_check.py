"""Protocol, 2026-12-19. Test the shared hybrid lift on three complete low graphs.

Use (dyadic bits, split factors, box exponent) = (4,7,10), (3,13,10)
and (2,7*13,13), signed lengths 2^(k-2), 2^(k-3) and widths 4,2,2.
For every divisor h of the odd part take delta=6h. Use three starts
with the same low norm, one modulo each split prime on the original label.
Predict the kernel is shared across starts and under a local antipodal
flip exactly at primes dividing delta. Check every affine triple and
exact contact against direct signed coordinates, plus positive counts.
Require nonintegral lift widths, actual nonunit derivative columns,
distinct opposite signs, real hits, and losses on deleting the affine
offset or keeping only one sign in fused classes. Reject any mismatch.
All tables below are tiny reference checks. Only the current sign orbit
and one reduced basis need be live in a streamed calculation.
"""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, prod

from flint import fmpz_mat

from prime_norm_half_batch import positive_count, read_row, reduce_matrix, reduced_basis
from prime_norm_half_jump import address, first, second


def signed_table(size, side, start):
    """Independent signed scan. Bucket the entire second axis by low norm."""
    ys = defaultdict(list)
    for s in range(-side//4, side//4):
        ys[second(s) % size].append(s)
    table = defaultdict(set)
    for r in range(-side//2, side//2):
        for s in ys[(start-first(r)) % size]:
            norm = first(r)+second(s)
            table[r % size, s % size, norm % (4*size**2)].add((r, s))
    return table


def combine(value, target, size, prime):
    return value+size*((target-value)*pow(size, -1, prime) % prime)


def low_graph(p, primes, start):
    """Split labels are one, so (2X+wY)(2X-wY)=1 for w^2=-3."""
    graph = {}
    size = 2**p
    for x in range(size):
        graph[x,] = x, address(start, x, p)
    for prime in primes:
        root = next(i for i in range(prime) if (i*i+3) % prime == 0)
        expanded = {}
        for z in range(1, prime):
            inverse = pow(z, -1, prime)
            x = (z+inverse-4)*pow(16, -1, prime) % prime
            y = (z-inverse-6*root)*pow(32*root, -1, prime) % prime
            for key, (r, s) in graph.items():
                expanded[key+(z,)] = combine(r, x, size, prime), combine(s, y, size, prime)
        graph = expanded
        size *= prime
    direct = {(x, y) for x, y in product(range(size), repeat=2)
              if (first(x)+second(y)-start) % size == 0}
    assert len(graph) == len(direct) == 2**p*prod(q-1 for q in primes)
    assert set(graph.values()) == direct
    return graph


def affine(alpha, beta, target, modulus):
    """A canonical integer solution of alpha*u+beta*v=target modulo modulus."""
    g = gcd(beta, modulus)
    u = target*pow(alpha, -1, g) % g
    rem = (target-alpha*u)//g
    v = rem*pow(beta//g, -1, modulus//g) % (modulus//g)
    assert (alpha*u+beta*v-target) % modulus == 0
    return u, v


def kernel(alpha, beta, delta, modulus):
    """Allow the slot column to shift both spatial coordinates."""
    g = gcd(beta, modulus)
    u, v = affine(alpha, beta, delta, modulus)
    jump = -alpha*pow(beta//g, -1, modulus//g) % (modulus//g)
    rows = (g, jump, 0), (0, modulus//g, 0), (u, v, 1)
    assert all((alpha*a+beta*b-delta*c) % modulus == 0 for a, b, c in rows)
    return rows


def orbit_keys(key, primes, delta):
    options = [(key[0],)]
    for z, prime in zip(key[1:], primes):
        if delta % prime:
            options.append((z,))
        elif z > prime-z:
            return
        else:
            options.append((z, prime-z))
    yield from product(*options)


def interval(base, length, size):
    lo = -((length//2+base)//size)
    hi = (length//2-1-base)//size
    assert -length//2 <= base+size*lo < -length//2+size
    assert length//2-size <= base+size*hi < length//2
    return lo, hi-lo+1


def check_class(point, starts, stride, size, side, scales, basis, table, counts, dropped, stats):
    x, y = point
    alpha, beta, modulus = 4*x+1+2*size, 48*y+9, 4*size
    left, width = interval(x, side, size)
    bottom, height = interval(y, side//2, size)
    assert width in (side//size, side//size+1)
    assert height in (side//(2*size), side//(2*size)+1)
    stats["rounded up u"] += width > side//size
    stats["rounded up v"] += height > side//(2*size)
    for row, (start, length) in enumerate(zip(starts, (4, 2, 2))):
        rhs, rem = divmod(start-first(x)-second(y), size)
        assert not rem
        u, v = affine(alpha, beta, rhs, modulus)
        # Move the particular solution into the signed base and translate both clips.
        data = size, x+size*u, y+size*v, start, stride, 0
        widths = width, height, length
        raw, hits = read_row(data, basis, scales, (left-u, bottom-v, 0), widths, stats)
        truth = {(r, s, i) for i in range(length)
                 for r, s in table.get((x, y, (start+i*stride) % (size*modulus)), ())}
        assert raw == truth
        assert hits == {(r, s, i) for r, s, i in truth if first(r)+second(s) == start+stride*i}
        counts.update((row, i) for r, s, i in hits)
        stats["affine"] += len(raw)
        stats["exact"] += len(hits)
        stats["lost sign"] += len(hits) if dropped else 0
        stats["nonunit beta hits"] += len(hits) if gcd(beta, modulus) > 1 else 0
        if hits and (u or v):
            wrong = size, x, y, start, stride, 0
            _, bad = read_row(wrong, basis, scales, (left, bottom, 0), widths, Counter())
            assert not bad
            stats["lost intercept"] += len(hits)


def panel(p, primes, k):
    stats = Counter()
    size, side = 2**p*prod(primes), 2**(k-2)
    modulus = 4*size
    scales = size, 2*size, side//4
    assert side % size and (side//2) % size
    assert 4*size**3 >= 16*side*(side//2)*4
    start = next(i for i in range(0, 3*size, 3)
                 if (i+1) % (2**p) == 0 and (32*i+30) % prod(primes) == 0)
    starts = (start+3*size, start, start+6*size)
    graph = low_graph(p, primes, start)
    table = signed_table(size, side, start)
    stats["low points"] = len(graph)
    for choose in product((False, True), repeat=len(primes)):
        delta = 6*prod(q for q, selected in zip(primes, choose) if selected)
        stride = size*delta
        counts = Counter()
        kernels = {}
        for key, (x, y) in graph.items():
            alpha, beta = 4*x+1+2*size, 48*y+9
            rows = kernel(alpha, beta, delta, modulus)
            kernels[key] = rows
            stats["nonunit beta"] += gcd(beta, modulus) > 1
            stats["both nonunits"] += gcd(alpha, modulus) > 1 and gcd(beta, modulus) > 1
            stats["slot shifts both"] += rows[2][0] != 0 and rows[2][1] != 0
        seen = set()
        for key, rows in kernels.items():
            for j, q in enumerate(primes, 1):
                opposite = key[:j]+(q-key[j],)+key[j+1:]
                same = rows == kernels[opposite]
                assert same == (delta % q == 0)
                stats["same sign kernel" if same else "distinct sign kernel"] += 1
            orbit = list(orbit_keys(key, primes, delta))
            if not orbit:
                continue
            assert rows not in seen
            seen.add(rows)
            scaled = fmpz_mat([[v*s for v, s in zip(row, scales)] for row in rows])
            basis = reduce_matrix(scaled, modulus, scales)
            if rows[0][0] == 1 and not stats["unit replay"]:
                assert basis == reduced_basis((rows[0][1], rows[2][1]), modulus, scales)
                stats["unit replay"] += 1
            for other in orbit:
                assert kernels[other] == rows
                check_class(graph[other], starts, stride, size, side, scales, basis,
                            table, counts, other != key, stats)
        assert len(seen)*2**sum(choose) == len(graph)
        stats["reductions"] += len(seen)
        stats["unfused"] += len(graph)
        for row, (origin, length) in enumerate(zip(starts, (4, 2, 2))):
            for i in range(length):
                label = 31+32*(origin+i*stride)
                assert label < 2**(2*k) and label % 96 == 31
                assert positive_count(label) == counts[row, i]
                stats["positive checks"] += 1
        stats["panels"] += 1
    assert stats["same sign kernel"] and stats["distinct sign kernel"]
    assert stats["nonunit beta"] and stats["slot shifts both"]
    assert stats["lost intercept"] and stats["lost sign"]
    assert stats["row projections"] == 3*stats["unfused"]
    assert 0 < stats["rounded up u"] < stats["unfused"]
    assert 0 < stats["rounded up v"] < stats["unfused"]
    if len(primes) == 2:
        assert stats["both nonunits"] and stats["nonunit beta hits"]
    print(size, dict(stats))
    return stats


if __name__ == "__main__":
    totals = Counter()
    for args in ((4, (7,), 10), (3, (13,), 10), (2, (7, 13), 13)):
        totals.update(panel(*args))
    print("total", dict(totals))
