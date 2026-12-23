"""Inspect the complete binary slope mask space and the actual clipped target."""

from collections import Counter
from functools import cache, reduce
from math import isqrt
from operator import xor

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import indices, positive_pairs, rectangle, trim
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import LAST, basis_rows, canonical, direct, evaluate, prime, solve


def spread(k):
    return sum(1 << (2*i) for i in indices(k))


def transform(values):
    # Row k is the XOR of entries whose index contains all bits of k.
    result = list(values)
    step = 1
    while step < len(values):
        for i in range(len(values)):
            if not i & step:
                result[i] ^= result[i+step]
        step *= 2
    return result


def slope(j, p):
    return canonical(1+4*j, p)


def label(r, z, p):
    value = r*pow(z, -1, p) % p
    if value % 4 != 1:
        value = p-value
    return (value-1)//4


def charts(p):
    n = p//4
    yield "linear", [slope(j, p) for j in range(n)]
    yield "five", [canonical(pow(5, j, p), p) for j in range(n)]
    for name, a, b in (("intrinsic", 1, -20), ("half", -5, 2)):
        r = z = 1
        labels = []
        for _ in range(n):
            labels.append(canonical(r*pow(z, -1, p), p))
            r, z = (a*r-6*b*z) % p, (b*r+a*z) % p
        yield name, labels


def echelon(rows, ascending=False):
    pivots = {}
    for row in rows:
        for key, prev in sorted(pivots.items(), reverse=not ascending):
            if row & (1 << key):
                row ^= prev
        if not row:
            continue
        pivot = (row & -row).bit_length()-1 if ascending else row.bit_length()-1
        for i, prev in pivots.items():
            if prev & (1 << pivot):
                pivots[i] ^= row
        pivots[pivot] = row
    return pivots


def all_masks(rows):
    n = len(rows)
    minima = [n]*n
    value = highest = mask = 0
    for step in range(1, 1 << n):
        bit = step & -step
        j = bit.bit_length()-1
        mask ^= bit
        value ^= rows[j]
        # Delta at j has all supersets of j in its binomial expansion.
        highest ^= sum(1 << k for k in range(n) if k & j == j)
        k = highest.bit_length()-1
        assert value.bit_length()-1 == spread(k)
        minima[k] = min(minima[k], mask.bit_count())
    assert minima == [n >> k.bit_count() for k in range(n)]
    return (1 << n)-1


def check_spaces(basis):
    previous = {}
    stats = Counter()
    tables = {}
    for p in (4, 8, 16, 32, 64, 128, 256):
        n = p//4
        degree = (n*n-1)//3
        pairs = direct(p)
        polys = {a: solve(v, degree, basis) for a, v in pairs.items()}
        tables[p] = polys
        linear = [polys[slope(i, p)] for i in range(n)]
        expected = [spread(i) for i in range(n)]
        for name, labels in charts(p):
            assert len(set(labels)) == n
            rows = transform([polys[a] for a in labels])
            degrees = [v.bit_length()-1 for v in rows]
            if name == "half":
                stats["incompatible"] += sum(a != b for a, b in zip(degrees, expected))
            else:
                assert degrees == expected
                stats["moments"] += len(rows)
        if p <= 64:
            stats["exhaustive"] += all_masks(linear)
        reduced = echelon(linear)
        assert sorted(reduced) == expected
        pure = [i for i in sorted(reduced) if reduced[i].bit_count() == 1]
        assert pure == list(range(min(2, n)))
        low = echelon(linear, True)
        if p > 4:
            half = p//2
            cutoff = n*n//4
            for c, v in polys.items():
                parent = canonical(c*pow(1+half//2, -1, half), half)
                assert v >> cutoff == previous[parent]
                assert polys[half-c] ^ v == previous[canonical(c, half)]
                stats["upper"] += 1
            residual = [v & ((1 << cutoff)-1) for v in linear]
            pivots = echelon(residual)
            assert len(pivots) == n-1 and residual[label(3, 1, p)] == 0
            assert sum(i < cutoff for i in low) == n-1
            print("P", p, "low max", max(low), "low rank", len(pivots),
                  "low block leading", sorted(pivots))
            print("Moment residual degrees", [v.bit_length()-1 for v in transform(residual)])
        previous = polys
    print("Spaces", dict(stats))
    return tables


def clips(d):
    size = 12*d
    for h in range(1, size, 2):
        if h % 8 not in (1, 7):
            continue
        lo, hi = rectangle(2*h//size, 1, 1)
        stride = (hi-lo)*size//8
        for edge in (lo, -hi):
            first = edge*size//4
            for t in range(first+1, first+stride, 4):
                n = h*h-2*t*t
                if n % (2*d) != d-1 or n % 3 != 1:
                    continue
                block = (t, t+stride)
                keep = trim(block, h, size)
                if all(h*h-2*s*s <= 7+24*LAST for s in keep):
                    yield h, block, keep


@cache
def unary_mask(p, shift):
    n = p//4
    # Odd z classes up to sign map bijectively to (z^2-1)/8.
    mask = 0
    residues = set()
    for i in range(n):
        c = 1+4*i
        z2 = (p-1)*pow(c*c+6, -1, 2*p) % (2*p)
        assert z2 % 8 == 1
        u = (z2-1)//8
        residues.add(u)
        if (u+shift) & (n//2):
            mask |= 1 << i
    assert len(residues) == n
    lower = (1 << (n//2))-1
    assert (mask & lower) ^ (mask >> (n//2)) == lower
    return mask


def check_clips(tables, basis):
    for p in (8, 16, 32, 64):
        stats = Counter()
        n = p//4
        cutoff = n*n//4
        high_shift = 24*cutoff
        @cache
        def read(mask):
            poly = reduce(xor, (tables[p][slope(i, p)] for i in indices(mask)), 0)
            assert poly >> cutoff == 1
            high = basis[cutoff]
            low = evaluate(poly ^ (1 << cutoff), basis)
            return high ^ low, high, low

        for h, block, keep in clips(p):
            stats["rows"] += 1
            stats["empty"] += not keep
            totals = [0, 0]
            measured = [0, 0]
            for pos, t in enumerate(block):
                if t not in keep:
                    continue
                value = h*h-2*t*t
                j = (value-7)//24
                shift = (t-1)//4 % n
                mask = unary_mask(p, shift)
                series, high, low = read(mask)
                pairs = positive_pairs(value, 1, 6)
                selected = 0
                for r, z in pairs:
                    choice = bool(((z*z-1)//8+shift) & (n//2))
                    assert choice == (mask >> label(r, z, p)) & 1
                    selected += choice
                totals[pos] = selected % 2
                measured[pos] = (series >> j) & 1
                shifted = sum(len(positive_pairs(value-high_shift*s*s, 1, 6))
                              for s in range(1, isqrt(value//high_shift)+1, 2))
                assert shifted % 2 == (high >> j) & 1
                stats["dropped low"] += (low >> j) & 1
                stats["dropped high"] += shifted % 2
                stats["wrong top"] += len(pairs) % 2
                stats["positions"] += 1
                stats["pairs"] += len(pairs)
                if prime(value):
                    assert len(pairs) == 1
                    stats["primes"] += 1
                    stats["missed"] += 1-selected
                else:
                    stats["false mask"] += selected % 2
                    stats["false ordinary"] += len(pairs) % 2
            for subset in ((0,), (1,), (0, 1)):
                assert sum(totals[i] for i in subset) % 2 == sum(measured[i] for i in subset) % 2
                stats["queries"] += 1
        print("Grid", p, dict(stats), "distinct nonempty masks", read.cache_info().currsize)


if __name__ == "__main__":
    basis = basis_rows((256**2-16)//48)
    check_clips(check_spaces(basis), basis)
