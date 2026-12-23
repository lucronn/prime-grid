"""Ranks of low-degree sign filters that descend to actual labels."""

from math import comb, gcd, prod

from quadratic_line_radius_strip_singular_grid_order import trace
from quadratic_line_radius_strip_singular_grid_tree import coefficients, paths
from structure import primes_through


def rank(rows, ceiling):
    pivots = {}
    for value in rows:
        while value:
            top = value.bit_length()-1
            if top not in pivots:
                pivots[top] = value
                if len(pivots) == ceiling:
                    return ceiling
                break
            value ^= pivots[top]
    return len(pivots)


def monomials(k):
    """Pack degree-ordered monomial evaluations on each path into one integer."""
    offsets = [sum(comb(k, j) for j in range(d+1)) for d in range(4)]
    table = [1]
    for i in range(k):
        # Monomials that include the new highest index are obtained from
        # previously evaluated monomials of degree one less.
        blocks = [(0, 1, 1+i), (1, i, offsets[1]+comb(i, 2)),
                  (offsets[1], comb(i, 2), offsets[2]+comb(i, 3))]
        extra = []
        for value in table:
            added = 0
            for start, width, where in blocks:
                added |= ((value >> start) & ((1 << width)-1)) << where
            extra.append(value | added)
        table.extend(extra)
    assert table[-1] == (1 << offsets[-1])-1
    return table, offsets


def experiment(k):
    center = 8*4**k
    values, widths = monomials(k)
    ws = [abs(w) for w, _, _ in paths(k)]
    triangular = [(w*w-1)//8 for w in ws]
    moments = [0]*len(ws)
    for j in range(4):
        coeff = coefficients(int(t & j == j) for t in triangular)
        assert all((index.bit_count() <= j or not c % 2)
                   and (index.bit_count() != j or c % 2) for index, c in enumerate(coeff))
        for i, t in enumerate(triangular):
            moments[i] |= int(t & j == j) << j
    for wheel in (1, prod(primes_through(31))):
        first = {}
        hit = set()
        inputs = []
        differences = []
        partial = []
        observed = []
        for i, w in enumerate(ws):
            if gcd(center-w*w, wheel) > 1:
                continue
            inputs.append(values[i])
            observed.append(moments[i])
            if w in first:
                delta = values[i] ^ first[w]
                differences.append(delta)
                if w not in hit:
                    partial.append(delta)
                    hit.add(w)
            else:
                first[w] = values[i]
        results = []
        for d in range(1, 4):
            width = widths[d]
            mask = (1 << width)-1
            lower = rank((m & ((1 << (d+1))-1) for m in observed), d+1)
            assert lower == d+1
            total = rank((v & mask for v in inputs), width)
            # Every checked moment is in the kernel, so this rank has an exact cap.
            difference = rank((v & mask for v in differences), total-lower)
            limited = rank((v & mask for v in partial), total-lower)
            assert total-lower >= difference >= limited
            results.append((total, total-difference, total-limited))
        print(k, 31 if wheel > 1 else 0, len(inputs), len(first), len(partial), results)


def signed_filter():
    checks = wrong = comparisons = pool_checks = 0
    for k in range(1, 17):
        h = (k+1)//2
        base = (-1)**(k-1)
        odd_positions = sum(1 << i for i in range(0, k, 2))
        signs = {}
        ranks = [set(), set()]
        series = 0
        parity = set()
        for word, (w, _, _) in enumerate(paths(k)):
            bit = (word & odd_positions).bit_count() % 2
            expected = 2*(-1)**((k-1)//2+bit)
            assert w % 4 == base % 4 and w % 3 == expected % 3
            assert signs.setdefault(abs(w), bit) == bit
            checks += 1
            wrong += bit != ((word & (odd_positions >> 1)).bit_count() % 2)
            t = (w*w-1)//8
            if bit:
                series ^= sum(1 << j for j in range(k+1) if t & j == j)
                if k >= 3 and (k+1) & k == 0:
                    parity ^= {t % (k+1)}
            if 9 <= k <= 15:
                # Degree order: 1, T, J, binom(T,2), JT, binom(T,3), J binom(T,2).
                monomial = 1
                for d in range(1, 4):
                    monomial |= int(t & d == d) << (2*d-1)
                    monomial |= (bit*int(t & (d-1) == d-1)) << (2*d)
                ranks[0].add(monomial)
                if gcd(8*4**k-w*w, 7*17*23*31) == 1:
                    ranks[1].add(monomial)
        assert series == ((h % 2) << (k-1)) | (((k*(h+1)) % 2) << k)
        if k >= 3 and (k+1) & k == 0:
            assert parity == set(range(k+1))
            comparisons += len(parity)
        if 9 <= k <= 15:
            for pool in ranks:
                for d in (1, 2, 3):
                    width = 2*d+1
                    assert rank((v % (1 << width) for v in pool), width) == width
                    pool_checks += 1
    print('Sign checks, wrong masks, odd boundary cells, observed ranks',
          checks, wrong, comparisons, pool_checks)


def character(w):
    return 1 if w % 12 in (1, 11) else -1


def companion_signs():
    checks = 0
    for d in range(3, 24, 2):
        for r in range(1, 32, 2):
            factor = (-1)**(r//4)
            for w in (1, 5, 7, 11):
                assert character(trace(w, d, r, 12)) == character(w)*factor
                checks += 1
    print('Signed trace transports', checks)
    for q in (11_260_861, 11_260_877, 11_260_889):
        target = (-1)**(q//4)
        cells = []
        for d in (59, 61):
            match = target*(-1)**(d//4)
            cells.append(match)
            assert character(trace(1, d, q, 12)) == target
        print('q and paired physical signs', q, cells)


def ninths():
    checked = tests = 0
    for k in range(4, 21):
        length = k//2
        for last in (1, -1):
            observed = []
            for word in range(1 << length):
                A, b, c = 1, 3, 1
                signs = []
                for j in range(length):
                    signs.extend((1, 1-2*((word >> j) & 1)))
                if k % 2:
                    signs.append(1)
                signs[-1 if k % 2 else -2] = last
                for sign in signs[:-1]:
                    A, b, c = b, (3*c+2*sign*A) % 9, (c-2*sign*A) % 9
                w = (b+2*signs[-1]*A) % 9
                observed.append(w)
                suffixes = sum((word >> j).bit_count() % 2 for j in range(length))
                assert (w-observed[0]-3*(-1)**length*suffixes) % 9 == 0
                checked += 1
            for residue in set(observed):
                coeffs = coefficients(int(w == residue) for w in observed)
                degree = max(i.bit_count() for i, t in enumerate(coeffs) if t % 2)
                assert length-1 <= degree <= length
                tests += 1
    print('Mod-nine restricted words and indicator degrees', checked, tests)


if __name__ == '__main__':
    for size in range(9, 16):
        experiment(size)
    signed_filter()
    companion_signs()
    ninths()
