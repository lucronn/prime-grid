"""Canonical trace-one products, class numbers and induced matching controls."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd

from dyadic import N_BITS, prove
from dyadic_check import replay
from eta_forms import reduced_forms
from quaternion import eisenstein
from reciprocal import checksum, decode_circle
from smooth import row_rank
from structure import primes_through
from theta_decode import Field


def eisenstein_product(a, b, c, d):
    return a*c - b*d, a*d + b*c + b*d


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    p, q = eisenstein_product(a, b, e, f)
    r, s = eisenstein_product(c, d, g+h, -h)
    u, v = eisenstein_product(a, b, g, h)
    w, z = eisenstein_product(c, d, e+f, -f)
    return p-r, q-s, u+w, v+z


def elements(norm, cells):
    for size in range(norm + 1):
        for left, right in product(cells[size], cells[norm-size]):
            yield left + right


def representatives(norm, cells):
    units = list(elements(1, cells))
    assert len(units) == 12
    seen = set()
    for x in elements(norm, cells):
        if x not in seen:
            yield x
            seen.update(multiply(x, u) for u in units)


def trace_one_products(rows, cols):
    seen = set()
    for i, (a, b, c, d) in enumerate(rows):
        p, q, r, s = 2*a+b, a-b, -2*c-d, -c-2*d
        for j, (e, f, g, h) in enumerate(cols):
            if p*e + q*f + r*g + s*h != 1:
                continue
            x = multiply(rows[i], cols[j])
            assert 2*x[0] + x[1] == 1 and x not in seen
            seen.add(x)
            yield i, j, x


def edge_set(rows, cols, value, totals):
    counts = Counter()
    edges = []
    for i, j, (_, b, c, d) in trace_one_products(rows, cols):
        optimal = gcd(b, c, d) == 1
        sector = b > 0 and c > 0 and d >= 0
        counts["trace one"] += 1
        counts["optimal"] += optimal
        counts["sector"] += sector
        if optimal and sector:
            edges.append((i, j))
    classes = sum(1 for _ in reduced_forms(-value))
    assert counts["trace one"] == 12 * counts["sector"]
    assert counts["optimal"] == 12 * len(edges) == 12 * classes
    totals.update(counts)
    totals["classes"] += classes
    totals["pairs"] += len(rows) * len(cols)
    totals["nonmaximal"] += counts["optimal"] < counts["trace one"]
    return edges


def matching(edges):
    """Take a greedy induced matching and compare with binary elimination."""
    rows, cols = defaultdict(set), defaultdict(set)
    for i, j in edges:
        rows[i].add(j)
        cols[j].add(i)
    skip_rows, skip_cols = set(), set()
    chosen = []
    for i, j in edges:
        if i in skip_rows or j in skip_cols:
            continue
        chosen.append((i, j))
        skip_rows.update(cols[j])
        skip_cols.update(rows[i])
    assert all((j in rows[i]) == (i == u) for i, _ in chosen for u, j in chosen)
    rank = row_rank(sum(1 << i for i in bucket) for bucket in cols.values())
    row_degree = max(map(len, rows.values()))
    col_degree = max(map(len, cols.values()))
    assert len(edges) <= 2 * row_degree * col_degree * len(chosen)
    assert len(chosen) <= rank
    return row_degree, col_degree, len(chosen), rank


def census():
    cells = eisenstein(512)
    base = primes_through(16)
    field = Field(8)
    tag = field.generator(17)
    totals = Counter()
    for n in (5, 7, 9, 11):
        power = (n - 2) // 2
        rows = list(representatives(1 << power, cells))
        sample, masked, positives = [], [], []
        scalar = 0
        for k in range(1, 17, 3):
            value = (k << n) - 1
            cols = list(elements(k << (n - 2 - power), cells))
            edges = edge_set(rows, cols, value, totals)
            sample.append(matching(edges))
            prime = prove(n, k)
            assert prime == replay(n, k) == (len(edges) % 2)
            if all(value % p for p in base):
                totals["TF16"] += 1
                weight = field.power(tag, k - 1)
                assert weight
                for i, j in edges:
                    scalar ^= weight
                    masked.append((i, (k, j)))
                if prime:
                    positives.append(k - 1)
        assert scalar == checksum(field, tag, positives)
        if len(positives) <= 2:
            assert decode_circle(field, tag, 17, scalar) == tuple(positives)
            totals["within capacity"] += 1
        totals["TF16 hits"] += len(positives)
        print("n, rows, degree/matching/rank ranges, masked, hits", n, len(rows),
              [(min(col), max(col)) for col in zip(*sample)],
              matching(masked) if masked else None, len(positives))
    print("control totals", dict(totals))


def character_check():
    # Local series of zeta * L(chi), or zeta * L(chi) * L(psi) * L(chi psi).
    for x, y in product((-1, 0, 1), repeat=2):
        for values in ((x,), (x, y, x*y)):
            coeffs = [1] * 21
            for value in values:
                for j in range(1, len(coeffs)):
                    coeffs[j] += value * coeffs[j-1]
            assert coeffs[0] == 1 and min(coeffs) >= 0


def bounds():
    n = N_BITS
    bits = n + 28
    # For X=2^(64 bits), (1+log X)^2 < X^(1/16).
    assert (1 + 64*bits).bit_length()*2 < 4*bits
    # 8(1+log D)^3 D^(-63/4096) < 1/2.
    assert (4 + 3*bits.bit_length())*4096 < 63*bits
    # Single-character pole <=4096 D^(-1/64), truncation <=512 D^(-6).
    assert 14*64 < bits and 11 < 6*bits
    edge_bits = (n - 1)//2 - (bits + 31)//32 - 2
    assert 100*edge_bits > 46*n
    low, high = (n - 2)//2, (n - 1)//2 + 28
    assert (low, high) == (166_096_402, 166_096_431)
    assert low - 1 >= 2*83_048_200 and high + 3 <= 2*83_048_217
    assert high + 1 == 2*83_048_216
    # Absorb the two endpoint slices into the factor 32.
    assert 3*(5 + 83_048_216 - 55_365_490) < 83_048_200
    norm_bits = 12 + 4*83_048_217//3 + high + 1
    assert 83_048_217 % 3 == 0 and norm_bits == 276_827_400
    divisor_bits = 5*2**17 + (norm_bits + 17)//18
    degree_bits = 55_365_490 + 3 + divisor_bits
    assert 1000*degree_bits < 215*n
    print("class lower, degree upper, induced matching lower exponents",
          edge_bits, degree_bits, edge_bits - 2*degree_bits - 1)


if __name__ == "__main__":
    bounds()
    character_check()
    census()
