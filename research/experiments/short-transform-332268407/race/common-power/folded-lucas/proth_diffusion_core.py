"""Reduce small residual costs across the 102-band formula to eight constant terms."""

from functools import cache
from itertools import product
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_boundary import N, zeros
from proth_diffusion_bridge import L, add_layer, certificates, terminal
from proth_diffusion_compose import apply
from proth_diffusion_contract import high
from proth_diffusion_highdigits import branches
from proth_diffusion_jointmask import ZERO, build
from proth_diffusion_scalar import check_zero, multiply, power
from proth_diffusion_slope import direct

KEYS = tuple(product(range(3), range(3), range(2)))
ODDS = tuple(range(1, 16, 2))
LIMIT = 80


def signature(a):
    """For q<=2 and 0<=d<=18 compute CT T^d A3^-e A4^-k A5^(-2q)."""
    size = 36  # order loss <= 1 + 2*3 + 4*7
    roots = tuple(branches(a, 2, size))
    table = {}
    for q, k, epsilon in KEYS:
        unit = 1
        loss = 0
        for (order, base), exponent in zip(roots, (epsilon, k, 2*q), strict=True):
            loss += order*exponent
            unit = multiply(unit, power(base, -exponent, size), size)
        assert loss < size
        table[q, k, epsilon] = sum(((unit >> (loss-d)) & 1) << d
                                   for d in range(min(18, loss)+1))
    assert add_layer(table, 2, 18, 0) == table
    return tuple(table.values())


def decode():
    """Classify the terminal tables, treating the possible half-integer offsets exactly."""
    representations = {(0,)*len(KEYS): 0}
    for i, a in enumerate(ODDS):
        row = signature(a)
        for state, mask in list(representations.items()):
            combined = tuple(x ^ y for x, y in zip(row, state, strict=True))
            assert combined not in representations
            representations[combined] = mask | (1 << i)

    # At the last bit v/2 consists of a fixed integer part and a possible one.
    tables = []
    for v in range(LIMIT+1):
        table = {key: terminal(*key, v//2, 0) for key in KEYS}
        table = add_layer(table, 2, 18+(v % 2), 0)
        table = {key: row >> (v % 2) for key, row in table.items()}
        for _ in range(10):
            table = add_layer(table, 2, 18, 0)
        tables.append(representations[tuple(table.values())])
    assert tables[0] == 0 and tables[64] == 0xf7 and tables[10] == 0xff
    return tables


def shifts(u):
    return [u-2*d for d in range((u+1)//2) if not d & ~u]


def combine(masks):
    """XOR over all upper paths at F=R/8 before asking any arithmetic questions."""
    row = radix_rows(LIMIT)
    combined = {}
    blocks = active = occurrences = 0
    distinct = set()
    for u in range(1, LIMIT+1):
        for v in monomials(row(u)):
            blocks += 1
            if not masks[v]:
                continue
            active += 1
            for c in shifts(u):
                combined[c] = combined.get(c, 0) ^ masks[v]
                for i in monomials(masks[v]):
                    occurrences += 1
                    distinct.add((ODDS[i], c))
    labels = {(ODDS[i], c) for c, mask in combined.items() for i in monomials(mask)}
    print("Upper pairs, active tables, terms, distinct, odd",
          blocks, active, occurrences, len(distinct), len(labels))
    return labels


def verify_factors(labels):
    # The (1,8) cube identity uses the same exponent as the first bridge.
    certificates()
    remaining = labels - {(1, 8)}
    for a, c, valuation in ((1, 26, 5), (3, 15, 3), (9, 3, 3)):
        modulus = 3**(valuation+1)
        assert a*(a+c*pow(2, L+3, modulus)) % modulus in (3**valuation, 2*3**valuation)
        remaining.remove((a, c))
    factors = (3, 5, 7, 11, 13, 17, 31, 41, 61, 79, 263, 383, 467, 2179,
               68099, 151121, 180413, 14494111)
    for p in factors:
        value = pow(2, L+3, p)
        for a, c in tuple(remaining):
            if a*(a+c*value) % p:
                continue
            if not a*(a+c*pow(2, L+3, p*p)) % (p*p):
                continue
            check_zero(lambda m: a*(a+c*pow(2, L+3, m)) % m, p)
            remaining.remove((a, c))
    print("Certified zeroes and open labels", len(labels)-len(remaining), sorted(remaining))
    assert remaining == {(1, 61), (1, 63), (9, 58)}


def lower_paths(scale, u, limit):
    """Direct subset test with a fixed incoming u, keeping multiplicities mod two."""
    paths = {(u, 0)}
    while scale > 1:
        scale //= 2
        step = scale**2
        following = set()
        for x, b in paths:
            for digit in range((limit-1-b)//step+1):
                weight = 2*x+digit
                if not digit & ~(2*weight+1):
                    following.symmetric_difference_update(((weight, b+step*digit),))
        paths = following
    return paths


def controls(masks):
    """Keep the actual v*M/128, rescale u and the number of available lower digits."""
    cols, reverse, goal = build(ZERO)
    bits = 12
    columns = [zeros(high(reverse, goal, 7, v), reverse[0], N-7-bits)
               for v in range(LIMIT+1)]
    cut = bits//2

    @cache
    def bottom(x, b):
        v = 1
        for i in range(cut):
            v = apply(v, cols[2*(x >> i & 1)+(b >> i & 1)])
        return v

    for scale, last in ((4, 3), (8, 7), (16, 11)):
        answers = ones = pairs = 0
        for u in range(1, last+1):
            assert 4*scale*(16*scale-15-15*u) > 13
            limit = 15*u*scale+4
            assert limit+u*scale < 1 << bits
            paths = lower_paths(scale, u, limit)
            pairs += len(paths)
            groups = {}
            for x, b in paths:
                key = x >> cut, b >> cut
                groups[key] = groups.get(key, 0) ^ bottom(x % (1 << cut), b % (1 << cut))
            total = 0
            for (x, b), row in groups.items():
                for i in range(bits-cut):
                    row = apply(row, cols[2*(x >> i & 1)+(b >> i & 1)])
                total ^= row
            raw = 0
            for i, a in enumerate(ODDS):
                for c in shifts(u):
                    raw ^= (len(direct(a*a+64*a*scale*c)) % 2) << i
            for mask, column in zip(masks, columns, strict=True):
                answer = (column & total).bit_count() % 2
                assert answer == (mask & raw).bit_count() % 2
                answers += 1
                ones += answer
        print("Control scale, pairs, comparisons, ones", scale, pairs, answers, ones)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert L == 166_096_401
    masks = decode()
    labels = combine(masks)
    verify_factors(labels)
    controls(masks)
    print("CPU seconds", round(process_time()-start, 4))
