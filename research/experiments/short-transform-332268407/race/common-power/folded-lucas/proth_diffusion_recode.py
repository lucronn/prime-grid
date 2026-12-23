"""Find a 96-band identity with vanishing low weights and small residual costs."""

from collections import defaultdict
from functools import cache, reduce
from itertools import product
from math import isqrt
from operator import xor
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bands import blocks, monomials, radix_rows, rank
from proth_diffusion_boundary import N, zeros
from proth_diffusion_bridge import L, certificates
from proth_diffusion_compose import apply
from proth_diffusion_contract import high
from proth_diffusion_core import KEYS, ODDS, lower_paths, shifts, signature
from proth_diffusion_fourmask import open_or_known, representative
from proth_diffusion_highdigits import branches, stripped
from proth_diffusion_jointmask import FACTORS, ZERO, ZERO_HEIGHTS, build, formal
from proth_diffusion_scalar import check_zero, multiply, power
from proth_diffusion_slope import direct
from proth_eta import EXPONENT
from proth_eta_paths import substitute


TARGET = (1, 29)
PREVIOUS = {(1, 61), (1, 63), (9, 58)}
STATES = [(*key, d) for key in KEYS for d in range(19)]
EXTRA = (53, 79, 83, 131, 311, 353, 379, 383, 421, 467, 607, 727, 733, 2179,
         4943, 6133, 9929, 30643, 32429, 38377, 43997, 63743, 68099, 82499,
         124171, 151121, 180413, 314299, 2067061, 14494111)
PRIMES = sorted(set(FACTORS) | set(EXTRA))


def parity(bits):
    return bits.bit_count() % 2


def combine(rows):
    return reduce(xor, rows, 0)


@cache
def certified(a, h, short=False):
    """Test only the listed prime witnesses and the existing cube identity."""
    if short and (a, h) == (1, 8):
        return True
    exponent = L+3 if short else EXPONENT
    multiplier = a*h if short else h

    def value(modulus):
        return (a*a+multiplier*pow(2, exponent, modulus)) % modulus

    for p in PRIMES:
        if value(p):
            continue
        if value(p*p):
            check_zero(value, p)
            return True
        if p % 4 == 3:
            valuation = 2
            while not value(p**(valuation+1)):
                valuation += 1
            if valuation % 2:
                return True
    return False


def reduce_row(equations, row):
    while row and row.bit_length()-1 in equations:
        row ^= equations[row.bit_length()-1]
    return row


def impose(equations, rows):
    for row in rows:
        reduced = reduce_row(equations, row)
        if reduced:
            equations[reduced.bit_length()-1] = reduced


def select(equations, target):
    """Set one free bit so target is one and solve upwards for all pivots."""
    reduced = reduce_row(equations, target)
    assert reduced
    mask = 1 << (reduced.bit_length()-1)
    for pivot in sorted(equations):
        mask ^= parity(mask & equations[pivot]) << pivot
    assert mask & target
    assert not any(parity(mask & row) for row in equations.values())
    return mask


def profiles(cap, bands, raw):
    """Linear forms for the first-digit profiles and the additive constant."""
    equations = defaultdict(int)

    def toggle(key, row):
        known = open_or_known(*key)
        if known is None:
            equations[representative(*key)] ^= row
        elif known:
            equations[None] ^= row

    for (a, h), row in raw.items():
        if h == 2*isqrt(h//2)**2:
            equations[None] ^= row
    for (d, e), row in bands.items():
        for i, j, q in stripped(d, e):
            toggle((i, i-j-q, q), row)

    size = cap+1
    delta = [substitute(1 << j, size) for j in range(size)]
    for a in (1, 3, 5, 7):
        (order3, unit3), (order4, unit4) = branches(a, 1, size)
        heights = [combine(raw.get((a, h), 0) for h in monomials(bits)) for bits in delta]
        for q, epsilon in product(range(2*cap+2), range(2)):
            loss = order3*epsilon+order4*q
            unit = multiply(power(unit3, -epsilon, size), power(unit4, -q, size), size)
            for d in range(max(1, 7*q//2), size+loss):
                if d > 3*(d-q-epsilon) or open_or_known(d, epsilon, q) == 0:
                    continue
                assert d >= loss
                bits = (unit << (d-loss)) % (1 << size)
                toggle((d, epsilon, q), combine(heights[j] for j in monomials(bits)))
    constant = equations.pop(None, 0)
    return equations, constant


def children(q, k, epsilon, d):
    for r, s in product(range(1+k%2), range(1+q%2)):
        shift = d+3*r+14*s
        w = shift % 2
        if w <= (k+epsilon) % 2:
            yield q//2+s, q%2+k//2+r, (k%2+epsilon+w)//2, (shift+w)//2


def selectors():
    """Project an arbitrary terminal vector onto the eight constant terms."""
    edges = {state: tuple(children(*state)) for state in STATES}
    rows = {state: 1 << i for i, state in enumerate(STATES)}
    ranks = []
    for _ in range(10):
        rows = {key: combine(rows[t] for t in edge) for key, edge in edges.items()}
        ranks.append(rank(rows.values()))
    assert ranks == [118, 59, 33, 22, 16, 13, 11, 10, 9, 8]
    signatures = [dict(zip(KEYS, signature(a), strict=True)) for a in ODDS]
    # q=1, k=epsilon=0, d=2i gives a triangular minor by the A5 orders.
    choices = [0]*8
    for i in reversed(range(8)):
        choices[i] = rows[1, 0, 0, 2*i]
        for j in range(i+1, 8):
            if signatures[j][1, 0, 0] >> (2*i) & 1:
                choices[i] ^= choices[j]
    for key in KEYS:
        for d in range(19):
            assert rows[*key, d] == combine(choices[j] for j, col in enumerate(signatures)
                                          if col[key] >> d & 1)
    print("Successive ranks", ranks)
    return [[STATES[i] for i in monomials(bits)] for bits in choices]


def prefixes(width=8):
    """Leading bytes for x < width*R/8, through the original cutoff R."""
    assert 1 <= width <= 8
    row = radix_rows(21)
    return sorted({p for u in range(width) for v in monomials(row(u))
                   for p in range(2*v, 2*v+width-u)})


def projections(cap, bands, choices, equations, width=8):
    """Suppress the entire low-weight range. Return the free core expressions."""
    @cache
    def response(n, q, k, epsilon, d):
        if n:
            return combine(response(n-1, *t) for t in children(q, k, epsilon, d))
        p = 2*q+k
        total = 0
        for s in range((cap-d)//14+1):
            if s & ~(q+2*s):
                continue
            for r in range((cap-d-14*s)//3+1):
                if not r & ~(p+2*r+4*s):
                    total ^= bands.get((d+3*r+14*s, d-p-epsilon+r+10*s), 0)
        return total

    impose(equations, (response(8, *key, 64*p+d) for p in prefixes(width)
                       for key in KEYS for d in range(82)))
    codes = [[combine(response(1, q, k, ep, d+v) for q, k, ep, d in group)
              for group in choices] for v in range(2*cap+1)]
    response.cache_clear()
    return codes


def short_labels(cap, codes):
    """Combine the codes for all costs of a weight before expanding its shifts."""
    labels = defaultdict(int)
    row = radix_rows(2*cap)
    for u in range(1, 2*cap+1):
        costs = list(monomials(row(u)))
        if not costs:
            continue
        totals = [combine(codes[v][i] for v in costs) for i in range(len(ODDS))]
        for c in shifts(u):
            for a, bits in zip(ODDS, totals, strict=True):
                labels[a, c] ^= bits
    row.cache_clear()
    return {label: bits for label, bits in labels.items() if bits}

def solve(cap, choices):
    pairs = [(d, e) for d in range(1, cap+1) for e in range((d+2)//3, d+1)]
    raw_labels = [key for key in product((1, 3, 5, 7), range(1, cap+1))
                  if key == TARGET or certified(*key)]
    bands = {key: 1 << i for i, key in enumerate(pairs)}
    raw = {key: 1 << (i+len(bands)) for i, key in enumerate(raw_labels)}
    target = raw[TARGET]
    constraints, constant = profiles(cap, bands, raw)
    equations = {}
    impose(equations, constraints.values())
    initial_rank = len(equations)
    codes = projections(cap, bands, choices, equations)
    labels = short_labels(cap, codes)
    assert reduce_row(equations, target)
    print("Cap, bands, raw labels, profile rank, prefix rank",
          cap, len(bands), len(raw), initial_rank, len(equations))
    if cap == 40:
        original = combine(bands[k] for k in ZERO)
        original ^= combine(raw[a, h] for a, group in ZERO_HEIGHTS.items() for h in group)
        assert original & target
        assert not any(parity(row & original) for row in equations.values())
        for label in PREVIOUS:
            assert not reduce_row(equations, labels[label] ^ target)
        print("Forced at cap 40", sorted(PREVIOUS))
        return

    unresolved = {k: row for k, row in labels.items() if not certified(*k, short=True)}
    impose(equations, unresolved.values())
    print("Unresolved labels, rank after suppression", sorted(unresolved), len(equations))
    assert reduce_row(equations, target)
    if cap == 41:
        assert not reduce_row(equations, constant ^ target)
        return
    impose(equations, [constant])
    selection = select(equations, target)
    active = {k for k, row in bands.items() if row & selection}
    heights = {a: tuple(h for (j, h), row in raw.items() if j == a and row & selection)
               for a in (1, 3, 5, 7)}
    results = [sum(parity(selection & value) << i for i, value in enumerate(code))
               for code in codes]
    odd = {k for k, row in labels.items() if parity(selection & row)}
    assert all(certified(*key, short=True) for key in odd)
    assert (len(active), sum(map(len, heights.values())), len(odd)) == (96, 52, 145)
    assert len(results) == 85 and results[0] == 0
    print("Selected bands, raw labels, nonempty codes, odd short labels",
          len(active), sum(map(len, heights.values())), sum(bool(v) for v in results), len(odd))
    print("Raw heights", heights)
    print("Bands", sorted(active))
    return active, heights, results

def raw_controls(mask, heights):
    """Check both parities of the exponent with true raw and band values."""
    assert formal(mask, heights) == [(3, 0, 1), (4, 1, 1), (57, 1, 16)]
    for m in (11, 12):
        base = 1 << (m-4)
        limit = 42*base//3
        row = radix_rows(limit)
        matches = 0
        for x in range(1, limit+1):
            for a in monomials(row(x)):
                if 4*a-x > 42*base:
                    break
                matches += blocks(x, a, base) in mask
        row.cache_clear()

        def raw(a, h):
            return len(direct(a*a+(h << m))) % 2

        answer = sum(raw(a, h) for a, group in heights.items() for h in group) % 2
        assert answer == matches % 2 ^ raw(3, 1) ^ raw(5, 1)
        print("Exponent, matched band terms, raw parity", m, matches, answer)


def machine_controls(mask, codes):
    """Use the two-digit machine with the prize-length high words."""
    cols, reverse, goal = build(mask)
    assert all(not high(reverse, goal, 8, p) for p in prefixes())
    assert not (zeros(1, cols[0], N) & goal).bit_count() % 2
    origin = high(reverse, goal, 1, 1)
    tail = zeros(origin, reverse[0], N-L-2)
    row = apply(zeros(1, cols[0], L), cols[2])
    assert not parity(row & tail)
    print("Machine dimension, prefix count", len(cols[0]), len(prefixes()))

    bits = 8
    columns = [zeros(high(reverse, goal, 7, v), reverse[0], N-7-bits)
               for v in range(len(codes))]
    scale = 4
    count = ones = 0
    for u in (1, 2, 3):
        assert 4*scale*(16*scale-15-15*u) > 13
        total = 0
        for x, b in lower_paths(scale, u, 15*u*scale+4):
            assert max(x, b) < 1 << bits
            row = 1
            for i in range(bits):
                row = apply(row, cols[2*(x >> i & 1)+(b >> i & 1)])
            total ^= row
        raw = combine((len(direct(a*a+64*scale*a*c)) % 2) << i
                      for i, a in enumerate(ODDS) for c in shifts(u))
        for code, column in zip(codes, columns, strict=True):
            answer = parity(total & column)
            assert answer == parity(code & raw)
            count += 1
            ones += answer
    print("Scaled comparisons, ones", count, ones)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert all(fmpz(p).is_prime() for p in PRIMES)
    assert all(certified(a, 1) for a in (1, 3, 5))
    certificates()
    choices = selectors()
    solve(40, choices)
    solve(41, choices)
    mask, heights, codes = solve(42, choices)
    raw_controls(mask, heights)
    machine_controls(mask, codes)
    print("CPU seconds", round(process_time()-start, 4))
