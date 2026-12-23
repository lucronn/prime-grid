"""Universal scalar rows and stationary anchors for the grouped response."""

from collections import defaultdict
from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_mixedcheck import check_fifth, upper_costs
from proth_diffusion_recode import (
    children, combine, impose, parity, reduce_row, select, selectors, short_labels,
)
from proth_diffusion_shiftfree import CAP, ODDS, PRIMES, RAW, initial, raw_table
from proth_diffusion_squares import unresolved
from proth_eta_paths import substitute


ROWS = [
    ((0, 0, 0, 0), 0xff),
    ((0, 0, 1, 1), 0x99),
    ((0, 1, 1, 3), 0xc3),
    ((0, 1, 0, 3), 0x81),
    ((1, 2, 0, 14), 0x0f),
    ((1, 2, 1, 15), 0x09),
    ((1, 1, 1, 14), 0x03),
    ((1, 1, 0, 14), 0x01),
]


def columns(mask):
    return [combine(RAW[a, h] for a in ODDS if mask >> (a//2) & 1)
            for h in range(1, CAP+1)]


def traces(value):
    """Compare root expressions with scalar rows modulo all preceding constraints."""
    pivots = {}
    for (q, k, e, d), mask in ROWS:
        forms = columns(mask)
        for n in range(CAP+36):
            powers = substitute(1 << n, CAP+1)
            predicted = combine(forms[h-1] for h in monomials(powers) if h)
            assert not reduce_row(pivots, value(q, k, e, d+n) ^ predicted)
        impose(pivots, forms)
    assert len(pivots) == 512
    print("Trace checks, rank", len(ROWS)*(CAP+36), len(pivots))


def fifth_window(value):
    @cache
    def response(n, q, k, e, d):
        if not n:
            return value(q, k, e, d)
        return combine(response(n-1, *child) for child in children(q, k, e, d))

    groups = selectors()
    words = [[combine(response(5, q, k, e, d+v) for q, k, e, d in group)
              for group in groups] for v in range(2049)]
    response.cache_clear()
    pending = unresolved(short_labels(1024, words), 5, PRIMES)
    empty = combine(bit for (a, h), bit in RAW.items() if h == 2*isqrt(h//2)**2)
    correction = empty ^ words[0][2] ^ words[0][6] ^ words[0][7]
    assert len(pending) == 126
    return list(pending.values()), correction


def sparse(value, costs):
    """Try suppressing each successive scalar row while keeping the target."""
    pending, correction = fifth_window(value)
    for window, expected, last in (
        (False, [83, 147, 211, 275, 334, 397, 450, 500, 512], 7),
        (True, [209, 273, 337, 400, 458, 500, 510, 511, 512], 6),
    ):
        target, equations = initial()
        if window:
            impose(equations, pending)
            assert len(equations) == 208
            impose(equations, [correction])
        ranks = [len(equations)]
        for j, (_, mask) in enumerate(ROWS, 1):
            if j == last:
                selected = select(equations, target)
                assert any(parity(form & selected) for form in columns(mask))
            impose(equations, columns(mask))
            ranks.append(len(equations))
            assert bool(reduce_row(equations, target)) == (j < last)
        assert ranks == expected
        print("Window, ranks, last feasible row, size", window, ranks, last,
              selected.bit_count())
        if window:
            assert selected.bit_count() == 88
            check_fifth(selected, costs, 1948, 0x66)
        else:
            assert selected == combine(RAW[a, 29] for a in (1, 7, 9, 15))


def start_rows(costs):
    """Represent P_2 as linear forms in g, below weight 192."""
    result = defaultdict(int)
    for u in range(192):
        for v in monomials(costs[u]):
            max_b = (191-u)//2
            for t in range(v//32+1, min(CAP, (v+max_b)//32)+1):
                b = 32*t-v
                result[u+2*b, b] ^= 1 << (t-1)
    row = radix_rows(2048)
    for u in range(192):
        support = row(u)
        for b in range(1, (191-u)//2+1):
            expected = sum(1 << (t-1) for t in range(1, CAP+1)
                           if 32*t >= b and (support >> (32*t-b)) & 1)
            assert result.get((u+2*b, b), 0) == expected
    row.cache_clear()
    return result


def lift(table, bound):
    """Append one lowest digit and double the threshold."""
    result = defaultdict(int)
    for (d, b), row in table.items():
        for ell in range(1, min(2*d, 4*b+1)):
            if not (4*b-ell) & ~(4*(bound-d)-2*ell+1):
                result[2*d-ell, ell] ^= row
    return {key: row for key, row in result.items() if row}


def stationary(costs):
    """Sweep thresholds, quotienting by the forms from earlier stable tables."""
    data = start_rows(costs)
    pivots = {}
    anchors = []
    count = stationary_steps = steps = entries = max_d = max_b = 0
    for start in range(2, 193, 2):
        table = {}
        for (weight, b), row in data.items():
            if weight >= start:
                continue
            # Full reduction gives a linear projection, including for nonzero rows.
            for i in sorted(pivots, reverse=True):
                if row >> i & 1:
                    row ^= pivots[i]
            if row:
                table[start-weight, b] = row
        bound = start
        while table:
            assert bound <= 8*start
            entries = max(entries, len(table))
            max_d = max(max_d, max(d for d, b in table))
            max_b = max(max_b, max(b for d, b in table))
            next_table = lift(table, bound)
            if next_table == table and (bound & -bound) >= max(b for d, b in table):
                break
            table = next_table
            bound *= 2
        elapsed = (bound//start).bit_length()-1
        steps = max(steps, elapsed)
        if not table:
            continue
        stationary_steps = max(stationary_steps, elapsed)
        count += 1
        local = {}
        for d, b in sorted(table, reverse=True):
            row = table[d, b]
            if reduce_row(local, row):
                anchors.append((start+2*b, start, d, b))
                impose(local, [row])
        impose(pivots, table.values())
    print("Stationary tables, rank, steps, entries, max d and b",
          count, len(pivots), steps, entries, max_d, max_b)
    print("Possible anchors, maximal (B+2b, B, d, b)", len(anchors), max(anchors))
    assert (count, len(pivots), stationary_steps, steps) == (41, 64, 3, 4)
    assert (entries, max_d, max_b, len(anchors)) == (109, 23, 44, 64)
    assert all(d == b <= 23 for _, _, d, b in anchors)
    assert max(anchors) == (206, 192, 7, 7)


def embedding(costs):
    """Use the minimum of P_0 and all W=4 inputs, for each unit vector g."""
    small = radix_rows(128)
    checked = ones = 0
    for t in range(1, 65):
        weight, negative_b = min((u+2*(2*t-v), v-2*t)
                                 for u in range(2*t) for v in monomials(small(u))
                                 if v < 2*t)
        b = -negative_b
        a = weight-2*b
        assert weight <= 256
        for x in range(4):
            for v in range(16):
                actual = (costs[4*a+x] >> (32*t-16*b+v)) & 1
                expected = (small(x) >> v) & 1
                assert actual == expected
                checked += 1
                ones += expected
    small.cache_clear()
    assert (checked, ones) == (4096, 320)
    print("Embedded entries, ones", checked, ones)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert len(set(PRIMES)) == 383 and all(fmpz(p).is_prime() for p in PRIMES)
    value = raw_table()
    traces(value)
    costs = upper_costs(2048)
    sparse(value, costs)
    stationary(costs)
    embedding(costs)
    for depth, a in ((83_048_194, 10_381_024), (55_365_460, 13_841_365)):
        log_ratio = 166_096_394-2*depth
        if depth == 8*a+2:
            assert log_ratio == 6 and depth-4*a >= 6
        else:
            assert depth == 4*a and log_ratio >= depth+8
        print("Depth, separated rank and scan width exponents", depth, 4*a, a-3)
    print("CPU seconds", round(process_time()-start, 4))
