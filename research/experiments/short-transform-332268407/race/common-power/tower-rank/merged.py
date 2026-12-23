"""Check the two-state matrix product and exact rank of merged Catalan paths."""

from functools import cache
from itertools import combinations
import json
from math import comb, isqrt
from pathlib import Path
import sys


def leading(r):
    # Keep the top bit of each maximal run of ones.
    high = r & ~(r >> 1)
    return 2*high - high.bit_count()


def multiply(a, b, mask):
    """Carryless product with one bit per coefficient."""
    c = 0
    while b:
        low = b & -b
        c ^= a << (low.bit_length()-1)
        b ^= low
    return c & mask


def base_series(h, size):
    mask = (1 << size)-1
    alpha = beta = 2
    out = []
    for j in range(h):
        if multiply(alpha, beta, mask) != (1 << (2 << j)) & mask:
            raise ArithmeticError("tower product")
        value = 0
        power = alpha
        while power:
            value ^= power
            power = multiply(power, power, mask)
        out.append(value)
        square = value ^ alpha
        alpha = multiply(beta, square, mask)
        beta ^= alpha
    return out


def check_lambert():
    size = 512
    mask = (1 << size)-1
    delta = sum(1 << (i*i) for i in range(1,isqrt(size)+1,2))
    bases = base_series(8,size)
    for j, series in enumerate(bases):
        actual = 0
        for n in reversed(range(size)):
            actual = multiply(actual,delta,mask) ^ (series >> n & 1)
        expected = 0
        period = 4 << j
        for residue in (period//2-1, period//2+1):
            for d in range(residue,size,period):
                for n in range(d,size,d):
                    expected ^= 1 << n
        if actual != expected:
            raise ArithmeticError("Lambert coefficients")
    return dict(precision=size, series=len(bases))


def matrix_rows(h):
    # v0, v1 are polynomials in A with coefficients that are z-series.
    size = 2 << h
    mask = (1 << size)-1
    v0, v1 = [1], [1]
    for base in base_series(h,size):
        v0, v1 = (v0+[multiply(x,base,mask) for x in v1],
                  v0+[multiply(x,base^1,mask) for x in v1])
    return v0


def verify_minima(limit):
    """Min-plus descent with all legal choices of the bottom digit."""
    values = [0]
    choices = 0
    for r in range(1, limit):
        # a may be any nonzero submask of 2r+1 except its top bit.
        mask = (2*r+1) ^ (1 << r.bit_length())
        a = mask
        minimum = 4*r
        ties = 0
        while a:
            choices += 1
            score = a + 2*values[r-a]
            if score < minimum:
                minimum, ties = score, 1
            elif score == minimum:
                ties += 1
            a = (a-1) & mask
        if ties != 1 or minimum != leading(r):
            raise ArithmeticError("minimum failed at r=%d" % r)
        values.append(minimum)
    return dict(positive_r=limit-1, nonzero_choices=choices)


@cache
def ballot(p, a):
    """Use exact integers instead of Lucas in the merged controls."""
    return (p*comb(p+2*a, a)//(p+2*a)) % 2


def merged_rows(h):
    # Apply the larger weights first. Each pair is (weight, count).
    stop = 1 << (h+1)
    pairs = {(0, 0)}
    for j in range(h, -1, -1):
        out = set()
        for n, r in pairs:
            for a in range(1+((stop-1-n) >> j)):
                if ballot(1+2*r, a):
                    out.symmetric_difference_update([(n+(a << j), r+a)])
        pairs = out
    rows = [0]*(1 << h)
    for n, r in pairs:
        if r < len(rows):
            rows[r] |= 1 << n
    for r, row in enumerate(rows):
        if row & -row != 1 << leading(r):
            raise ArithmeticError("merged parity at leading term")
    return rows


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            pivot = v.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = v
                break
            v ^= pivots[pivot]
    return len(pivots)


def ranks(max_h):
    result = []
    for h in range(1, max_h+1):
        rows = merged_rows(h)
        if matrix_rows(h) != rows:
            raise ArithmeticError("matrix product differs from Catalan expansion")
        observed = rank(rows)
        if observed != len(rows):
            raise ArithmeticError("finite rank")
        result.append(dict(h=h, rows=len(rows), columns=2*len(rows),
                           observed=observed))
    return result


def descend(m, i, u):
    # Requests are keyed by the actual power and coefficient index in Y_i.
    states = set()
    stop = u << (m-1)
    shift = 2
    while shift <= stop:
        states.add((1, stop-shift))
        shift *= 4
    for j in range(m+26, i, -1):
        out = set()
        d = (1 << j)-1
        for p, n in states:
            for a in range(1+n//d):
                if not a & (a+p):
                    out.symmetric_difference_update([(p+2*a, n-a*d)])
        states = out
    return states


def check_slice(m):
    i = m//2
    h = m-i-3
    rows = merged_rows(h)
    pool = (1, 3, 5)
    single = {u:descend(m, i, u) for u in pool}
    cases = entries = 0
    for size in range(1, len(pool)+1):
        for selected in combinations(pool, size):
            states = set()
            for u in selected:
                states ^= single[u]
            start = (max(selected) << (m-1))-8
            for r, row in enumerate(rows):
                for n in range(1 << (h+1)):
                    request = (1+2*r, start-(n << (i+1))+r)
                    if (request in states) != bool(row >> n & 1):
                        raise ArithmeticError("merged submatrix mismatch")
                    entries += 1
            cases += 1
    return dict(m=m, i=i, h=h, cases=cases, checked_entries=entries)


def scaled_bound(m):
    # For u=1 the maximum cost is < 2^(m-1)-8. All larger u fit too.
    h = m-m//2-3
    if m//2 < 3 or m//2+h+2 != m-1 or h+1 > m+26-m//2:
        raise ArithmeticError("invalid cut")
    return dict(m=m, i=m//2, rank_power_of_two=h)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("use --record once or no argument to replay")
    report = dict(lambert=check_lambert(), minima=verify_minima(4096), ranks=ranks(7),
                  slices=[check_slice(m) for m in (10, 11, 12, 13)],
                  integer_ballot_checks=ballot.cache_info().currsize,
                  scaled=scaled_bound(332192808))
    output = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with output.open("w") as file:
            json.dump(report, file, indent=2)
            file.write("\n")
    if json.loads(output.read_bytes()) != report:
        raise ArithmeticError("recorded result differs")
    for key, value in report.items():
        print(key, value)
