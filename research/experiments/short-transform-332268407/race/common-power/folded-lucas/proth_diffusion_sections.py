"""Simultaneous sections, a split evaluator, and high shifts in the real archive."""

from functools import cache
from math import isqrt
from statistics import median
from time import process_time

from flint import ctx

from proth_diffusion_cartier import monomials
from proth_diffusion_cm import cm_mask
from proth_diffusion_filter import ELIGIBLE, schedule, selector
from proth_diffusion_scalar import (
    division_polys, even_section, interval, query_mask, scalar_series, shifted_queries, square, times,
)
from proth_diffusion_slope import direct
from proth_diffusion_swap import progression
from proth_eta import COUNT, EXPONENT, MASK
from proth_eta_paths import substitute


PACK = bytes(sum(((a >> (2*j)) & 1) << j for j in range(4)) for a in range(256))


def halve(bits):
    """Even section of one binary polynomial in t."""
    data = bits.to_bytes(2*((bits.bit_length()+15)//16), "little").translate(PACK)
    return int.from_bytes(bytes(a | (b << 4) for a, b in zip(data[::2], data[1::2])), "little")


def denominator(u, v):
    result = u.copy()
    for i, a in enumerate(v):
        result[i] ^= a
    return result


def kernel(k, b, height):
    """Compute the two projected numerators at the split using a depth-k tower."""
    u, v = division_polys(k)
    f = denominator(u, v)
    r = 1 << k
    width = 4*r*r+1
    low = [0]*(2*len(v)-1)
    for i, a in enumerate(v):
        for shift in range(1, k, 2):
            low[2*i] ^= square(a) << (1 << shift)
    for _ in range(k):
        low = even_section(times(low, f, width, 3*r), width-1, 2*r)

    # The higher shifts share V/F after k simultaneous sections.
    product = times(low, f, width, 3*r)[::2]
    high = times(v, f, width, 3*r)[::2]
    tail = sum(1 << (1 << (i-k)) for i in range(k | 1, (height << b).bit_length(), 2))
    for i, a in enumerate(high):
        for j in monomials(a):
            product[i] ^= tail << j
    shifts = [(i, j) for i, a in enumerate(f) if i for j in monomials(a)]
    return shifts, [(halve(a), halve(a >> 1)) for a in product]


def hybrid(b, depth, height, weight, k):
    """Stream the split columns, then memoize only the requested upper columns."""
    assert 1 <= k < depth <= b
    shifts, seed = kernel(k, b, height)
    table = []
    mask = (1 << ((height << (b-k-1))+1))-1
    for index in range(1+(weight << (b-k-1))):
        even, odd = seed[index] if index < len(seed) else (0, 0)
        for lag, power in shifts:
            if lag > index:
                break
            a, c = table[index-lag]
            even ^= a << power
            odd ^= c << power
        table.append((even & mask, odd & mask))

    @cache
    def column(j, n):
        limit = height << (b-j)
        delta = (1 << j)-1
        answer = 0
        for r in range(min(n, 1+2*limit//delta)):
            if r & (2*(n-r-1)):
                continue
            pair = table[n-r] if j == k+1 else column(j-1, 2*(n-r))
            answer ^= pair[r & 1] << ((delta*r+1)//2)
        answer %= 1 << (limit+1)
        if j == depth:
            return answer
        return halve(answer), halve(answer >> 1)

    value = column(depth, weight << (b-depth))
    count = column.cache_info().currsize
    column.cache_clear()
    for _ in range(b-depth):
        value = halve(value)
    return value, count, len(table)


def layers(depth):
    """Direct full polynomials, kept only for small identity checks."""
    size = 4 << (2*depth)
    u, v = [1], [0, 1]
    rows = [(u, v)]
    for j in range(depth, 0, -1):
        row = [0]*(2*max(len(u), len(v))-1)
        for i, a in enumerate(u):
            row[2*i] ^= square(a)
        for i, a in enumerate(v):
            row[2*i] ^= square(a) << ((1 << j)-1)
        u, v = row, times(u, v, size, 1 << depth)
        rows.append((u, v))
    assert (u, v) == division_polys(depth)
    return rows[::-1]


def trim(row):
    while row and not row[-1]:
        row.pop()
    return row


def identities():
    checks = orders = 0
    for depth in range(1, 6):
        r = 1 << depth
        size = 4*r*r+1
        rows = layers(depth)
        u, v = rows[0]
        f = denominator(u, v)

        def section(numerator):
            return trim(even_section(times(numerator, f, 2*size, 3*r), size-1, 2*r))

        numerator = times(v, v, size, 2*r)
        for i in range(depth+2):
            even = section(numerator)
            odd = section([a << 1 for a in numerator])
            if i < depth:
                uj, vj = rows[i+1]
                assert even == trim(times(v, uj, size, 2*r))
                assert odd == trim([a << (1 << i) for a in times(v, vj, size, 2*r)])
            else:
                assert even == v and not odd
            checks += 2
            numerator = even
            if 1 <= i < depth:
                after = section(odd)
                j = i+1
                for s in range(0, min(r, 1 << (j+1)), 2):
                    bits = after[s+1]
                    assert bits and (bits & -bits).bit_length()-1 == s*s//2+(1 << (j-2))
                    orders += 1
    print("Exact numerator identities and leading orders", checks, orders)


def check_requests():
    """Propagate the entire endpoint mask through (5), with XOR cancellation."""
    tested = requests = 0
    for b in range(4, 10):
        d = 1 << b
        cap = b//2
        for hi in range(1, 5):
            h = 3*hi-1
            depth = (b+h.bit_length())//2
            weight = 1 << h.bit_length()
            for lo in range(hi):
                mask = query_mask(lo, hi)
                state = {(weight << (b-depth), (h-a) << (b-depth)) for a in monomials(mask)}
                for k in range(depth-1, 0, -1):
                    delta = (1 << (k+1))-1
                    previous = set()
                    for n, p in state:
                        for r in range(min(n, 1+2*p//delta)):
                            if not r & (2*(n-r-1)):
                                key = 2*(n-r), 2*p-delta*r
                                if key in previous:
                                    previous.remove(key)
                                else:
                                    previous.add(key)
                    state = previous
                    if k >= cap:
                        continue
                    for z in range(1 << (cap-k)):
                        cost = sum((1 << (j+k))*((2 << (j+k))-1) for j in monomials(z))
                        assert cost < d
                        key = (weight << (b-k))-2*z, (h*d-cost) >> k
                        assert key in state
                        requests += 1
                    tested += 1
    print("Masked cuts and uncancelled requests", tested, requests)


def benchmark():
    """Compare the same unmasked t row before computing any interval masks."""
    intervals = splits = 0
    for b in range(5, 14):
        depth = (b+6)//2
        k = 3 if b <= 10 else 4
        timings = []
        for _ in range(5 if b <= 10 else 1):
            before = process_time()
            series, calls, table = hybrid(b, depth, 29, 32, k)
            timings.append(process_time()-before)
        old = []
        if b <= 8:
            for method in (scalar_series, shifted_queries):
                before = process_time()
                result = method(b, depth, 29, 32)
                old.append(round(process_time()-before, 6))
                assert (result[0] if method == scalar_series else result) == series
            for split in range(1, min(5, depth)):
                assert hybrid(b, depth, 29, 32, split)[0] == series
                splits += 1
        before = process_time()
        raw = [len(direct(1+(h << (b+3)))) % 2 for h in range(30)]
        direct_cost = process_time()-before
        assert substitute(series, 30) == sum(bit << h for h, bit in enumerate(raw))
        labels = raw[2::3]
        for hi in range(1, 11):
            for lo in range(hi):
                assert interval(series, lo, hi) == sum(labels[lo:hi]) % 2
                intervals += 1
        print("m, k, lower rows, upper calls, CPU hybrid, direct and prior", b+3, k, table,
              calls, round(median(timings), 6), round(direct_cost, 6), old)
    print("Intervals, split checks", intervals, splits)

    # Also exercise non-power-of-two weights, smaller depths and nonstandard heights.
    compared = 0
    for b in (4, 5, 6):
        for depth in (2, 3, 4):
            for height in (7, 13, 29):
                for weight in (1, 5, 24, 30):
                    result = hybrid(b, depth, height, weight, min(2, depth-1))[0]
                    assert result == shifted_queries(b, depth, height, weight)
                    compared += 1
    print("Additional whole row comparisons", compared)


# Non-axis points in the four highest potentially active shifts, checked by progression().
EXCEPTIONS = (32768, 20480000, 78675968, 524288, 8388608, 134217728)


def high_count(end):
    """Number of toggles left after the six cancellations on labels below end."""
    last = isqrt(max(0, (3*end-1)//2))
    return last - last//3 - sum(h < 3*end for h in EXCEPTIONS)


def archive():
    progression()
    assert EXPONENT == 332_192_807 and COUNT == 1 << 26
    b = EXPONENT-3
    depth = (b+28)//2
    j = (b-1)//3
    assert j % 2 == 0 and 3*j+1 <= b
    assert b+28 == 2*depth
    print("Shifts below cutoff, wide branch j, minimum split length exponent",
          (depth-7)//2, j, depth)
    labels = {2*(x*x-1)//3 for x in range(1, 1+isqrt((3*COUNT-1)//2)) if x % 3}
    removed = {(h-2)//3 for h in EXCEPTIONS}
    assert len(labels) == 6689 and len(removed) == 6 and removed < labels
    assert high_count(COUNT) == len(labels-removed) == 6683
    trial = MASK.read_bytes()
    clean = cm_mask()
    assert sum((trial[t//8] >> (t % 8)) & 1 for t in labels) == 515
    assert all(not (clean[t//8] >> (t % 8)) & 1 for t in labels)
    select = selector(clean)
    size = schedule(ELIGIBLE, 23, 1)[0]
    for lo, hi in ((0, select(size-1)+1), (select(ELIGIBLE-size), COUNT), (0, COUNT)):
        count = high_count(hi)-high_count(lo)
        assert count == sum(lo <= t < hi for t in labels-removed)
        print("Interval, high toggles, high XOR", lo, hi, count, count % 2)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    identities()
    check_requests()
    benchmark()
    archive()
    print("Total CPU seconds", round(process_time()-start, 4))

