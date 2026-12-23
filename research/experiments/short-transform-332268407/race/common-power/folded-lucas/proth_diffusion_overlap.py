"""Binary coefficients of the leading Artin-Hasse product with bounded overlaps."""

from collections import Counter
from functools import cache, lru_cache
from itertools import combinations, permutations, product
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_slope import known_point
from proth_eta import EXPONENT
from proth_eta_paths import substitute


def times(a, b):
    return multiply(a, b, a.bit_length() + b.bit_length())


def block_factor(degree, block):
    # Every vertex in an isolated transitive block has the same mark.
    if degree == 0:
        return 1
    return (1 << ((4 * degree - 3) * block)) ^ (1 << (4 * degree * block))


@cache
def graph_cost(counts):
    """Bit z^j counts choices of marks and simple edges with cost j mod two."""
    if not any(counts):
        return 1
    block = 1 << len(counts).bit_length()
    for degree, count in enumerate(counts, 1):
        if count >= block:
            rest = list(counts)
            rest[degree - 1] -= block
            return times(block_factor(degree, block), graph_cost(tuple(rest)))

    # Delete a labeled vertex. Only odd binomial multiplicities survive.
    counts = list(counts)
    degree = next(i for i, count in enumerate(counts, 1) if count)
    counts[degree - 1] -= 1
    choices = [[k for k in range(min(degree, count) + 1) if k & count == k]
               for count in counts]
    parity = 0
    for neighbors in product(*choices):
        edges = sum(neighbors)
        mark = degree - edges
        if mark not in (0, 1):
            continue
        rest = tuple(n - lost + gained for n, lost, gained in
                     zip(counts, neighbors, neighbors[1:] + (0,)))
        parity ^= graph_cost(rest) << (8 * edges + mark)
    return parity


def denominator(cap, block):
    """Principal minors of the scalar one-bit carry matrix, with Frobenius."""
    matrix = [[block_factor(1 + 2*k - c, block) if 0 <= 1 + 2*k - c <= cap else 0
               for k in range(cap)] for c in range(cap)]
    result = [1]
    for degree in range(1, cap + 1):
        minor_sum = 0
        for rows in combinations(range(cap), degree):
            for columns in permutations(rows):
                term = 1
                for i, j in zip(rows, columns):
                    term = times(term, matrix[i][j])
                minor_sum ^= term
        result.append(minor_sum)
    return result


def dilation(width):
    """Square a polynomial over F2 using successively smaller groups of bits."""
    masks = []
    stride = 1 << (width.bit_length() - 1)
    while stride:
        repeats = (width + stride - 1) // stride
        masks.append((stride, ((1 << (2*repeats*stride)) - 1) // ((1 << stride) + 1)))
        stride >>= 1

    @lru_cache(maxsize=2048)
    def square(bits):
        for stride, mask in masks:
            bits = (bits | (bits << stride)) & mask
        return bits
    return square


def rational_steps(denom, width):
    """Reverse the two binary sections of 1/denom. Pack the offset rows."""
    cap = len(denom) - 1
    mask = (1 << width) - 1
    square = dilation(width)
    shifts = [tuple(monomials(entry)) for entry in denom]
    transitions = [[(old, 2*old + tau - p, offsets)
                    for old in range(cap) for p, offsets in enumerate(shifts)
                    if 0 <= 2*old + tau - p < cap] for tau in range(2)]

    @lru_cache(maxsize=4096)
    def step(vector, tau):
        rows = [square((vector >> (i * width)) & mask) for i in range(cap)]
        advanced = [0] * cap
        for old, new, offsets in transitions[tau]:
            if rows[old]:
                for offset in offsets:
                    advanced[new] ^= (rows[old] << 1) >> offset
        # The zero-bit branch drops one more position in each row.
        return tuple(sum(((row >> (1-beta)) & mask) << (i * width)
                         for i, row in enumerate(advanced)) for beta in (0, 1))
    return step


def reversed_edges(cap, bit, outgoing, limit):
    for incoming in range(cap):
        degree = bit + 2*outgoing - incoming
        if 0 <= degree <= limit:
            yield incoming, degree


def increment(counts, degree):
    if not degree:
        return counts
    updated = list(counts)
    updated[degree - 1] += 1
    return tuple(updated)


def low_paths(cap, carry, low, n, step, stats):
    states = {(carry, (0,) * cap, 0): 1}
    for i in reversed(range(low)):
        tau = (n >> i) & 1
        limit = cap if i >= 4 else int(i != 0)
        edges = [[list(reversed_edges(cap, 1 - beta, c, limit))
                  for beta in (0, 1)] for c in range(cap)]
        new = {}
        for (outgoing, counts, marks), vector in states.items():
            if not vector:
                continue
            for beta, value in enumerate(step(vector, tau)):
                if not value:
                    continue
                for incoming, degree in edges[outgoing][beta]:
                    # Positions 0..3 together sum to at most 14, hence no carry.
                    if i <= 4 and incoming:
                        continue
                    if i >= 4:
                        key = incoming, increment(counts, degree), marks
                    else:
                        key = incoming, counts, marks + degree
                    new[key] = new.get(key, 0) ^ value
        states = new
        stats["peak"] = max(stats["peak"], len(states))
    return states


def reverse_product(vector, polynomial):
    """Represent the functional p -> dot(vector, polynomial * p)."""
    result = 0
    for power in monomials(polynomial):
        result ^= vector >> power
    return result


def reduce_counts(counts, block, vector):
    # Strip powers of transitive blocks only after reading all bits of r.
    residual = []
    for degree, count in enumerate(counts, 1):
        groups, remainder = divmod(count, block)
        residual.append(remainder)
        for shift in monomials(groups):
            vector = reverse_product(vector, block_factor(degree, block << shift))
    return tuple(residual), vector


def ones_step(states, cap, block):
    new = {}
    for (incoming, counts), vector in states.items():
        for outgoing in range(cap):
            degree = 1 + 2*outgoing - incoming
            if 0 <= degree <= cap:
                reduced, value = reduce_counts(increment(counts, degree), block, vector)
                key = outgoing, reduced
                new[key] = new.get(key, 0) ^ value
    return new


def boundary_states(depth, cap, high, offset, stats):
    block = 1 << cap.bit_length()
    bound = offset - 1 + 4*cap*(depth + high)
    low = max(4, bound.bit_length())
    low += (depth - low) % block
    assert depth >= low and offset > 0
    n = (depth - low) // block
    denom = denominator(cap, block)
    width = (offset + 4*cap*(low + high + block*(cap-1))
             + max(entry.bit_length() for entry in denom))
    stats.update(low=low, blocks=n, width=width, peak=0)
    step = rational_steps(denom, width)
    mask = (1 << width) - 1
    powers = [{} for _ in range(cap)]
    for carry in range(cap):
        for (initial, counts, marks), vector in low_paths(cap, carry, low, n, step, stats).items():
            if initial or not vector:
                continue
            for i in range(cap):
                row = (vector >> (width * i)) & mask
                if not row:
                    continue
                reduced, value = reduce_counts(counts, block, row >> (marks + offset - 1))
                key = carry, reduced
                for k in range(i+1):
                    part = reverse_product(value, denom[i-k])
                    powers[k][key] = powers[k].get(key, 0) ^ part

    # Horner evaluation of the numerator in T_1^block.
    combined = powers.pop()
    while powers:
        for _ in range(block):
            combined = ones_step(combined, cap, block)
        for key, value in powers.pop().items():
            combined[key] = combined.get(key, 0) ^ value
    result = [[] for _ in range(cap)]
    for (carry, counts), value in combined.items():
        if value:
            result[carry].append((counts, value))
    stats["boundary"] = sum(map(len, result))
    return result


def section(depth, cap, high, offset=3, stats=None):
    """Return the binary series through u=2^high, with bit zero unused."""
    if stats is None:
        stats = {}
    boundary = boundary_states(depth, cap, high, offset, stats)

    @cache
    def collect(length, outgoing, counts):
        result = 0
        if length == 0:
            for residual, value in boundary[outgoing]:
                histogram = tuple(a+b for a, b in zip(counts, residual))
                result ^= (value & graph_cost(histogram)).bit_count() % 2
            return result
        for bit in (0, 1):
            for incoming, degree in reversed_edges(cap, bit, outgoing, cap):
                part = collect(length-1, incoming, increment(counts, degree))
                result ^= part << (bit << (length-1))
        return result

    answer = collect(high, 0, (0,) * cap) << 1
    stats["suffixes"] = collect.cache_info().currsize
    collect.cache_clear()
    return answer


def fast_substitute(series, high):
    """Binary even/odd recursion for t(q) substitution through h < 2^high."""
    size = 1 << high
    data = bin((series & ((1 << size)-1)) | (1 << size))[3:][::-1]
    squares = [dilation(1 << i) for i in range(high)]

    @lru_cache(maxsize=512)
    def recurse(bits):
        n = len(bits)
        if n <= 8:
            return substitute(int(bits[::-1], 2), n)
        square = squares[n.bit_length() - 2]
        even = square(recurse(bits[::2]))
        odd = square(recurse(bits[1::2]))
        for s in range(1, isqrt(n-1)+1, 2):
            even ^= odd << (s*s)
        return even & ((1 << n) - 1)

    result = recurse(data)
    recurse.cache_clear()
    return result


def validate():
    from proth_diffusion_regular import direct_graphs, split
    from proth_diffusion_ghost import leading_counts

    for cap in (2, 3):
        for depth in (8, 9, 10):
            start = process_time()
            brute = direct_graphs(depth, 1, cap)
            middle = process_time()
            fast = section(depth, cap, 0) >> 1
            end = process_time()
            assert fast == brute
            print("Cap, depth, parity, direct and compressed CPU seconds",
                  cap, depth, fast, round(middle-start, 6), round(end-middle, 6))
    checks = 0
    for depth in (12, 17, 30, 87):
        reference = leading_counts(depth, 6)
        values = section(depth, 1, 6)
        for u in range(1, 65):
            assert (values >> u) & 1 == reference[(u-1).bit_count()] % 2
            checks += 1
    print("Disjoint position comparisons", checks)
    checks = 0
    for cap in (2, 3):
        for depth in (12, 17, 26, 39, 87):
            values = section(depth, cap, 5)
            for u in (1, 2, 5, 21, 29, 32):
                assert (values >> u) & 1 == sum(split(depth, u, cap, 8)) % 2
                checks += 1
    print("Independent carry comparisons", checks)
    for cap in (2, 3):
        values = section(87, cap, 11)
        assert substitute(values, 2048) == fast_substitute(values, 11)
        bits = [(values >> u) & 1 for u in (5, 21, 29)]
        assert sum(bits) % 2 == 1
        print("Prime control, cap and bits", cap, bits)
    assert known_point(93, 29) == (525975762176665, 102720916647412)
    assert [u for u in range(30) if substitute(1 << u, 30) >> 29] == [5, 21, 29]


def target(high=18):
    from proth_diffusion_walk import selected, walk_mask

    votes = []
    for cap in (2, 3):
        stats = {}
        start = process_time()
        raw = section(EXPONENT - 6, cap, high, stats=stats)
        bits = [(raw >> u) & 1 for u in (5, 21, 29)]
        elapsed = process_time() - start
        votes.append(fast_substitute(raw, high))
        assert (votes[-1] >> 29) & 1 == sum(bits) % 2
        assert (votes[-1] & ((1 << 2048) - 1)) == substitute(raw & ((1 << 2048)-1), 2048)
        print("Cap, bits, stats, extraction CPU, total including substitution and check",
              cap, bits, stats, round(elapsed, 4), round(process_time()-start, 4), flush=True)
    mask = walk_mask()
    count = int.from_bytes(mask, "little").bit_count()
    assert selected(mask, 9) and count == 4_798_646
    pairs = Counter(tuple((vote >> h) & 1 for vote in votes)
                    for h in range(2, 1 << high, 3) if selected(mask, h//3))
    assert len(pairs) == 4
    print("Eligible through", (1 << high)-1, "counts", sorted(pairs.items()), "total", sum(pairs.values()))
    print("Upper limit on any cell's density relative to all eligible", count/min(pairs.values()))


if __name__ == "__main__":
    start = process_time()
    ctx.threads = 1
    validate()
    target()
    print("CPU seconds", round(process_time()-start, 4))

