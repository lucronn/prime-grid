"""Adaptive nonnegative moment tree for the guarded prime-marker row."""

from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm, prod
from operator import xor

from prime_cache_edges import actual_points
from prime_scalar_intervals import floor_masks
from structure import primes_through


MOD = 1 << 61
THRESHOLD = 1 << 21
ZERO = (0, 0, 0)


def moments(slots):
    return len(slots) % MOD, sum(slots) % MOD, sum(i*i for i in slots) % MOD


def subtract(parent, child):
    return tuple((p-c) % MOD for p, c in zip(parent, child))


def resolve(values, terminal=False, pairs=True):
    """Return parity toggles, or None when another query is required."""
    count, total, squares = values
    if not count:
        return ()
    if count == 1:
        return (total,)
    if not pairs:
        return None
    if count == 2:
        spread = isqrt(2*squares-total*total)
        assert spread*spread == 2*squares-total*total
        return (total-spread)//2, (total+spread)//2
    if count > THRESHOLD:
        if not terminal:
            return None
        if count % 2 == 0:
            return ()
        return (total*pow(count, -1, MOD) % MOD,)
    average, remainder = divmod(total, count)
    if remainder or (squares-count*average**2) % MOD:
        return None
    return (average,) if count % 2 else ()


def key(x, use_exponent):
    return (x*x-1)//24 if use_exponent else x//2


def read_tree(points, limit, use_exponent, stats, pairs=True, first=1, second_axis=None):
    """Query supplied rows by prefix. The cost of acquiring a prefix is separate."""
    source = []
    for i, x, y in points:
        address = key(x, use_exponent)
        if second_axis is not None:
            width = 1 << (second_axis-1)
            address = address % width + width*(y//2)
        source.append((address, i, x))
    answer = 0
    groups = defaultdict(list)
    for value, slot, x in source:
        groups[value % (1 << (first-1))].append((value, slot, x))
    pending = [(first, group, moments([i for _, i, _ in group])) for group in groups.values()]
    stats["queries"] += 1 << (first-1)
    while pending:
        b, group, values = pending.pop()
        output = resolve(values, b == limit, pairs)
        if output is not None:
            stats["stopped", min(3, len(group))] += 1
            for i in output:
                answer ^= 1 << i
            continue
        if b == limit:
            stats["unresolved terminal"] += 1
            # The physical algorithm aborts here. Finish the panel for cost comparison.
            for _, i, _ in group:
                answer ^= 1 << i
            continue
        if second_axis is not None and b >= second_axis:
            stats["additional requests"] += 1
            if b == second_axis:
                stats["fallbacks"] += 1
                stats["one x"] += len({x for _, _, x in group}) == 1
        lower = [point for point in group if not (point[0] >> (b-1)) & 1]
        upper = [point for point in group if (point[0] >> (b-1)) & 1]
        child = moments([i for _, i, _ in lower])
        other = subtract(values, child)
        assert other == moments([i for _, i, _ in upper])
        pending.extend(((b+1, lower, child), (b+1, upper, other)))
        stats["queries"] += 1
        stats["derived siblings"] += 1
    return answer


def matching_parents(points, seen, stats, use_exponent):
    for b in range(1, 7):
        size = 1 << (b-1)
        by_key = defaultdict(list)
        for i, x, _ in points:
            free, low = divmod(key(x, use_exponent), size)
            by_key[low].append((free, i))
        for low, group in by_key.items():
            parent = moments([i for _, i in group])
            branch = moments([i for u, i in group if u & 1])
            lookup = use_exponent, b, low, parent
            if seen.setdefault(lookup, branch) != branch:
                stats["parent ambiguity", use_exponent] += 1
                if parent[0] >= 3 and resolve(parent) is None:
                    stats["ambiguous required split", use_exponent] += 1


def panels():
    for length in (3, 7, 15):
        for j in range(3, 9):
            step = 96 << j
            for anchor in range(31, step, 96):
                yield length, step, anchor
        wheel = lcm(96, prod(primes_through(length+1)))
        for multiple in (1, 5, 11, 17):
            step = wheel*multiple
            count = 0
            for anchor in range(31, step, 96):
                if anchor <= length**2 or gcd(anchor, wheel) != 1:
                    continue
                yield length, step, anchor
                count += 1
                if count == 16:
                    break


def comparisons():
    stats = Counter()
    trials = defaultdict(Counter)
    seen = {}
    for length, step, anchor in panels():
        points = actual_points([anchor+i*step for i in range(length)])
        reference = reduce(xor, (1 << i for i, _, _ in points), 0)
        assert reference == reduce(xor, floor_masks(anchor, step, length).values(), 0)
        stats["rows"] += 1
        stats["labels"] += length
        stats["representations"] += len(points)
        for exponent in (False, True):
            matching_parents(points, seen, stats, exponent)
            for pairs in (False, True):
                result = read_tree(points, 12, exponent, trials[exponent, pairs], pairs)
                assert result == reference
        assert read_tree(points, 12, True, trials["frontier 4"], first=4) == reference
    print("norm panel", dict(stats))
    for scheme, counts in trials.items():
        print("tree", scheme, dict(counts))
    assert all(stats["ambiguous required split", mode] for mode in (False, True))


def leaves():
    stats = Counter()
    for count in range(6):
        for row in combinations_with_replacement(range(7), count):
            output = resolve(moments(row))
            assert (output is not None) == (count <= 2 or len(set(row)) <= 1)
            if output is not None:
                assert reduce(xor, (1 << i for i in row), 0) == reduce(xor, (1 << i for i in output), 0)
            stats["moment cases"] += 1
    for pair in combinations_with_replacement(range(15), 2):
        assert resolve(moments(pair)) == pair
        stats["pairs"] += 1
    for left, right in (((0, 3, 3), (1, 1, 4)), ((0, 4, 5), (1, 2, 6))):
        assert moments(left) == moments(right)
        assert resolve(moments(left)) is None
        assert reduce(xor, (1 << i for i in left)) != reduce(xor, (1 << i for i in right))
    maximum = THRESHOLD-2
    assert THRESHOLD*maximum**2//4 < MOD
    for count in (THRESHOLD-1, THRESHOLD, THRESHOLD+1, MOD-1):
        values = count, count*maximum % MOD, count*maximum**2 % MOD
        want = (maximum,) if count % 2 else ()
        assert resolve(values, True) == want
        assert (resolve(values) is None) == (count > THRESHOLD)
    repeated = [(0, 1, 3), (1, 1, 7), (3, 1, 9)]
    stats["synthetic repeated"] = read_tree(repeated, 5, False, stats)
    assert stats["unresolved terminal"] == 1
    assert resolve((MOD % MOD, 1, 1)) == ()
    print("leaf checks", dict(stats))


def operands(stride, length):
    """Use the full two clips with normalized exponents below length*stride."""
    full = length*stride
    left = [(x*x-1)//24 for x in range(1, isqrt(24*full)+1, 2) if x % 3]
    right = [(y*y-9)//32 for y in range(3, isqrt(32*full+9)+1, 2)
             if y % 16 in (3, 13) and (y*y-9)//32 < full]
    assert max(left) < full and max(right) < full
    return left, right


def reductions(stride, address, length, left, right, scale, stats):
    """Multiply each shortened pair and reduce by (Z^short−1)^3."""
    short = stride//scale
    left_groups, right_groups = defaultdict(list), defaultdict(list)
    for e in left:
        left_groups[e % scale].append(e//scale)
    for f in right:
        right_groups[f % scale].append(f//scale)
    results = {}
    for a in range(scale):
        c = (address-a) % scale
        offset = (address-a-c)//scale
        correction, residue = divmod(offset, short)
        assert correction in (-1, 0)
        coeff = [0]*(2*length+1)
        operands_sum = []
        for u in left_groups[a]:
            for v in right_groups[c]:
                turn, rem = divmod(u+v, short)
                if rem == residue:
                    coeff[turn] += 1
                    first = (u-offset+short-1)//short
                    second = v//short
                    assert first+second == turn-correction
                    operands_sum.append(first+second)
        for t in range(len(coeff)-1, 2, -1):
            coeff[t-3] += coeff[t]
            coeff[t-2] -= 3*coeff[t]
            coeff[t-1] += 3*coeff[t]
        h0, h1, h2 = coeff[:3]
        count = h0+h1+h2
        total = h1+2*h2
        squares = h1+4*h2
        result = count, total-correction*count, squares-2*correction*total+count*correction**2
        assert result == moments(operands_sum)
        stats["negative address"] += correction < 0
        stats["missing carry errors"] += total != result[1]
        stats["cycle-only errors"] += any(result[1:])
        stats["bins"] += 1
        results[a] = result
    return results


def guarded_products():
    stats = Counter()
    for length in (3, 7, 15):
        samples = Counter()
        for j in range(3, 13):
            stride = 1 << j
            left, right = operands(stride, length)
            population = defaultdict(list)
            for e in left:
                for f in right:
                    turn, residue = divmod(e+f, stride)
                    population[residue].append((e, f, turn))
            long_left, long_right = operands(stride, 2*length)
            forbidden = {(e+f) % stride for e in long_left for f in long_right
                         if length*stride <= e+f < 2*length*stride}
            for address in range(stride):
                actual = population[address]
                if not any(i < length for _, _, i in actual):
                    continue
                # Every representation below 2*l is checked, including outside the clips.
                passed = address not in forbidden
                if samples[passed] >= 8:
                    continue
                high = actual_points([31+96*(address+i*stride) for i in range(length, 2*length)])
                assert passed == (not high)
                samples[passed] += 1
                if not passed:
                    stats["high within clips"] += any(i >= length for _, _, i in actual)
                    stats["last diagonal alone"] += any(i == 2*length-1 for _, _, i in actual) and all(
                        i < length or i == 2*length-1 for _, _, i in actual)
                low = actual_points([31+96*(address+i*stride) for i in range(length)])
                for depth in range(j+1):
                    scale = 1 << depth
                    truth = defaultdict(list)
                    for i, x, _ in low:
                        truth[((x*x-1)//24) % scale].append(i)
                    result = reductions(stride, address, length, left, right, scale, stats)
                    exact = all(value == moments(truth[a]) for a, value in result.items())
                    assert exact == all(i < length for _, _, i in actual)
                    if passed:
                        assert exact
                    else:
                        stats["rejected mismatches"] += not exact
            if min(samples[True], samples[False]) == 8:
                break
        print("guard samples", length, dict(samples), "last stride", stride)
    print("shortened products", dict(stats))
    assert stats["missing carry errors"] and stats["rejected mismatches"]


if __name__ == "__main__":
    leaves()
    comparisons()
    guarded_products()
