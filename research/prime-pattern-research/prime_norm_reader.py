"""Acquire guarded subtree moments from two unary lists on reduced inputs."""

from collections import Counter
from functools import reduce
from math import gcd
from operator import xor
from time import process_time

from prime_cache_edges import actual_points
from prime_norm_tree import MOD, ZERO, operands, reductions, resolve, subtract


def add(left, right):
    return tuple((a+b) % MOD for a, b in zip(left, right))


def one(turn):
    return 1, turn, turn*turn


def combine(left, right, carry):
    """Cartesian sums of integer turns, recorded without a list of pairs."""
    n, d, q = left
    m, e, t = right
    count = n*m
    total = m*d+n*e
    squares = m*q+n*t+2*d*e
    return count % MOD, (total+carry*count) % MOD, (squares+carry*(2*total+count)) % MOD


def joined(stride, address, left, right, size, prefix, stats, omit=False):
    """Probe one prefix, or form all prefixes at the given size in one pass."""
    first, second = {}, {}
    divisor = gcd(size, stride)
    for index in left:
        if prefix is not None and index % size != prefix:
            continue
        turn, residue = divmod(index, stride)
        key = index % size, residue
        first[key] = add(first.get(key, ZERO), one(turn))
    for index in right:
        if prefix is not None and (address-index-prefix) % divisor:
            continue
        turn, residue = divmod(index, stride)
        second[residue] = add(second.get(residue, ZERO), one(turn))
    stats["unary visits"] += len(left)+len(right)
    stats["input summaries"] += len(first)+len(second)
    stats["peak input summaries"] = max(stats["peak input summaries"], len(first)+len(second))
    out = {}
    for (key, residue), values in first.items():
        target = (address-residue) % stride
        if target in second:
            carry = int(residue > address and not omit)
            block = combine(values, second[target], carry)
            out[key] = add(out.get(key, ZERO), block)
            stats["combined summaries"] += 1
    return out


def reader(anchor, step, length, stats, shared, *, omit=False, check=False):
    stride, address = step//96, (anchor-31)//96
    left, right = operands(stride, length)
    levels = {}
    limit = 12
    if shared:
        size = 1 << (limit-1)
        levels[size] = joined(stride, address, left, right, size, None, stats, omit)
        while size > 1:
            parents = {}
            for child, values in levels[size].items():
                parent = child % (size//2)
                parents[parent] = add(parents.get(parent, ZERO), values)
            size //= 2
            levels[size] = parents
        stats["peak saved nodes"] = max(stats["peak saved nodes"], sum(map(len, levels.values())))
    oracle = {}

    def query(size, prefix):
        stats["queries"] += 1
        if shared:
            reply = levels[size].get(prefix, ZERO)
        else:
            table = joined(stride, address, left, right, size, prefix, stats, omit)
            reply = table.get(prefix, ZERO)
        if check and stride % size == 0:
            if size not in oracle:
                oracle[size] = reductions(stride, address, length, left, right, size, Counter())
            assert reply == oracle[size][prefix]
            stats["shortened checks"] += 1
        return reply

    word = 0
    pending = [(1, 0, query(1, 0))]
    while pending:
        size, prefix, values = pending.pop()
        answer = resolve(values)
        if answer is not None:
            for i in answer:
                word ^= 1 << i
            continue
        if size == 1 << (limit-1):
            stats["incomplete"] += 1
            return None
        child = query(size*2, prefix)
        pending.append((size*2, prefix, child))
        pending.append((size*2, prefix+size, subtract(values, child)))
    return word


def cases():
    for length in (3, 7):
        count = 0
        for j in range(3, 13):
            stride = 1 << j
            left, right = operands(stride, length)
            low = {(e+f) % stride for e in left for f in right if e+f < length*stride}
            left, right = operands(stride, 2*length)
            high = {(e+f) % stride for e in left for f in right if length*stride <= e+f < 2*length*stride}
            for address in sorted(low-high):
                yield 31+96*address, 96*stride, length
                count += 1
                if count == 8:
                    break
            if count == 8:
                break
    for stride, address in ((88, 36), (120, 49), (120, 104), (136, 59),
                            (136, 93), (136, 110), (160, 159), (176, 3)):
        yield 31+96*address, 96*stride, 15


def reference(case):
    anchor, step, length = case
    points = actual_points([anchor+i*step for i in range(length)])
    return reduce(xor, (1 << i for i, _, _ in points), 0)


def compare():
    rows = list(cases())
    assert len(rows) == 24
    start = process_time()
    words = [reference(case) for case in rows]
    print("direct norms", len(rows), process_time()-start)
    for shared in (False, True):
        stats = Counter()
        start = process_time()
        actual = [reader(*case, stats, shared) for case in rows]
        elapsed = process_time()-start
        print("shared", shared, "CPU seconds", elapsed, dict(stats))
        assert actual == words
    stats = Counter()
    for case, expected in zip(rows, words):
        assert reader(*case, stats, True, check=True) == expected
    errors = sum(reader(*case, Counter(), True, omit=True) != expected
                 for case, expected in zip(rows, words))
    assert errors > 0
    print("shortened checks, omitted carry errors", stats["shortened checks"], errors)


if __name__ == "__main__":
    compare()
