"""Equal size and exact angular sum with different hit status on the surviving grid."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import prod
from time import process_time

import numpy as np
from flint import ctx

from grid_eisenstein_angles import parameters
from grid_eisenstein_monomial import four
from grid_eisenstein_validate import SOURCE, WITNESS_DIGEST

HIT_CAP = 11
ANCHORS = 12
BLOCK = 21


def load_grid():
    _, split, _, _, _ = parameters()
    split = split.tolist()
    records = np.memmap(SOURCE, mode="r", dtype="<u4").reshape(-1, 3)
    assert sha256(records).hexdigest() == WITNESS_DIGEST
    a, b, _ = records.T
    words = np.unique((a.astype(np.uint64) << 32) | b)
    assert len(words) == 780_641 and len(split) == 3259
    return split, set(words.tolist())


def available(r, s, excluded):
    return [(a, d) for a, b, d in four(r, s) if ((a << 32) | b) not in excluded]


def star(p, smaller, excluded):
    return [point for s in smaller for point in available(p, s, excluded)]


def verify_seed_hits(weights):
    """If a seed hit occurs, force another on each equal-mass opposite side."""
    clauses = [set() for _ in weights]
    identities = 0
    for k in (3, 4):
        previous = {}
        for indexes in combinations(range(len(weights)), k):
            value = sum(weights[i] for i in indexes)
            mask = sum(1 << i for i in indexes)
            for other in previous.get(value, []):
                if mask & other:
                    continue
                identities += 1
                for i in indexes:
                    clauses[i].add(other)
                for i in range(len(weights)):
                    if other >> i & 1:
                        clauses[i].add(mask)
            previous.setdefault(value, []).append(mask)
    clauses = [sorted(group, key=lambda t: (t.bit_count(), t)) for group in clauses]
    seen = set()

    def rule_out(mask):
        if mask in seen:
            return
        seen.add(mask)
        for i, demands in enumerate(clauses):
            if not (mask >> i & 1):
                continue
            for missing in demands:
                if mask & missing:
                    continue
                # Every larger consistent assignment must select at least one
                # of these missing bits. At the cap no extension is possible.
                if mask.bit_count() < HIT_CAP:
                    while missing:
                        bit = missing & -missing
                        missing -= bit
                        rule_out(mask | bit)
                return
        raise AssertionError(f"Unresolved seed assignment {mask}")

    for i in range(len(weights)):
        rule_out(1 << i)
    print("Seed identities, partial assignments ruled out", identities, len(seen))


def signed_seed(points, scale, capacity):
    """Pack all signed choices in bitsets at each count, retaining a traceback."""
    weights = [(a*a*(scale//d)-scale)//6 for a, d in points]
    assert all(6*w == a*a*(scale//d)-scale for w, (a, d) in zip(weights, points))
    verify_seed_hits(weights)
    states = [{0: 1}]
    offset = 0
    for w in weights:
        current = {}
        offset += abs(w)
        for count, row in states[-1].items():
            for sign in (-1, 0, 1):
                k = count+sign
                current[k] = current.get(k, 0) | (row << (abs(w)+sign*w))
        states.append(current)
    for count in range(-capacity, capacity+1):
        low = offset + ((count-2*capacity)*scale+5)//6
        high = offset + (count+2*capacity)*scale//6
        mask = (1 << (high-low+1))-1
        assert low >= 0 and (states[-1][count] >> low) & mask == mask

    def recover(count, centered):
        value, rem = divmod(centered + count*scale, 6)
        assert rem == 0
        bit = offset+value
        answer = []
        for i in reversed(range(len(points))):
            w = weights[i]
            for sign in (0, 1, -1):
                before = bit-abs(w)-sign*w
                if before >= 0 and states[i].get(count-sign, 0) >> before & 1:
                    if sign:
                        answer.append((sign, points[i]))
                    count -= sign
                    bit = before
                    break
            else:
                raise AssertionError("Missing seed predecessor")
        assert bit == count == 0
        return answer

    return recover


def add_prime(points, scale, p, capacity, growth):
    """For each signed cardinality ±growth maximize centered mass per residue."""
    weights = sorted((a*a*(scale//d)-2*scale, (a, d)) for a, d in points)
    cost = 0
    best = {(0, 0): (0, ())}
    # Limit the sum of absolute weights so every choice fits the old radius.
    for i in range(min(20, len(weights))):
        w, point = weights[i//2 if i % 2 == 0 else -1-i//2]
        if cost+abs(w) > 2*capacity*scale:
            break
        cost += abs(w)
        current = best.copy()
        for (count, residue), (value, path) in best.items():
            for sign in (-1, 1):
                key = count+sign, (residue+sign*w) % p
                new_value = value+sign*w
                if key not in current or current[key][0] < new_value:
                    current[key] = new_value, path+((sign, point),)
        best = current
    table = {(k, b): best[k, b] for k in (-growth, growth) for b in range(p)}
    assert all(2*growth*scale <= w <= 2*capacity*scale and w % p == b
               for (_, b), (w, _) in table.items())
    return table


def residue(point, p):
    a, d = point
    assert d % p == 0
    return a*a*pow(d//p, -1, p) % p


def prefix(points, p, target=None):
    """Find a prefix covering all residues or a specified residue at p."""
    mask = (1 << p)-1
    goal = mask if target is None else 1 << target
    reached = 1
    for i, point in enumerate(points, 1):
        shift = residue(point, p)
        reached |= ((reached << shift) & mask) | (reached >> (p-shift))
        if reached & goal == goal:
            return i
    raise AssertionError(f"Insufficient coverage at {p}")


def extend_base(split, excluded):
    core = split[:4]
    scale = prod(core)
    points = [pt for r, s in combinations(core, 2) for pt in available(r, s, excluded)]
    assert len(points) == 23 and scale == 53599
    capacity = 8
    recover = signed_seed(tuple(points), scale, capacity)
    layers = []
    for p in split[4:ANCHORS]:
        rows = star(p, core, excluded)
        # If this is the first star with a hit, balance that hit by earlier rows.
        required = max(1+prefix(rows[:i]+rows[i+1:], p, -residue(pt, p) % p)
                       for i, pt in enumerate(rows))
        assert required <= capacity
        growth = 2 if p == 37 else 5
        scale *= p
        table = add_prime(rows, scale, p, capacity, growth)
        capacity += growth
        layers.append((p, growth, table))
        points.extend(rows)
        core.append(p)
        print("Prime, largest cancellation group, new capacity", p, required, capacity)
    assert capacity == 45 and 1+2*BLOCK <= capacity
    return points, scale, layers, recover


def check_outer(split, excluded):
    max_size = [0, 0]
    total = 0
    for p in split[ANCHORS:]:
        rows = star(p, split[:ANCHORS], excluded)
        total += len(rows)
        first = prefix(rows, p)
        second = prefix(rows[first:], p)
        max_size = [max(max_size[0], first), max(max_size[1], second)]
    assert max(max_size) <= BLOCK
    print("Outside primes, edges to anchors, maximum block sizes",
          len(split)-ANCHORS, total, max_size)

def subset_for(points, p, wanted):
    """Trace a combination on a short list with integer bitsets."""
    history = [1]
    mask = (1 << p)-1
    for point in points:
        shift = residue(point, p)
        row = history[-1]
        history.append(row | ((row << shift) & mask) | (row >> (p-shift)))
    assert history[-1] >> wanted & 1
    answer = []
    for i in reversed(range(len(points))):
        if not (history[i] >> wanted & 1):
            answer.append(points[i])
            wanted = (wanted-residue(points[i], p)) % p
    assert wanted == 0
    return answer


def balance(group, scale, layers, recover):
    count = len(group)
    value = sum(Fraction(a*a, d)-2 for a, d in group)*scale
    assert value.denominator == 1
    value = value.numerator
    plus, minus = list(group), []
    for p, growth, table in reversed(layers):
        change = growth if count >= 0 else -growth
        sign = 1 if value >= 0 else -1
        delta, terms = table[sign*change, (sign*value) % p]
        assert (value-sign*delta) % p == 0
        count -= change
        value = (value-sign*delta)//p
        for coefficient, point in terms:
            (minus if sign*coefficient > 0 else plus).append(point)
    for coefficient, point in recover(count, value):
        (minus if coefficient > 0 else plus).append(point)
    return plus, minus


def examples(split, excluded, scale, layers, recover):
    """Independently check both sides as exact rational sums after traceback."""
    cases = 0
    sizes = []
    for r, s in [(split[0], split[-1]), (split[12], split[93]),
                 (split[-2], split[-1]), (split[1024], split[2048])]:
        for target in available(r, s, excluded):
            group = [target]
            for p in (r, s):
                if p in split[:ANCHORS]:
                    continue
                rows = star(p, split[:ANCHORS], excluded)
                end = prefix(rows, p)
                block = rows[:end]
                if target in block:
                    block = rows[end:end+prefix(rows[end:], p)]
                group.extend(subset_for(block, p, -residue(target, p) % p))
            left, right = balance(group, scale, layers, recover)
            assert target in left and len(left) == len(right)
            assert len(set(left+right)) == len(left)+len(right)
            assert sum(Fraction(a*a, d) for a, d in left) == sum(
                Fraction(a*a, d) for a, d in right)
            cases += 1
            sizes.append(len(left))
    print("Exact rational tracebacks, smallest and largest side", cases, min(sizes), max(sizes))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for coverage verification")
    ctx.threads = 1
    start = process_time()
    split, excluded = load_grid()
    points, scale, layers, recover = extend_base(split, excluded)
    check_outer(split, excluded)
    examples(split, excluded, scale, layers, recover)
    print("Surviving anchor coordinates and product", len(points), scale)
    max_support = 23 + sum(max(len(path) for _, path in table.values())
                           for _, _, table in layers)
    assert max_support == 160
    print("Maximum correction support and side size bound",
          max_support, (max_support+1+2*BLOCK)//2)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
