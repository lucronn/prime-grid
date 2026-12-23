"""Local spacing of repeated copies of the 13-prime line and its neighbors."""

from bisect import bisect_left
from itertools import count, product
from math import gcd, prod

from prime_thirteen_compatibility import CENTER, GRID, STEP, original, residues, witness
from structure import primes_through


SPAN = max(GRID) - min(GRID)
LIMIT = 13 * 35
LINE = {r * STEP for r in range(-6, 7)}
TRIPLETS = {(r - 7) * STEP + 4 for r in (2, 3, 4, 7, 8, 9)}


def check_small():
    # The first central prime is at most six larger than the least mark.
    primes = set(primes_through(LIMIT + 6 + 12 * STEP))
    assert not any(all(n + i * STEP in primes for i in range(13))
                   for n in range(2, LIMIT + 7))


def certificate(marks):
    """Construct and directly test a CRT witness using all necessary primes."""
    choices = {p: residues(marks, p) for p in primes_through(len(marks))}
    assert all(choices.values())
    center, period = witness(choices)
    if center + min(marks) <= len(marks):
        center += ((len(marks) - min(marks) - center) // period + 1) * period
    assert all(center + z > len(marks) and gcd(center + z, period) == 1 for z in marks)
    return center, period


def orientations(marks):
    for down, right in product((1, -1), repeat=2):
        offsets = {down * (GRID[z][0] - 7) * STEP + right * GRID[z][1] for z in marks}
        blocked = [p for p in primes_through(len(offsets)) if not residues(offsets, p)]
        print("Axis signs", down, right, "blocked by", blocked)
        assert bool(blocked) == (down != right)


def pair_gaps(first, second, bound):
    """Constrain the second center relative to the first. Include both orders."""
    rules = {}
    for p in primes_through(len(first) + len(second)):
        left, right = residues(first, p), residues(second, p)
        steps = {(b - a) % p for a in left for b in right}
        if len(steps) < p:
            rules[p] = steps
    fixed = {p: choices for p, choices in rules.items() if len(choices) == 1}
    start, period = witness(fixed)
    print("Pair gap", start, "mod", period, "other constraints",
          {p: sorted(d) for p, d in rules.items() if len(d) > 1})
    gaps = [d for d in range(start - (start + bound) // period * period, bound + 1, period)
            if all(d % p in allowed for p, allowed in rules.items())]
    frame_gaps = {x - y for x in GRID for y in GRID}
    assert all(abs(d) <= bound for d in frame_gaps)
    assert not frame_gaps.intersection(gaps).difference({0})
    assert (0 in gaps) == (first == second)
    assert not {x - y for x in first for y in second}.intersection(gaps).difference({0})
    for order in (-1, 1):
        closest = min(order * d for d in gaps if order * d > SPAN)
        inner = sorted(order * d for d in gaps if 0 < order * d <= SPAN)
        print("Order", order, "within span", inner, "first beyond", closest)
        for distance in inner + [closest]:
            union = first | {order * distance + z for z in second}
            assert len(union) == 2 * len(first)
            certificate(union)
    return set(gaps)


def pack(marks):
    """All centers in one span, normalized to the leftmost copy at zero."""
    variants = {1: marks, -1: {-z for z in marks}}
    same = pair_gaps(marks, marks, 2 * SPAN)
    turned = pair_gaps(marks, variants[-1], 2 * SPAN)

    def compatible(gap, left, right):
        return gap in same if left == right else left * gap in turned

    def extend(group, required):
        first = group[0][1]
        for direction in variants:
            for d in sorted(same if first == direction else {first * g for g in turned}):
                if not group[-1][0] < d <= SPAN:
                    continue
                if not all(compatible(d - offset, sign, direction) for offset, sign in group):
                    continue
                larger = required | {d + z for z in variants[direction]}
                bad = [p for p in primes_through(len(larger)) if not residues(larger, p)]
                extra = group + [(d, direction)]
                print("Placement", extra, "blocked by", bad)
                if not bad:
                    certificate(larger)
                    yield extra
                    yield from extend(extra, larger)

    groups = [g for sign, shape in variants.items() for g in extend([(0, sign)], shape)]
    print("Group counts", {k: sum(len(g) == k for g in groups)
                           for k in range(2, max(map(len, groups)) + 1)})


def step_rules(marks):
    """At each prime intersect cyclic rotations of the allowed center bits."""
    rules = {k: {} for k in range(2, 14)}
    for p in primes_through(13 * len(marks)):
        allowed = sum(1 << a for a in residues(marks, p))
        twice = allowed | (allowed << p)
        possible = [allowed] * p
        for k in rules:
            for gap in range(p):
                possible[gap] &= twice >> ((k - 1) * gap % p)
            if not all(possible):
                valid = {i for i, starts in enumerate(possible) if starts}
                assert 0 in valid
                rules[k][p] = valid
    return rules


def split_rules(free):
    """Balance the number of residues in two CRT lists. Leave a short tail."""
    selected = []
    length = 1
    # One inverse-density interval suggests a useful list size only.
    # The subsequent search has no assumed upper limit on the first gap.
    target = prod(p / len(allowed) for p, allowed in free)
    period = 1
    for p, allowed in free:
        if period >= target * 10 or length * len(allowed) > 4_000_000_000:
            break
        selected.append((p, allowed))
        period *= p
        length *= len(allowed)
    return period, selected, free[len(selected):]


def crt_lists(factor, period, selected):
    """Each pair of entries adds to one permitted multiplier modulo period."""
    a, b = [0], [0]
    for p, allowed in sorted(selected, key=lambda rule: -len(rule[1])):
        if len(a) > len(b):
            a, b = b, a
        partial = period // p
        basis = partial * pow(partial * factor, -1, p)
        terms = [(value * basis) % period for value in allowed]
        a = [(x + y) % period for x in a for y in terms]
    if len(a) > len(b):
        a, b = b, a
    return a, sorted(b)


def least_step(rules, minimum=1):
    forced = [p for p, allowed in rules.items() if allowed == {0}]
    factor = prod(forced)
    free = sorted(((p, r) for p, r in rules.items() if len(r) > 1),
                  key=lambda item: len(item[1]) / item[0])
    period, selected, tail = split_rules(free)
    left, right = crt_lists(factor, period, selected)
    lower = (minimum + factor - 1) // factor
    # Visit one full period at a time, shortening the range as we find
    # smaller witnesses. Every residue of the second list occurs once.
    tested = 0
    for base in count(lower, period):
        best = base + period
        for x in left:
            start = (base - x) % period
            idx = bisect_left(right, start)
            for i in range(idx, idx + len(right)):
                y = right[i % len(right)]
                candidate = base + (y - start) % period
                if candidate >= best:
                    break
                tested += 1
                gap = factor * candidate
                if all(gap % p in r for p, r in tail):
                    best = candidate
                    break
        if best < base + period:
            return best * factor, forced, tested


def progressions(marks):
    for k, rules in step_rules(marks).items():
        gap, forced, tested = least_step(rules)
        sites = {i * gap + z for i in range(k) for z in marks}
        certificate(sites)
        outside = gap
        if len(marks) == 35 and gap <= SPAN:
            outside = least_step(rules, SPAN + 1)[0]
            certificate({i * outside + z for i in range(k) for z in marks})
        print("Marks", len(marks), "copies", k, "step", gap, "sites", len(sites),
              "outside", outside if len(marks) == 35 else "-", "forced", forced,
              "multiplier", gap // prod(forced), "tested", tested)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check_small()
    saved = original()
    assert LINE | TRIPLETS <= saved and CENTER == 15_113_803
    orientations(saved)
    pack(saved)
    for shape in (LINE, LINE | TRIPLETS, saved):
        progressions(shape)
