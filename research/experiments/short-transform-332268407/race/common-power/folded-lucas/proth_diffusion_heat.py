"""Discrete heat diffusion over exact formula choices for the fifth window."""

from collections import Counter
from functools import reduce
from operator import or_
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bands import monomials, rank
from proth_diffusion_bridge import certificates
from proth_diffusion_fifth import FACTORS
from proth_diffusion_jointmask import formal
from proth_diffusion_limit4 import FIXED, base_system, window_forms
from proth_diffusion_recode import (
    TARGET, certified, combine, impose, parity, select, selectors, short_labels,
)
from proth_diffusion_squares import fold, pending, unresolved
from proth_diffusion_wide import EXTRA
from proth_diffusion_windows import (
    codes, expansion, final_rows, index, transition,
)


ADDITIONAL = (
    137, 167, 173, 179, 191, 193, 197, 229, 233, 251, 257, 263, 281, 313, 317, 331, 347,
    349, 389, 397, 409, 449, 461, 487, 523, 541, 547, 563, 571, 577, 587, 613, 659, 661,
    677, 719, 739, 757, 787, 829, 839, 857, 877, 907, 919, 991, 1019, 1031, 1033, 1087,
    1093, 1123, 1151, 1307, 1321, 1427, 1447, 1493, 1559, 1567, 1601, 1657, 1787, 1993,
    2029, 2053, 2081, 2111, 2143, 2203, 2221, 2251, 2311, 2377, 2473, 2593, 2609, 2693,
    2729, 2857, 3019, 3163, 3343, 4261, 4397, 4597, 4649, 4813, 5563, 5689, 5749, 6113,
    6173, 6983, 7283, 7333, 7703, 8263, 8501, 9181, 9431, 9511, 9677, 9871, 11527, 13001,
    13309, 14029, 14437, 14633, 17033, 17317, 17939, 20149, 20357, 23767, 24043, 24443,
    27803, 30059, 31357, 31799, 37549, 38669, 39503, 40231, 40471, 41269, 44971, 46831,
    47251, 47501, 47623, 49627, 53113, 55621, 57853, 60013, 68023, 72661, 76579, 106487,
    107603, 115757, 125539, 126827, 129919, 142607, 152819, 162143, 162907, 182561,
    194581, 197381, 199313, 199687, 210053, 223679, 268267, 295937, 305021, 312601,
    317321, 324217, 332183, 336683, 394879, 429397, 462713, 575479, 905629, 952199,
    995833, 1247417, 1631633, 1657631, 1837961, 2151421, 2161987, 2224447, 2624371,
    2647397, 3413257, 4464157, 5006513, 5532433, 5539409, 5566409, 5919577, 6677459,
    6993517, 7433119, 7927511, 14812123, 14827279, 14952419, 15738253, 22130287,
    25810891, 25936217, 28393877, 33371699, 34004407, 41386777, 49793923, 69009877,
    105860507, 119452111, 125589991, 126930101, 127435123,
)


def reduced(equations, target, labels):
    pivots = sorted(equations, reverse=True)

    def normal(row):
        for bit in pivots:
            if row >> bit & 1:
                row ^= equations[bit]
        return row

    return normal(target), {key: normal(row) for key, row in labels.items()}


def old_solution(groups, bands, equations, target, constant, third, fifth):
    """Force both preceding windows to vanish, and reduce every open fifth label."""
    fixed = equations.copy()
    impose(fixed, (row for key, row in short_labels(64, third).items()
                   if not certified(*key, short=True)))
    fourth = short_labels(256, window_forms(64, bands, groups, 3))
    remaining = pending(fourth, 4, FIXED+EXTRA)
    impose(fixed, (fourth[key] for key in sorted(remaining)))
    assert len(fixed) == 815
    impose(fixed, [constant])
    assert len(fixed) == 815
    unknown = pending(fifth, 5, FIXED+EXTRA)
    t, forms = reduced(fixed, target, {key: fifth[key] for key in unknown})
    assert t and Counter(forms.values()) == {t: 166, 0: 472}
    mask = select(fixed, target)
    assert sum(bool(mask & col) for col in bands.values()) == 147
    print("Fixed family, forced zero and forced one", 472, 166)
    return mask


def affine(target, forms):
    """Solve for one bit of the target. Pack the change from each free choice."""
    pivot = 1 << (target.bit_length()-1)
    used = reduce(or_, forms, target)
    free = [1 << i for i in monomials(used ^ pivot)]
    directions = [v ^ pivot if v & target else v for v in free]

    def column(x):
        return sum(parity(row & x) << j for j, row in enumerate(forms))

    initial = column(pivot)
    moves = [column(d) for d in directions]
    assert rank(moves) == len(free)
    return free, pivot, directions, initial, moves


def realize(equations, pivot, directions, x):
    mask = pivot ^ combine(directions[i] for i in monomials(x))
    for bit in sorted(equations):
        mask ^= parity(mask & equations[bit]) << bit
    return mask


def partition(moves):
    """Collect output bits affected by the same number of independent choices."""
    by_degree = Counter()
    for j in monomials(reduce(or_, moves)):
        by_degree[sum((move >> j) & 1 for move in moves)] |= 1 << j
    return by_degree


def weights(by_degree, p, q):
    """Multiply the heat objective by q**max_degree for exact integer comparison."""
    highest = max(by_degree)
    return [(group, p**d * q**(highest-d)) for d, group in sorted(by_degree.items())]


def descend(x, initial, moves, stages):
    out = initial ^ combine(moves[i] for i in monomials(x))
    evaluations = 0
    best = out.bit_count(), x
    for stage in stages:
        def score(bits):
            if stage is None:
                return bits.bit_count()
            return sum((bits & group).bit_count()*weight for group, weight in stage)

        loss = score(out)
        for _ in range(32):
            evaluations += len(moves)
            neighbor, i = min((score(out ^ move), i) for i, move in enumerate(moves))
            if neighbor >= loss:
                break
            x ^= 1 << i
            out ^= moves[i]
            loss = neighbor
            best = min(best, (out.bit_count(), x))
    return best, evaluations


def systematic(initial, moves, positions):
    """Make a chosen independent set the coordinates of the affine space."""
    cols = moves.copy()
    transform = [1 << i for i in range(len(moves))]
    origin = 0
    chosen = 0
    count = 0
    for j in positions:
        bit = 1 << j
        pivot = next((i for i in range(count, len(cols)) if cols[i] & bit), None)
        if pivot is None:
            continue
        for values in (cols, transform):
            values[count], values[pivot] = values[pivot], values[count]
        if initial & bit:
            initial ^= cols[count]
            origin ^= transform[count]
        for i in range(len(cols)):
            if i != count and cols[i] & bit:
                cols[i] ^= cols[count]
                transform[i] ^= transform[count]
        chosen |= bit
        count += 1
        if count == len(cols):
            break
    assert count == len(cols) and not initial & chosen
    assert len({col & chosen for col in cols}) == len(cols)
    assert all((col & chosen).bit_count() == 1 for col in cols)
    return origin, initial, transform, cols, chosen


def exact_minimum(initial, moves, n, bound):
    """Search small weights on each of two disjoint information sets."""
    from math import comb

    # A witness from an initial search through radius six. Replaying radius
    # five suffices to rule out every solution strictly better than twelve.
    witness = 1997513445916
    image = initial ^ combine(moves[i] for i in monomials(witness))
    assert image.bit_count() == 12
    best = min(bound, (12, witness))
    remaining = (1 << n)-1
    calls = 0
    for _ in range(2):
        origin, offset, transform, cols, chosen = systematic(initial, moves, monomials(remaining))
        remaining ^= chosen
        assert offset == initial ^ combine(moves[i] for i in monomials(origin))
        assert all(col == combine(moves[i] for i in monomials(v))
                   for col, v in zip(cols, transform, strict=True))

        def visit(bits, start, depth, choice):
            nonlocal best, calls
            calls += len(cols)-start
            for i in range(start, len(cols)):
                child = bits ^ cols[i]
                score = child.bit_count()
                if score < best[0]:
                    best = score, choice ^ transform[i]
                if depth > 1:
                    visit(child, i+1, depth-1, choice ^ transform[i])

        calls += 1
        best = min(best, (offset.bit_count(), origin))
        visit(offset, 0, 5, origin)
        print("Basis", chosen.bit_count(), "best", best[0])
    assert calls == 2*sum(comb(len(moves), k) for k in range(6))
    assert best[0] == 12
    print("Patterns checked on two bases", calls)
    return best


def compare_bases(initial, moves, n, best):
    """Retest without a warm start under a different choice of coordinates."""
    seed = Random(20261218)
    times = [0.0]*3
    values = [[], [], []]
    for _ in range(64):
        start = process_time()
        positions = list(range(n))
        seed.shuffle(positions)
        origin, offset, columns, steps, _ = systematic(initial, moves, positions)
        times[0] += process_time()-start
        values[0].append(offset.bit_count())
        start = process_time()
        greedy = descend(0, offset, steps, [None])[0]
        times[1] += process_time()-start
        start = process_time()
        degrees = partition(steps)
        smooth = [weights(degrees, p, q) for p, q in ((1, 2), (3, 4), (7, 8))]
        heat = descend(0, offset, steps, smooth+[None])[0]
        times[2] += process_time()-start
        for i, (cost, choice) in enumerate((greedy, heat), 1):
            x = origin ^ combine(columns[j] for j in monomials(choice))
            assert cost == (initial ^ combine(moves[j] for j in monomials(x))).bit_count()
            values[i].append(cost)
            best = min(best, (cost, x))
    for name, scores, seconds in zip(("Zero", "Greedy", "Heat"), values, times, strict=True):
        print("Shuffled basis", name, "median, best, CPU", median(scores), min(scores),
              round(seconds, 4))
    return best


def experiment(equations, target, labels, reference, baseline):
    t, reduced_labels = reduced(equations, target, labels)
    forms = list(reduced_labels.values())
    assert t and rank(forms) == rank(forms+[t]) == 49
    free, pivot, directions, initial, moves = affine(t, forms)
    assert len(moves) == 48
    previous = sum(bool(bit & reference) << i for i, bit in enumerate(free))
    assert (initial ^ combine(moves[i] for i in monomials(previous))).bit_count() == baseline
    seed = Random(20261217)
    starts = [previous, 0] + [seed.getrandbits(len(moves)) for _ in range(62)]
    degrees = partition(moves)
    smooth = [weights(degrees, p, q) for p, q in ((1, 2), (3, 4), (7, 8))]
    best = baseline, previous
    for name, stages in (("Greedy", [None]), ("Heat", smooth+[None])):
        start = process_time()
        runs = [descend(x, initial, moves, stages) for x in starts]
        seconds = process_time()-start
        values = [result[0] for result, _ in runs]
        best = min(best, min(result for result, _ in runs))
        print(name, "old start, random median and best, overall best, evaluations, CPU seconds",
              values[0], median(values[2:]), min(values[2:]), min(values), sum(n for _, n in runs),
              round(seconds, 4))
    best = compare_bases(initial, moves, len(labels), best)
    if len(labels) == 124:
        assert best[0] == 13
        best = exact_minimum(initial, moves, len(labels), best)
    value, choice = best
    mask = realize(equations, pivot, directions, choice)
    assert mask & target and all(not parity(mask & v) for v in equations.values())
    assert sum(parity(row & mask) for row in labels.values()) == value
    return mask, value


def check(groups, bands, mask, words, fifth, primes):
    """Recompute the winning bit pattern with the two 342-state word matrices."""
    active = {key for key, col in bands.items() if col & mask}
    rows = [sum(1 << index(*state) for state in group) for group in groups]
    values = codes([transition(0), transition(1)], rows, final_rows(active), 5, 64)
    assert values[0] == 0
    assert values == [sum(parity(mask & row) << i for i, row in enumerate(word))
                      for word in words]
    odd = {(2*i+1, c) for c, v in expansion(values).items() for i in monomials(v)}
    assert odd == {key for key, row in fifth.items() if parity(mask & row)}
    labels = dict.fromkeys(odd, 1)
    remaining = unresolved(labels, 5, primes)
    print("Bands, odd labels, folded and pending", len(active), len(odd),
          len(fold(labels, 5)), len(remaining))
    return remaining


def main():
    ctx.threads = 1
    expanded = FACTORS + ADDITIONAL
    assert len(set(expanded)) == 383 and all(fmpz(p).is_prime() for p in expanded)
    certificates()
    groups = selectors()
    bands, raw, equations, constant, third = base_system(64, groups)
    target = raw[TARGET]
    words = window_forms(64, bands, groups, 5)
    fifth = short_labels(1024, words)
    reference = old_solution(groups, bands, equations, target, constant, third, fifth)
    assert (len(equations), len(fifth), len(fold(fifth, 5))) == (767, 7981, 1668)
    for primes, size, baseline in ((FIXED+EXTRA, 459, 125), (expanded, 124, 31)):
        unknown = unresolved(fifth, 5, primes)
        assert len(unknown) == size
        labels = {key: unknown[key] for key in sorted(unknown)}
        print("Primes and labels", len(primes), size)
        best, value = experiment(equations, target, labels, reference, baseline)
        old = check(groups, bands, reference, words, fifth, primes)
        assert len(old) == baseline
        if best != reference:
            remaining = check(groups, bands, best, words, fifth, primes)
            assert len(remaining) == value
            if size == 124:
                active = {key for key, col in bands.items() if col & best}
                heights = {a: tuple(h for (b, h), row in raw.items() if a == b and row & best)
                           for a in (1, 3, 5, 7)}
                assert len(active) == 130 and sum(map(len, heights.values())) == 57
                assert formal(active, heights) == [(3, 0, 1), (28, 0, 7)]
                assert parity(best & constant) == 1
                print("Optimal labels and additive constant", sorted(remaining), 1)


if __name__ == "__main__":
    start = process_time()
    main()
    print("CPU seconds", round(process_time()-start, 4))
