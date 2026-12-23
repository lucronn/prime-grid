"""Replay the order of historical Mersenne discoveries after equal screening."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import prod
from time import process_time

from flint import ctx, fmpz_poly
from gmpy2 import powmod
import numpy as np
from sympy.ntheory.primetest import MERSENNE_PRIME_EXPONENTS

from prime_thirteen_directions import STEP
from prime_thirteen_exponents import EXAMPLE, WIDTH, segment


SHALLOW = 4096
DEEP = 8192
OFFSETS = np.array([i * STEP for i in range(-6, 7) if i])
RULES = ("uniform", "original", "double", "contrast", "deeper")


def score_block(p):
    start = p // WIDTH * WIDTH
    low = start - 12 * STEP
    flags = segment(low, start + WIDTH + 12 * STEP)
    pool = np.arange(start + p % 4, start + WIDTH, 4)
    choices = pool[flags[pool - low] != 0]
    sites = set(choices.tolist())
    counts = []
    for scale in (1, 2):
        neighbors = choices[:, None] + scale * OFFSETS
        sites.update(neighbors.ravel().tolist())
        counts.append(flags[neighbors - low].sum(axis=1).tolist())
    return choices.tolist(), counts[0], counts[1], sites


def first_divisor(x):
    # Any divisor in range must be prime since it is below (2x+1)^2.
    # Order x forces 2 to be a quadratic residue, so kx = 0 or 3 mod 4.
    assert 2 * DEEP * x + 1 < (2 * x + 1)**2
    for base in range(0, DEEP, 4):
        for k in (base + 4 - x % 4, base + 4):
            if powmod(2, x, 2 * k * x + 1) == 1:
                return k
    return DEEP + 1


def ranks(scores):
    """Return twice each midrank and tie information for the report at index 0."""
    counts = Counter(scores)
    above = 0
    positions = {}
    for score in sorted(counts, reverse=True):
        positions[score] = 2 * above + counts[score] + 1
        above += counts[score]
    values = [positions[score] for score in scores]
    assert sum(values) == len(scores) * (len(scores) + 1)
    tied = counts[scores[0]]
    higher = (values[0] - tied - 1) // 2
    return values, higher, tied


def lower_tail(panels):
    """Exact independent uniform-label distribution with a per-panel shift."""
    law = fmpz_poly([1])
    observed = 0
    for values in panels:
        low = min(values)
        counts = [0] * (max(values) - low + 1)
        for value in values:
            counts[value - low] += 1
        law *= fmpz_poly(counts)
        observed += values[0] - low
    coeffs = law.coeffs()
    total = prod(map(len, panels))
    assert sum(coeffs) == total
    return Fraction(int(sum(coeffs[:observed + 1])), total)


def report(panels):
    print("Panels, survivors, deeper survivors", len(panels),
          sum(len(rows) for rows in panels), sum(row[-1] for rows in panels for row in rows))
    print("Rule, slots, solo firsts, all firsts, tie-averaged firsts, top quarter, lower tail")
    rank_sets = {}
    for index, rule in enumerate(RULES):
        results = [ranks([row[index] for row in rows]) for rows in panels]
        midranks = [values for values, _, _ in results]
        rank_sets[rule] = midranks
        slots = sum(values[0] for values in midranks) / 2
        top_ties = [tied for _, higher, tied in results if higher == 0]
        firsts = sum(Fraction(1, tied) for tied in top_ties)
        quarter = sum(Fraction(max(0, min(tied, len(values) // 4 - higher)), tied)
                      for values, higher, tied in results)
        # Under the deeper screen the reported prime must pass, so its
        # rank is uniform among deep survivors. Never shuffle it onto a failure.
        tail = float(lower_tail(midranks)) if rule not in ("uniform", "deeper") else None
        print(rule, slots, top_ties.count(1), len(top_ties), float(firsts), float(quarter), tail)
        if rule == "original":
            print("Closest first position, best midrank", min(h + 1 for _, h, _ in results),
                  min(v[0] for v in midranks) / 2)
    delta = [[a - b for a, b in zip(left, right, strict=True)]
             for left, right in zip(rank_sets["original"], rank_sets["double"], strict=True)]
    print("Paired difference and lower tail", sum(v[0] for v in delta) / 2, float(lower_tail(delta)))


def main():
    ctx.threads = 1
    cases = sorted(p for p in MERSENNE_PRIME_EXPONENTS if p > 360_372)
    assert len(cases) == len({p // WIDTH for p in cases}) == 21
    start = process_time()
    blocks = [score_block(p) for p in cases]
    score_time = process_time() - start
    digest = sha256()
    panels = []
    components = []
    screen_time = 0
    for i, (p, (choices, original, double, sites)) in enumerate(zip(cases, blocks, strict=True)):
        start = process_time()
        hits = [first_divisor(x) for x in choices]
        screen_time += process_time() - start
        rows = {}
        for x, a, b, k in zip(choices, original, double, hits, strict=True):
            keep, deep = int(k > SHALLOW), int(k > DEEP)
            digest.update(f"{p},{x},{a},{b},{keep},{deep}\n".encode("ascii"))
            if keep:
                rows[x] = (0, a, b, a - b, deep)
        target = rows.pop(p)
        assert target[-1] == 1
        panels.append([target, *rows.values()])
        merged, separate = [i], []
        for group, used in components:
            if used.isdisjoint(sites):
                separate.append((group, used))
            else:
                merged.extend(group)
                sites.update(used)
        components = separate + [(sorted(merged), sites)]
    print("Number of inputs and digest", sum(len(block[0]) for block in blocks), digest.hexdigest())
    print("Score and screen CPU seconds", score_time, screen_time)
    print("Overlaps", [[cases[i] for i in group] for group, _ in components if len(group) > 1])
    report(panels)
    if len(components) < len(panels):
        report([panels[group[0]] for group, _ in components])

    choices, original, double, _ = score_block(EXAMPLE)
    index = choices.index(EXAMPLE)
    contrast = [a - b for a, b in zip(original, double, strict=True)]
    for scores in (original, double, contrast):
        scores[0], scores[index] = scores[index], scores[0]
        values, higher, tied = ranks(scores)
        print("Example size, score, mean rank, higher, tied",
              len(choices), scores[0], values[0] / 2, higher, tied)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
