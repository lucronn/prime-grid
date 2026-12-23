"""Exact sliding-window bounds and small block schedules for fused.md."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import lcm
from pathlib import Path
from random import Random
import json

from shared import M, SIZE, multiplier, overlap_bound


YEAR_BITS = 320_000_000_000 * 8 * 36525 * 864


def minimum_bits(states, budget, fanout, scale, gap):
    """A gap of None charges the penultimate exact operand of each block."""
    edge_factor, series_factor = (3, 2) if gap is None else (2**gap + 1, 2**gap - 1)
    best = (0, 0)
    for w in range(1, min(states, 129)):
        numerator = (states - w) * budget * 2**w
        denominator = scale * (fanout * w * edge_factor * 2**w + series_factor * budget)
        bits = (numerator + denominator - 1) // denominator
        best = max(best, (bits, w))
    return best


@dataclass
class Block:
    start: int
    gap: int
    members: list[int]
    value: int
    operand: int


def schedule(moduli, states, choose_groups, choose_gap):
    """At a boundary only candidates that are due can join new groups."""
    due = defaultdict(list)
    due[0] = list(range(len(moduli)))
    blocks = []
    owner = {}
    for start in range(states):
        for group in choose_groups(due[start]):
            modulus = lcm(*(moduli[i] for i in group))
            value = pow(5, 1 << start, modulus)
            gap = choose_gap(start) if start < states - 1 else 0
            operand = value ** (1 << max(0, gap - 1))
            for i in group:
                owner[start, i] = len(blocks)
                if gap:
                    due[start + gap].append(i)
            blocks.append(Block(start, gap, group, value, operand))
    return blocks, owner


def verify(moduli, states, planned):
    blocks, owner = planned
    incoming = Counter()
    outgoing = Counter()
    total = 0
    for number, block in enumerate(blocks):
        destinations = defaultdict(list)
        for i in block.members:
            total += max(1, block.gap)
            n = moduli[i]
            steps = block.start + max(0, block.gap - 1)
            assert block.operand % n == pow(5, 1 << steps, n)
            if block.gap:
                destinations[owner[block.start + block.gap, i]].append(n)
        for target, pool in destinations.items():
            difference = block.operand**2 - blocks[target].value
            assert difference % lcm(*pool) == 0
            if difference:
                incoming[target] += 1
                outgoing[number] += 1
    assert total == states * len(moduli)
    degree = max([1, *incoming.values(), *outgoing.values()])
    # A known log-lcm lower bound replaces the target asymptotic estimate.
    budget = lcm(*moduli).bit_length() - 1 - len(moduli)
    gap = max(b.gap for b in blocks)
    for format_gap, attr in ((gap, "value"), (None, "operand")):
        required, _ = minimum_bits(states, budget, degree, 1, format_gap)
        bits = sum(getattr(b, attr).bit_length() for b in blocks)
        assert 0 < required <= bits
    return degree


def controls():
    # The seed squares exactly to 25 without reduction, with no charged edge.
    exact = schedule([433], 2, lambda due: [due], lambda start: 1)
    assert verify([433], 2, exact) == 1
    states = 12
    moduli = [1 + (multiplier(0) << states)]
    for mask in range(1 << (states - 2)):
        cuts = [t for t in range(1, states - 1) if mask & (1 << (t - 1))]
        cuts.append(states - 1)

        def gap(start):
            return next(t - start for t in cuts if t > start)

        plan = schedule(moduli, states, lambda due: [due] if due else [], gap)
        verify(moduli, states, plan)

    states = 28
    moduli = [1 + (multiplier(j) << states) for j in range(256, 268)]
    rng = Random(20261216)

    def partition(due):
        groups = defaultdict(list)
        for index in due:
            groups[rng.randrange(4)].append(index)
        return groups.values()

    def ragged_gap(start):
        return rng.randint(1, min(5, states - start - 1))

    degrees = Counter()
    for _ in range(128):
        plan = schedule(moduli, states, partition, ragged_gap)
        degrees[verify(moduli, states, plan)] += 1
    print("Checked 1024 compositions and 128 ragged schedules. Edge degrees:", dict(degrees))


def project():
    target = json.loads(Path(__file__).with_name("shared.json").read_text())["target"]
    count = target["modeled_median_optimistic"]
    assert count <= target["survivors97"]
    capacity = 16 * 2**30 * 8
    log_lcm = M * count - overlap_bound(SIZE)
    for scale in (1, 2):
        budget = (M - scale)*count - overlap_bound(SIZE)
        # For t>=36 the exact integer is too large. 2 < log2(5) < 5/2.
        forbidden = [t for t in range(36, 65)
                     if scale * (5 * 2**(t-1) + capacity + 1) < log_lcm]
        print(f"scale={scale}: one resident group impossible at steps "
              f"{min(forbidden)}..{max(forbidden)}, gap >= {len(forbidden)+1}")
        for fanout in (1, 64):
            bits, window = minimum_bits(M, budget, fanout, scale, None)
            series = [minimum_bits(M, budget, fanout, scale, g)[0] for g in range(1, 17)]
            first = next(g for g, traffic in enumerate(series, 1) if traffic <= YEAR_BITS)
            print(f"scale={scale} fanout={fanout} penultimate={bits/YEAR_BITS:.6f} years "
                  f"at w={window}. First start-only gap under budget: {first}.")
            print("Start-only years, gaps 1..16:", " ".join(f"{b/YEAR_BITS:.5g}" for b in series))


if __name__ == "__main__":
    controls()
    project()
