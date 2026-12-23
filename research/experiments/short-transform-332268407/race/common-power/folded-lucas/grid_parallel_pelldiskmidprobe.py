"""Recover an isolated eligible sign from selected coefficients of the paired section."""

from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory, TemporaryFile
from time import perf_counter

import numpy as np
from flint import ctx

from grid_parallel_identities import FILES
from grid_parallel_pelldisklowlog import direct_masks
from grid_parallel_pelldiskmid import (
    COUNT,
    LOW,
    WIDTH,
    ZERO_BOUND,
    M,
    T,
    bases,
    digest,
    remove_powers,
    square_rate,
    trial,
)
from grid_parallel_pelldiskmidseries import primary
from grid_parallel_pelldiskmidunit import lifts, masks, rule_out_squares
from grid_parallel_pelldiskseries import apply, pack
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes

STEP = 8192
OFFSETS = (2041, 2043, 2045, 2047)
BITS = 32
LEVELS = 5
TRIGGERS = 8


def codes(exe, size, offset, step):
    """Transpose packed coefficient rows into one word per possible source."""
    with TemporaryFile() as output:
        args = [exe, "probe-rows", str(size), str(offset), str(step), str(BITS)]
        run(["rtk", "proxy", *args], stdout=output, check=True)
        assert output.tell() == BITS * size // 8
        data = np.memmap(output, mode="r", shape=(BITS, size // 8), dtype=np.uint8)
        words = np.zeros(size, dtype="<u4")
        page = 1 << 16
        for start in range(0, size, page):
            block = data[:, start // 8 : (start + page) // 8]
            rows = np.unpackbits(block, axis=1, bitorder="little")
            dest = words[start : start + page].view(np.uint8).reshape(-1, 4)
            dest[:] = np.packbits(rows.T, axis=1, bitorder="little")
        return words


def queries(width, level, offset, step):
    return [width - ((offset + i * step) << level) for i in range(BITS)]


def recover(width, level, offset, readings, words):
    """Return the unique possible single source for a nonzero response."""
    if not readings:
        return None
    limit = (width >> (level + 3)) - offset // 8
    matches = np.flatnonzero(words[:limit] == readings)
    if len(matches) != 1:
        return None
    label = width - ((offset + 8 * int(matches[0])) << level)
    return label if label > 0 else None


def transfer(flags):
    """Transfer divisor classes from five affine screens and one norm scan."""
    before = int(flags.sum())
    for filename, expected in FILES.items():
        raw = Path(filename).read_bytes()
        assert sha256(raw).hexdigest() == expected
        shift = 26 if filename.endswith("u64le") else 32
        moduli = np.unique((np.frombuffer(raw, "<u8") >> shift).astype(np.int64))
        moduli = moduli[moduli > T]
        assert np.all((moduli & 1) == 1)
        lost = 0
        for start in range(0, len(moduli), 1 << 17):
            p = moduli[start : start + (1 << 17)]
            # Compute 2^(-q) by modular halving, without any large candidate.
            if p[-1] < (1 << 31):
                value = np.ones_like(p)
                for bit in bin(M)[2:]:
                    value = value * value % p
                    if bit == "1":
                        value = (value + p * (value & 1)) >> 1
            else:
                value = np.fromiter(
                    (pow(2, -M, m) for m in p.tolist()), np.int64, len(p)
                )
            k = p - value
            k += p * (1 - (k & 1))
            for _ in range(4):
                valid = (k >= 3) & (k < 4 * WIDTH - 1)
                j = (k[valid] - 3) // 2
                hit = flags[j].astype(bool)
                marked = j[hit]
                factors = p[valid][hit]
                for index, divisor in zip(
                    marked.tolist(), factors.tolist(), strict=True
                ):
                    assert (1 + (2 * index + 3) * pow(2, M, divisor)) % divisor == 0
                flags[marked] = 0
                lost += len(np.unique(marked))
                k += 2 * p
            assert np.all(k >= 4 * WIDTH - 1)
        print(
            "Archive, distinct moduli above T, new exclusions",
            filename,
            len(moduli),
            lost,
        )
    after = int(flags.sum())
    print("Trial survivors, removed by archive, left", before, before - after, after)
    assert before - after == 509_809


def marked_signs():
    """Bit one indicates a possible minus mark, bit two a possible plus mark."""
    count = COUNT + 1
    table = [lifts(M, p, count) for p in small_primes(ZERO_BOUND) if p > 2]
    rule_out_squares(M, count, table)
    base = 0
    result = np.zeros(WIDTH, np.uint8)
    for page in masks(count, table):
        start = base // 2
        result[start : start + len(page[::2])] += 2 * page[::2]
        result[start + 1 : start + 1 + len(page[1::2])] += page[1::2]
        base += len(page)
    assert base == count and np.bitwise_count(result).sum() == 33_520_843
    return result


def eligible():
    flags = trial(M, COUNT, T)
    assert (
        digest(flags)
        == "9e16c9b7e2d960fec2552a518035a7bee746ad759ff729afad937ffd963d4188"
    )
    transfer(flags)
    remove_powers(flags, M)
    possible = marked_signs()
    for start in range(0, COUNT, 1 << 20):
        page = flags[start : start + (1 << 20)]
        slots = possible[1 + start // 2 : 1 + (start + len(page)) // 2]
        page[::2] &= slots == 1
        page[1::2] &= slots == 2
    print(
        "Updated isolated signs",
        int(flags.sum()),
        int(flags[::2].sum()),
        int(flags[1::2].sum()),
        digest(flags),
    )
    assert (
        digest(flags)
        == "d81c6fe1d20a60d185e348ba7e7c515196e269f8ec8ffa552907f831d508660a"
    )
    largest = 0
    for start in range(0, COUNT, 1 << 19):
        js = start + np.flatnonzero(flags[start : start + (1 << 19)])
        largest = max(largest, int(bases(js, M).max(initial=0)))
    print("Largest Jacobi-negative proof base", largest)
    result = np.zeros(WIDTH, np.uint8)
    result[1:] = flags[::2] + 2 * flags[1::2]
    assert result.max() == 2
    return result, possible


@dataclass
class Group:
    level: int
    offset: int
    size: int
    eligible: int
    unique: int
    seen: list[int]
    good: list[int]


def classify(words, flags, level, offset):
    """Any source in the group can interfere, including an ineligible one."""
    width = len(flags)
    size = width >> (level + 3)
    start = width - (offset << level)
    active = flags[start : 0 : -(8 << level)] != 0
    words = words[: len(active)]
    assert len(active) == size - offset // 8
    ordered = np.sort(words)
    duplicate = ordered[1:] == ordered[:-1]
    repeated = np.unique(ordered[1:][duplicate])
    good = active & (words != 0)
    good[good] = ~np.isin(words[good], repeated, kind="sort")
    # Check the count separately via first and last sorted indices for every eligible label.
    targets = words[active & (words != 0)]
    targets.sort()
    hits = np.searchsorted(ordered, targets, side="right") - np.searchsorted(
        ordered, targets
    )
    assert np.count_nonzero(hits == 1) == good.sum()
    # A zero result on the trigger drops the entire group.
    seen_counts = []
    good_counts = []
    for d in range(1, TRIGGERS + 1):
        seen = (words & ((1 << d) - 1)) != 0
        seen_counts.append(int(seen.sum()))
        good_counts.append(int(np.count_nonzero(seen & good)))
    return Group(
        level,
        offset,
        size,
        int(active.sum()),
        int(good.sum()),
        seen_counts,
        good_counts,
    )


CHECKSUMS = (
    "590153715ce047c02294845d9c0ad24459b722c5674d67aef342bc8e8f0150a1",
    "ce88dbc302b79467fc4e6bd74398f4d8841a0261e1533ead7f9a0bc0d9dd1c3b",
    "d577bbc728daca7f1aa441bf45cc3ae9525dfba53ffd0826e541c0ddadd4d066",
    "5dc1b52ae5b7ad2a68963363d910c95a838700b093a811e9eb62dca7e9a868b4",
)


def prize_groups(exe, flags):
    tables = {}
    groups = []
    for offset, expected in zip(OFFSETS, CHECKSUMS, strict=True):
        start = perf_counter()
        words = codes(exe, WIDTH // 8, offset, STEP)
        assert sha256(words).hexdigest() == expected
        for level in range(LEVELS):
            group = classify(words, flags, level, offset)
            groups.append(group)

        print("Build and classify seconds", perf_counter() - start)
        tables[offset] = words
    return sorted(groups, key=lambda g: (-g.level, g.offset)), tables


def schedule(groups, high, budget):
    """Maximize a lower bound on success before the first attempted proof."""
    rate = Fraction(high, 10**9)
    square = square_rate()
    chance = [Fraction(0)] * (budget + 1)
    choices = {}
    for group in reversed(groups):
        exposure = 2 * group.size * rate
        options = []
        for depth, (seen, good) in enumerate(
            zip(group.seen, group.good, strict=True), 1
        ):
            success = LOW * good * (1 - exposure)
            false = exposure**2 / 2 + good * square
            trigger = 2 * seen * rate
            assert 0 < success < trigger < 1 and success + false <= trigger
            options.append((depth, success, false, trigger))
        current = chance.copy()
        for left in range(BITS, budget + 1):
            after_hit = chance[left - BITS]
            for depth, success, false, trigger in options:
                after_miss = chance[left - depth]
                assert after_miss >= after_hit
                floor = (
                    success
                    + (1 - trigger) * after_miss
                    + (trigger - success - false) * after_hit
                )
                if floor > current[left]:
                    current[left] = floor
                    choices[group.level, group.offset, left] = depth
        chance = current
    return chance, choices


def search(groups, choices, budget, width, step, read, tables, flags):
    """Inspect a prefix of each response and finish the word only on a trigger."""
    left = budget
    for group in groups:
        level, offset = group.level, group.offset
        depth = choices.get((level, offset, left))
        if not depth:
            continue
        indices = queries(width, level, offset, step)
        word = sum(read(j) << i for i, j in enumerate(indices[:depth]))
        left -= depth
        if not word:
            continue
        word |= sum(read(indices[i]) << i for i in range(depth, BITS))
        left -= BITS - depth
        assert left >= 0
        label = recover(width, level, offset, word, tables[offset])
        if label and flags[label]:
            sign = -1 if flags[label] == 1 else 1
            return 4 * label + sign, budget - left
    return None, budget - left


def read_bit(data, j):
    return (data[j // 8] >> (j % 8)) & 1


def check_word(data, marks, words, level, offset, step):
    width = len(marks)
    start = width - (offset << level)
    mask = marks[start : 0 : -(8 << level)].astype(bool)
    expected = np.bitwise_xor.reduce(words[: len(mask)][mask], initial=0)
    observed = sum(
        read_bit(data, j) << i
        for i, j in enumerate(queries(width, level, offset, step))
    )
    assert int(expected) == observed
    return observed


def reduced(exe):
    """Read the actual scalar inputs at reduced exponents and compare direct counts."""
    width = 1 << 12
    step = 16
    offsets = (25, 27, 29, 31)
    tables = {a: codes(exe, width // 8, a, step) for a in offsets}
    checked = 0
    for q in (3, 4, 5, 6, 7):
        stride = 1 << (q - 3)
        start = perf_counter()
        seed = pack(primary(q, width), width)
        generated = perf_counter()
        masks = direct_masks(4 * stride * width)
        marks = np.zeros(width, np.uint8)
        for label in range(width):
            plus = masks[stride * (4 * label + 1)]
            minus = masks[stride * (4 * label - 1)] if label else 0
            marks[label] = (plus ^ minus).bit_count() % 2
        assert (
            apply(exe, "delta", width, seed)
            == np.packbits(marks, bitorder="little").tobytes()
        )
        for a, words in tables.items():
            for level in range(3):
                check_word(seed, marks, words, level, a, step)
                checked += BITS
        print(
            "Reduced q, marks, scalar generation and checks (ms)",
            q,
            int(marks.sum()),
            1000 * (generated - start),
            1000 * (perf_counter() - generated),
        )
    print("Reduced scalar coefficients", checked)


def fake_pair(words, target):
    """Find two distinct columns whose XOR imitates a specified third one."""
    ordered = np.sort(words)
    needed = words ^ target
    positions = np.searchsorted(ordered, needed)
    index = np.flatnonzero(
        (words != 0)
        & (needed != 0)
        & (ordered[positions.clip(max=len(words) - 1)] == needed)
    )[0]
    other = np.flatnonzero(words == needed[index])[0]
    assert index != other and words[index] ^ words[other] == target
    return int(index), int(other)


def replay_plan(exe, groups, tables, flags, possible, choices, budget):
    """Use ordinary inverse composition as a second implementation on supplied inputs."""
    width = len(flags)
    marks = np.zeros(width, np.uint8)
    locations = []
    for group in groups:
        level, a = group.level, group.offset
        start = width - (a << level)
        visible = flags[start : 0 : -(8 << level)]
        words = tables[a][: len(visible)]
        for n in np.flatnonzero((visible != 0) & (words & 1)):
            label = start - (int(n) << (level + 3))
            if recover(width, level, a, int(words[n]), words) == label:
                break
        else:
            raise AssertionError("No target for the control")
        locations.append(label)
        marks[label] = 1
    # Substitute an actual two-column ambiguity in the first group the plan reads.
    selected = next(
        i for i, g in enumerate(groups) if (g.level, g.offset, budget) in choices
    )
    g = groups[selected]
    first = locations[selected]
    start = width - (g.offset << g.level)
    words = tables[g.offset][: g.size - g.offset // 8]
    unresolved = np.bitwise_count(possible[start : 0 : -(8 << g.level)])
    first_indices = queries(width, g.level, g.offset, STEP)[
        : choices[g.level, g.offset, budget]
    ]
    assert first_indices == [134201400, 134135864]
    remaining = [
        int(unresolved[(words & (1 << i)) != 0].sum())
        for i in range(len(first_indices))
    ]
    assert remaining == [262566, 261719]
    print(
        "First reads and terms after the small parity sieve", first_indices, remaining
    )
    target = int(words[(start - first) >> (g.level + 3)])
    live = np.flatnonzero(unresolved)
    left_hit, right_hit = fake_pair(words[live], target)
    lhs, rhs = int(live[left_hit]), int(live[right_hit])
    a, b = (start - (i << (g.level + 3)) for i in (lhs, rhs))
    assert not marks[a] and not marks[b]
    marks[first] = 0
    marks[a] = marks[b] = 1
    data = apply(
        exe, "inverse-delta", width, np.packbits(marks, bitorder="little").tobytes()
    )
    for group, pos in zip(groups, locations, strict=True):
        level, offset = group.level, group.offset
        actual = check_word(data, marks, tables[offset], level, offset, STEP)
        assert recover(width, level, offset, actual, tables[offset]) == pos
    answer, used = search(
        groups, choices, budget, width, STEP, lambda j: read_bit(data, j), tables, flags
    )
    assert used == BITS and answer == 4 * first + (-1 if flags[first] == 1 else 1)

    # Removing the first nonzero group exposes a genuine supplied singleton in the next one.
    def skip_first(j):
        return 0 if j in first_indices else read_bit(data, j)

    direct, consumed = search(
        groups, choices, budget, width, STEP, skip_first, tables, flags
    )
    assert direct and marks[(direct + 1) // 4] and consumed <= budget
    print("Isolated supplied multiplier and reads", direct, consumed)
    print(
        "Supplied two-mark collision, false singleton, transcript",
        a,
        b,
        first,
        hex(target),
    )
    print("Full-width independent coefficients", len(groups) * BITS)
    # Every path either spends a trigger prefix or completes exactly one full word per group.
    maximum = 0
    leaves = 0
    stack = [(0, budget)]
    reached = set()
    while stack:
        i, left = stack.pop()
        assert left >= 0
        if (i, left) in reached:
            continue
        reached.add((i, left))
        maximum = max(maximum, budget - left)
        if i == len(groups):
            leaves += 1
            continue
        depth = choices.get((groups[i].level, groups[i].offset, left), 0)
        stack.append((i + 1, left - depth))
        if depth:
            stack.append((i + 1, left - BITS))
    print(
        "Reachable states, terminal budgets, max reads", len(reached), leaves, maximum
    )


def prize(exe):
    flags, possible = eligible()
    groups, tables = prize_groups(exe, flags)
    assert sum(g.eligible for g in groups) == 14_188_421
    assert sum(g.unique for g in groups) == 14_122_724
    for level in range(LEVELS):
        part = [g for g in groups if g.level == level]
        print(
            "Level, eligible, unique, good at 4 bits",
            level,
            sum(g.eligible for g in part),
            sum(g.unique for g in part),
            sum(g.good[3] for g in part),
        )
    for high in (11, 12, 13, 14, 15):
        bounds, choices = schedule(groups, high, 160)
        crossing = next(i for i, bound in enumerate(bounds) if bound >= Fraction(1, 2))
        print(
            "Rate, crossing, before, at, 100 and 128 reads",
            high,
            crossing,
            *(float(bounds[i]) for i in (crossing - 1, crossing, 100, 128)),
        )
        if high == 12:
            assert crossing == 94
            replay_plan(exe, groups, tables, flags, possible, choices, crossing)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        native = compile_native(folder, "grid_parallel_pelldiskseries")
        reduced(native)
        prize(native)
