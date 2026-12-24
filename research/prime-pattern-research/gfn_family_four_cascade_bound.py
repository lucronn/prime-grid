"""Joint boundary and break-even costs for two fixed shared screening masks."""

from math import fsum, prod

from gfn_family_four_inline_bound import (
    BUCKETS, EDGE, END, SIDE, SPAN, fraction, issue, occupancy, oracle,
)


WIDTHS = (8, 8, 16, 8, 8, 4)
SHIFTS = (19, 16, 12, 9, 6, 4)
WARPS = (SIDE + 31) // 32
COUNTS = tuple(occupancy())


def boundary_moments(d, stages):
    """Probe offsets requiring the first k groups form nested differences."""
    # Crossing a 16-bit cell drops both high groups together.
    cuts = [12 / (1 << shift) for shift in SHIFTS[1:stages]] + [1.0]
    weights = [cuts[0], 0.0, *(b - a for a, b in zip(cuts, cuts[1:]))]
    moments = [fraction(width, d) for width in WIDTHS[:stages]]
    means = [1.0]
    squares = [1.0]
    for mean, second in moments:
        means.append(means[-1] * mean)
        squares.append(squares[-1] * second)
    mean = fsum(w * a for w, a in zip(weights, means, strict=True))
    second = 0.0
    for i, weight in enumerate(weights):
        cross = weight
        second += weight**2 * squares[i]
        for j in range(i + 1, len(weights)):
            cross *= moments[j - 1][0]
            second += 2 * cross * weights[j] * squares[i]
    return mean, second


def per_warp(mean, second):
    value = error = 0.0
    for lanes, count in ((32, WARPS - 1), (SIDE % 32, 1)):
        price = issue(mean, lanes)
        curvature = lanes * (lanes - 1) / 2
        if mean > .01:
            curvature = (price - lanes * mean * (1 - mean)**(lanes - 1)) / mean**2
        value += count * price / WARPS
        error += count * curvature * max(0.0, second - mean**2) / BUCKETS / WARPS
    return value, error


def walk(stages):
    links = error = admissions = comparisons = 0.0
    for previous in (False, True):
        mean = second = 0.0
        for d, mass in reversed(COUNTS):
            if stages == 0:
                q = oracle(d, previous)
                q2 = q * (EDGE if previous else 1.0)
            elif previous:
                q, q2 = EDGE, EDGE**2
            else:
                q, q2 = boundary_moments(d, stages)
            mean += mass * q
            second += mass * q2
            comparisons += mass * d * q
            if d:
                price, gap = per_warp(mean, second)
                links += price
                error += gap
        admissions += mean
    return links, error, admissions, comparisons


def restore_count():
    extra = SIDE - BUCKETS * (1 - COUNTS[0][1])
    groups = 0.0
    for prior in range(0, SIDE, 32):
        width = min(SIDE - prior, 32)
        distinct = prod(1 - i / BUCKETS for i in range(width))
        groups += 1 - distinct * (1 - width / BUCKETS)**prior
    print("restored rows, active warps ordered and bounds", extra, groups, extra / 32, WARPS)
    return extra, groups


def fees():
    bitmap = 1 + per_warp(EDGE, EDGE**2)[0]
    direct = [boundary_moments(d, 3) for d, _ in COUNTS]
    first = [fsum(mass * row[i] for (_, mass), row in zip(COUNTS, direct, strict=True))
             for i in (0, 1)]
    head, head_gap = per_warp(*first)
    head += bitmap - 1
    base, base_gap, admits, compares = walk(3)
    joint, joint_gap, joint_admit, joint_compare = walk(6)
    ideal, ideal_gap, _, _ = walk(0)
    print("bitmap and head", bitmap, head, head_gap)
    print("A' and joint links, gap, admissions, compares",
          (base, base_gap, admits, compares), (joint, joint_gap, joint_admit, joint_compare))
    assert abs(base + bitmap + head - 4.034284565) < 1e-8
    extra, groups = restore_count()
    for wide in (False, True):
        fixed = 2 * bitmap if wide else bitmap + head
        baseline = bitmap + head + base
        total = fixed + joint
        gap = joint_gap + (0 if wide else head_gap)
        low = 1 - total / (baseline - base_gap - head_gap)
        high = 1 - (total - gap) / baseline
        saved = WARPS * (baseline - total)
        ideal_save = WARPS * (baseline - fixed - ideal + ideal_gap)
        print("wide, reads, saving, interval, saved issues and oracle ceiling",
              wide, total, 1 - total / baseline, (low, high), saved, ideal_save)
        if wide:
            print("premium per operation, row and warp", saved / (SIDE + extra),
                  saved / (WARPS + groups), "credit coefficients",
                  (SIDE - extra) / (SIDE + extra), (WARPS - groups) / (WARPS + groups))
        else:
            print("fee per restore, row and warp, bounds", saved / extra, saved / groups,
                  saved / WARPS, saved / (extra / 32))


def schedule_test(size, restore_index=False):
    # Fix the exchange permutation by relabeling ranks in exchange order.
    initial = (0, END, ())
    visited = {initial}
    queue = [initial]
    completed = 0
    while queue:
        count, head, pending = queue.pop()
        if count == size and not pending:
            expected = ((1 << size) - 1) << 12 | (size - 1)
            if head != expected:
                return False, len(visited), completed
            completed += 1
        next_states = []
        if count < size:
            if head & END != (count - 1 if count else END):
                return False, len(visited), completed
            new = (1 << (12 + count)) | count
            later = pending
            if count:
                later += (head if restore_index else head & ~END,)
            next_states.append((count + 1, new, later))
        for i, bits in enumerate(pending):
            next_states.append((count, head | bits, pending[:i] + pending[i + 1:]))
        for state in next_states:
            if state not in visited:
                queue.append(state)
                visited.add(state)
    return True, len(visited), completed


def edges():
    mask32 = (1 << 32) - 1
    checks = 0
    for boundary in (16, 64, 512, 4096, 65536, 1 << 19, SPAN, 1 << 32):
        for r in range(boundary - 4, boundary + 17):
            for delta in range(13):
                saved = (r - delta) & mask32
                if saved % 4:
                    continue
                for raw in range(saved, saved + 4):
                    for shift, width in zip(SHIFTS, WIDTHS, strict=True):
                        step = 1 << min(shift, 16)
                        if r % step >= 12:
                            assert (r >> shift) % width == (raw >> shift) % width
                    checks += 1
    assert 12 >> 4 != 16 >> 4 and (16 - 12) <= 12
    print("edge fixtures", checks)


if __name__ == "__main__":
    edges()
    correct = schedule_test(7)
    broken = schedule_test(3, restore_index=True)
    print("atomic exchange and restore, unmasked control", correct, broken)
    assert correct[0] and not broken[0]
    fees()
