"""Exact first-support selector and folded adjoint for the one-seed recurrence."""

import json
from math import isqrt

from free_heat import children, endpoint, floor_order, move, representative


DILATE = [sum(((byte >> j) & 1) << (2 * j) for j in range(8)).to_bytes(2, "little")
          for byte in range(256)]


def lift(bits):
    """Replace X with X^2 in a polynomial represented by its coefficient bits."""
    data = bits.to_bytes((bits.bit_length() + 7) // 8, "little")
    return int.from_bytes(b"".join(map(DILATE.__getitem__, data)), "little")


def order(level, n):
    return -(((2 * n - 1) ** 2) >> (level + 3))


def labelled_children(level, n, stop):
    """The argument stop is exclusive, including the negative Laurent part."""
    current = order(level, n)
    for k, _ in children(level, n, stop):
        child = representative(level - 1, k)
        quotient_shift = floor_order(level - 1, k) - floor_order(level - 1, child)
        delta = (n - k) ** 2 + quotient_shift + order(level - 1, child) - 2 * current
        yield child, delta, k


def select(m, u, extra_levels=0):
    if not (m >= 5 and u > 0 and u % 2 and 0 <= extra_levels <= m - 4 - u.bit_length()):
        raise ValueError("require odd u and m + floor(log2 u) <= level <= 2m-5")
    level = m + u.bit_length() - 1 + extra_levels
    root = 1 + (u << (m - 2))
    start = -(u * u << (2 * m - 5 - level))
    assert order(level, root) == floor_order(level, root) == start
    masks = {root: 1}
    answer = calls = visits = states = peak = 0
    while masks:
        states += len(masks)
        peak = max(peak, sum(bits.bit_length() for bits in masks.values()))
        next_masks = {}
        for n, bits in masks.items():
            base = order(level, n)
            if n in (0, (1 << level) + 1) or level == 0:
                shift = base - floor_order(level, n)
                value = endpoint(level, n, bits.bit_length() + shift)
                answer ^= ((value >> shift) & bits).bit_count() & 1
                continue
            expanded = lift(bits)
            for child, delta, _ in labelled_children(level, n, base + bits.bit_length()):
                moved = move(expanded, -delta)
                if not moved:
                    continue
                calls += 1
                visits += moved.bit_count()
                next_masks[child] = next_masks.get(child, 0) ^ moved
        masks = {n: bits for n, bits in next_masks.items() if bits}
        level -= 1
    return {"m": m, "u": u, "bit": answer, "frequencies": states,
            "mask_shifts": calls, "scalar_transitions": visits, "peak_bits": peak}


def check_labels():
    transitions = equal = 0
    for level in range(1, 10):
        d = 1 << level
        residues = set()
        for n in range(1, d + 1):
            parent = (2 * n - 1) ** 2 + 8 * d * order(level, n)
            residues.add(parent)
            nearest = n + int(2 * n > d + 1)
            kept = 0
            for child, delta, k in labelled_children(level, n, order(level, n) + 21):
                label = (2 * child - 1) ** 2 + 4 * d * (order(level - 1, child) - delta)
                assert parent >= label
                if parent == label:
                    assert k == nearest or child == (d + 2) // 2
                    if k == nearest:
                        kept += 1
                    equal += 1
                transitions += 1
            assert kept == 1
        assert residues == set(range(1, 8 * d, 8))
    return {"levels": 9, "transitions": transitions, "equal": equal}


def independent(m, u):
    number = (u << m) + 1
    assert isqrt(number) ** 2 != number
    pairs = sum(number % d == 0 for d in range(1, isqrt(number) + 1, 2))
    representations = 0
    for y in range(4, isqrt(number) + 1, 4):
        remaining = number - y * y
        representations += isqrt(remaining) ** 2 == remaining
    assert pairs % 2 == representations % 2
    return pairs % 2, pairs == 1


def check():
    scaling = []
    for m in range(8, 21, 2):
        row = select(m, 3)
        assert row["bit"] == independent(m, 3)[0]
        scaling.append(row)
    tests = primes = hits = 0
    for m in (7, 9, 11, 13, 15):
        for u in range(1, min(1 << (m - 4), 24), 2):
            truth, prime = independent(m, u)
            first = select(m, u)
            last = select(m, u, m - 4 - u.bit_length())
            assert first["bit"] == last["bit"] == truth
            tests += 1
            primes += int(prime)
            hits += truth
    return {"labels": check_labels(), "scaling": scaling,
            "held_out": {"inputs": tests, "primes": primes, "ones": hits,
                         "first_and_last_levels": True}}


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
