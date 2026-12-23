"""Confine the two stripe rotations to d13 and the existing middle transpose."""
from random import Random

from flint import nmod_poly
import numpy as np

from gfn_discovery_middle_sectors import BANK, DEEP, ROOT_ROWS
from gfn_family_gauge import LIMIT, PRIMES, R, center, errors, short_square, wrap_word
from gfn_family_gauge_repair import destination, finish_bounds, incoming14, incoming16, permutation
from gfn_family_gauge_witness import root


def corrected_join(q, t, swapped, left, right):
    # The d13 sum is the high half in a swapped join. Only this
    # plain arm can require a new product instead of a replacement.
    inv = pow(t, -1, q)
    ordinary = t if swapped else inv
    extra = center(ordinary * ordinary, q)
    output = [None] * 256
    stale = [None] * 256
    for k, (x, y) in enumerate(zip(left, right, strict=True)):
        row, col = divmod(k, 16)
        first, diff = x + y - q, x - y
        assert max(abs(first), abs(diff)) < LIMIT
        gain = ordinary
        change = False
        if row in (5, 7):
            gain = t
            change = swapped
        if row == 0 and col >= 8:
            gain = inv
            change = not swapped
        second = wrap_word(diff, center(gain, q), q)
        plain = wrap_word(first, extra, q) if change else first
        assert max(abs(second), abs(plain)) < LIMIT
        for j, value, bad in ((k + 128 * swapped, plain, first),
                              (k + 128 * (1 - swapped), second, second)):
            tag = destination(j, -2) % 256
            assert output[tag] is None
            output[tag], stale[tag] = value % q, bad % q
    return output, stale


def physical(q, sub, switches, rng):
    """Use the physical five layers beginning at the selected d13 node."""
    data = [rng.randrange(-q, q + 1) for _ in range(256)]
    t = root(q, 13, sub)
    c = t * t % q
    reverse = sub & 2
    children = []
    for side, sign in enumerate((1, -1)):
        inv = pow(t, -1, q)
        values = [center(b + sign * inv * a if reverse else a + sign * t * b, q)
                  for a, b in zip(data[:128], data[128:], strict=True)]
        children.append(short_square(values, q, -2, switches, subtree=(14, 2 * sub + side)))
    output, stale = corrected_join(q, t, sub & 1, *children)
    poly = nmod_poly(data, q)
    raw = poly * poly
    gain = 32 * pow(R, -1, q) * (pow(c, -1, q) if reverse else 1) % q
    target = [int((raw[i] + c * raw[i + 256]) * gain) for i in range(256)]
    assert output == target and stale != target


def table_checks(q, switches):
    # Logical g after the d14 exchange. Mirror pairs must have opposite
    # orientations in each compressed plane even after the changes.
    parent = np.zeros(1 << 14, dtype=np.int64)
    parent[list(switches)] = 1
    for depth in (15, 16, 17):
        n = 1 << depth
        group = np.arange(n)
        bit = depth - 15
        permuted = group ^ (parent[group >> (bit + 1)] << bit)
        assert np.array_equal(permuted[::-1], n - 1 - permuted)
        assert np.array_equal(permuted[permuted], group)
        for orientation in ([2, 1] if depth == 15 else [2] if depth == 16 else []):
            inverted = (group & orientation) != 0
            if orientation == 1:
                inverted = ~inverted
            # The physical signed convention stores -w^-1 for a reflected
            # multiplier. A reversed difference or a common square sign
            # restores the desired residue.
            source = np.where(inverted, permuted[::-1], permuted)
            assert np.array_equal(source, source[::-1])
            assert np.count_nonzero(~inverted) == n // 2
    # Direct signed root check at every changed subtree including its mirror.
    for g in switches:
        for d in (15, 16):
            n = 1 << d
            for j in range(1 << (d - 14)):
                logical = (g << (d - 14)) + j
                assert root(q, d, logical) * root(q, d, n - 1 - logical) % q == q - 1


def inverse_read(lane, i):
    # Stride-256 scalar reader in B, after swapping lane bits 3 and 5.
    logical = (lane & 215) | ((lane & 8) << 2) | ((lane & 32) >> 2)
    row, col = divmod(logical, 16)
    # The old row j maps to j + 4(j mod 2) - b, with b = col >> 3.
    moved = row + (col >> 3)
    source = (moved - 4 * (moved & 1)) % 16
    index = 16 * source + col
    assert destination(index, -2) % 256 == logical
    vector = 68 * i + 17 * (index >> 6) + col
    return 4 * vector + (source & 3)


def transpose():
    # A vector store at stride 16 writes one register quartet. The
    # original inverse mask handles the ordinary/swapped d13 register order.
    memory = {}
    for lane in range(256):
        sub, col = divmod(lane, 16)
        for j in range(16):
            row = j ^ (8 * (sub & 1))
            vector = 68 * sub + 17 * (row >> 2) + col
            pos = 4 * vector + (row & 3)
            assert pos not in memory
            memory[pos] = 256 * sub + destination(16 * row + col, -2) % 256
    assert len(memory) == 4096
    loads = set()
    for warp in range(8):
        for i in range(16):
            banks = set()
            for lane in range(32 * warp, 32 * warp + 32):
                pos = inverse_read(lane, i)
                logical = lane ^ 40 if bool(lane & 8) != bool(lane & 32) else lane
                assert memory[pos] == 256 * i + logical
                loads.add(pos)
                banks.add(pos % 32)
            assert len(banks) == 32
    assert loads == set(memory)
    print("Transpose slots and full-bank reads", len(loads), 8 * 16)


def packing():
    # Keep header and other runs at their capacities. The removed
    # d13 scalars and one deep plane pay for the enlarged twin bank.
    base = 8192
    original = 8 * (DEEP + 3 * ROOT_ROWS + 10 - 14 * ROOT_ROWS)
    assert original + 16 * 7 * ROOT_ROWS + 12 * DEEP == BANK
    payload = original - 16 * base + 16 * 7 * (ROOT_ROWS - base)
    assert payload % 128 == 0
    tail = payload + 12 * 16 * base
    assert tail + 8 * DEEP == BANK
    # The two d13 planes hold (forward, extra) and (t, t^-1).
    # Each of the d15 planes and both d16 forward planes use its mirror.
    records = [(0, False), (1, False), (2, False), (3, False)]
    records += [(i, mirror) for i in range(4, 8) for mirror in (False, True)]
    records += [(i, False) for i in range(8, 12)]
    assert len(records) == 16
    for first in range(0, base, 2):
        sites = set()
        for plane, mirror in records:
            addresses = [payload + 16 * (plane * base + (base - i - 1 if mirror else i))
                         for i in (first, first + 1)]
            assert addresses[0] // 32 == addresses[1] // 32
            sites.add(addresses[0] // 32)
        assert len(sites) == 16
        for start in (tail, tail + 4 * DEEP):
            assert (start + 64 * first) % 128 == 0
    requests = 42 - 14 - 12 + len(records) + 8
    print("Field allocation, d13-16 slots, root sectors reuse/reload", BANK, tail - payload,
          requests, requests + 1)


def audit():
    rng = Random(202612231955)
    indices = permutation(-2)
    count = changes = 0
    max_after = max_output = 0
    for q in PRIMES:
        err = errors(q)
        incoming, swap = incoming14(q, err, incoming16(q, err), indices, mirror=True)
        peak, carry = finish_bounds(q, err, incoming, local=True)
        max_after = max(max_after, peak)
        max_output = max(max_output, carry)
        switches = set(np.flatnonzero(swap).tolist())
        changes += len(switches)
        table_checks(q, switches)
        samples = {0, 1, 2, 3, 8191, rng.randrange(8192)}
        samples.update(i >> 1 for i in switches)
        for sub in sorted(samples):
            physical(q, sub, switches, rng)
            count += 1
    assert changes == 98
    print("d13 blocks, words, stale correction faults", count, count * 256, count)
    print("Peak, carry, mirrored switches", max_after, max_output, changes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    transpose()
    packing()
    audit()

