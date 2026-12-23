"""Test the viewer's two-sided spacing rule against later Proth sieve results."""

from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO

import numpy as np
from flint import ctx, fmpz

from grid_parallel_pellgap import SURVIVORS, M, R, T
from grid_parallel_pellmatch import LIVE, masks
from grid_parallel_pellsquareband import REMAINING, remaining_mask
from grid_parallel_sqeven import GAP
from grid_strip_holdout import Score, small_primes
from proth_eta import COUNT, DIGEST, EXPONENT, MASK, special_multipliers
from proth_eta_band34 import mask34, records, trial31
from proth_eta_products import extra_labels

BLOCK = 1 << 20
LIMIT = 2657


def trial_masks():
    """Keep every trial survivor, including labels set aside for separate reasons."""
    early = MASK.read_bytes()
    assert sha256(early).hexdigest() == DIGEST
    middle = trial31()
    late = middle.copy()
    for t, _ in records():
        late[t // 8] &= ~(1 << (t % 8))

    # Reconcile the trial sieve with the narrower list used by the proof experiments.
    cleaned = late.copy()
    with redirect_stdout(StringIO()):
        eligible = mask34()
        extra = extra_labels()
        special = special_multipliers()
    outside = {t for t in special - extra if late[t // 8] & (1 << (t % 8))}
    assert len(outside) == 440
    for t in outside | extra:
        cleaned[t // 8] &= ~(1 << (t % 8))
    assert cleaned == eligible
    return early, middle, late, eligible


def numeric_neighbors(center=None):
    """Sieve N_t ± GAP by solving both linear congruences for every small prime."""
    roots = []
    for p in small_primes(LIMIT):
        if p <= 3:
            continue  # Both neighbors are always coprime to six.
        power = pow(2, EXPONENT, p)
        inverse = pow(3 * power, -1, p)
        # On the shifted grid, K = -center * Q at each trial prime above 3.
        base = 1 + 2 * power if center is None else (2 - center) * power
        for delta in (-GAP, GAP):
            roots.append((p, -(base + delta) * inverse % p))

    packed = bytearray()
    for base in range(0, COUNT, BLOCK):
        flags = bytearray([1]) * BLOCK
        for p, root in roots:
            start = (root - base) % p
            flags[start::p] = bytes((BLOCK - 1 - start) // p + 1)
        packed.extend(np.packbits(np.frombuffer(flags, np.uint8), bitorder="little"))

    return packed


def check_neighbors(earlier, neighbors, center=None):
    """Check every original trial survivor by forward powering without solving for t."""
    powers = [(p, pow(2, EXPONENT, p)) for p in range(2, LIMIT + 1) if fmpz(p).is_prime()]
    checked = 0
    for base in range(0, COUNT, BLOCK):
        block = slice(base // 8, (base + BLOCK) // 8)
        live = np.unpackbits(np.frombuffer(earlier[block], np.uint8), bitorder="little")
        keep = np.unpackbits(np.frombuffer(neighbors[block], np.uint8), bitorder="little")
        positions = base + np.flatnonzero(live)
        checked += len(positions)
        for p, power in powers:
            constant = 1 if center is None or p <= 3 else -center * power
            n = (constant + (2 + 3 * positions) * power) % p
            positions = positions[(n != GAP % p) & (n != -GAP % p)]
        assert np.array_equal(positions, base + np.flatnonzero(live & keep))
    assert checked == (5_827_164 if center is None else SURVIVORS)
    print("Neighbor flags verified", checked)


def bins(mask):
    data = np.frombuffer(mask.to_bytes(COUNT // 8, "little"), np.uint8)
    return np.bitwise_count(data).reshape(-1, BLOCK // 8).sum(axis=1, dtype=np.int64)


def compare(earlier, later, neighbors, *, combined=False):
    """Freeze the two selection flags before counting exclusions from the next screen."""
    start = int.from_bytes(earlier, "little")
    edge = (1 << GAP) - 1
    interior = start & ~(edge | (edge << (COUNT - GAP)))
    shifted = interior & (start >> GAP) & (start << GAP)
    chosen = start & neighbors
    end = int.from_bytes(later, "little")
    assert end & ~start == 0
    removed = start ^ end
    print("Before and after", start.bit_count(), end.bit_count())
    results = []
    rules = [
        ("Numeric neighbors", start, chosen),
        ("Index neighbors", interior, shifted),
    ]
    if combined:
        rules.append(("Both rules", interior, chosen & shifted))
    for name, population, picks in rules:
        score = Score()
        score.add(bins(population), bins(picks), bins(population & removed), bins(picks & removed))
        score.report(name)
        print(
            "Observed and matched survival",
            1 - score.hits / score.picks,
            1 - score.expected / score.picks,
        )
        results.append((score.picks, score.hits, round(score.expected, 2)))
    return results


def shifted_spacing():
    """Apply the same fixed selection rules before the last shifted-grid screen."""
    assert (M, T) == (EXPONENT, COUNT) and LIMIT < T
    selected, removed = masks()
    before = np.bitwise_or(np.frombuffer(selected, np.uint8), np.frombuffer(removed, np.uint8))
    packed = numeric_neighbors(center=R)
    check_neighbors(before, packed, center=R)
    results = compare(before, selected, int.from_bytes(packed, "little"), combined=True)
    assert results[:2] == [(776251, 844, 860.49), (322724, 361, 357.55)]
    assert results[2][:2] == (33725, 39)
    for picks, hits, _ in results:
        size = picks - hits
        print("Surviving picks and maximum relative prime density", size, LIVE / size)


def main():
    ctx.threads = 1
    first, middle, late, eligible = trial_masks()
    packed = numeric_neighbors()
    check_neighbors(first, packed)
    neighbors = int.from_bytes(packed, "little")
    assert compare(first, middle, neighbors) == [
        (632123, 61062, 61200.63),
        (104534, 10262, 10120.27),
    ]
    assert compare(middle, late, neighbors) == [(571061, 50406, 50332.20), (76999, 6771, 6786.50)]
    assert compare(first, late, neighbors) == [
        (632123, 111468, 111520.74),
        (104534, 18532, 18441.54),
    ]
    with redirect_stdout(StringIO()):
        current = remaining_mask()
    assert compare(eligible, current, neighbors) == [(520606, 1121, 1122.57), (58348, 124, 125.84)]
    live = int.from_bytes(current, "little")
    assert live.bit_count() == REMAINING
    sizes = (live & neighbors).bit_count(), (live & (live >> GAP) & (live << GAP)).bit_count()
    assert sizes == (519485, 57967)
    for size in sizes:
        print("Current size and maximum relative prime density", size, REMAINING / size)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to replay the checks")
    main()
    shifted_spacing()
