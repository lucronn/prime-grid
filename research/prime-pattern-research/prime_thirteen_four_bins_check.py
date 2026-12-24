"""Independent class sizes for reflected pairs on the public product grid."""

from pathlib import Path

import numpy as np

from gfn_family_four_even_census import REFERENCE
from gfn_family_four_even_order import load
from prime_thirteen_four_alias import RADIUS, grid


def first_centers(board, pending):
    """Exclude every product touching the border, then consume ranks row by row."""
    for edge in (board[:RADIUS], board[-RADIUS:], board[:, :RADIUS], board[:, -RADIUS:]):
        pending[edge] = False
    eligible = np.count_nonzero(pending)
    interior = board[RADIUS:-RADIUS, RADIUS:-RADIUS]
    first = np.empty(interior.shape, dtype=bool)
    for i, row in enumerate(interior):
        # The factors along a row are distinct. Only the empty sentinel repeats.
        first[i] = pending[row]
        pending[row] = False
    assert not pending.any() and np.count_nonzero(first) == eligible
    return first


def line_words(path):
    """Use translated two-dimensional slices and one byte per undirected line."""
    initial, passed, board = grid()
    live = load(Path(path), "<u8", REFERENCE[40][2])
    assert len(live) == 4_093_353 and np.all(live[:-1] < live[1:])
    ranks = initial.searchsorted(live)
    assert np.array_equal(initial[ranks], live) and passed[ranks].all()
    pending = np.zeros(len(passed), dtype=bool)
    pending[ranks] = True
    first = first_centers(board, pending)
    interior_count = np.count_nonzero(first)
    edge_count = len(live)-interior_count
    del initial, live, ranks, pending

    board[~passed[board]] = -1
    height, width = first.shape

    def shift(dr, dc):
        top, left = RADIUS+dr, RADIUS+dc
        return board[top:top+height, left:left+width]

    center = shift(0, 0)
    assert np.all(center[first] >= 0)
    words = np.empty((4, interior_count), dtype=np.uint8)
    for axis, (dr, dc) in enumerate(((0, 1), (1, 0), (1, 1), (1, -1))):
        line = np.zeros(first.shape, dtype=np.uint8)
        for radius in range(RADIUS, 0, -1):
            a = shift(dr*radius, dc*radius)
            b = shift(-dr*radius, -dc*radius)
            lit = (a >= 0) & (b >= 0) & (a != b)
            lit &= (a != center) & (b != center)
            line <<= 1
            line |= lit
        words[axis] = line[first]
    return words, edge_count


def partition(digits, base, edge_count):
    """Pack a tuple of digits and count how many classes have each size."""
    key = np.zeros(len(digits[0]), dtype=np.uint32)
    for digit in digits:
        key *= base
        key += digit
    _, counts = np.unique(key, return_counts=True)
    sizes, frequencies = np.unique(counts, return_counts=True)
    result = dict(zip(sizes.tolist(), frequencies.tolist(), strict=True))
    if edge_count:
        result[1] = result.get(1, 0)+edge_count
    assert sum(size*number for size, number in result.items()) == len(key)+edge_count
    return result


def histograms(path) -> dict[str, dict[int, int]]:
    """Return size frequencies for all 15 partitions, with free edge singletons."""
    words, edge_count = line_words(path)
    per_axis = np.bitwise_count(words)
    total = per_axis.sum(axis=0, dtype=np.uint8)
    per_radius = [((words >> j) & 1).sum(axis=0, dtype=np.uint8) for j in range(RADIUS)]
    assert np.array_equal(total, sum(per_radius))
    results = {
        "total": partition([total], 25, edge_count),
        "axes": partition(per_axis, 7, edge_count),
        "radii": partition(per_radius, 5, edge_count),
    }
    del per_axis, per_radius, total
    for radius in range(1, RADIUS+1):
        base = 1 << radius
        truncated = words & (base-1)
        results[f"oriented{radius}"] = partition(truncated, base, edge_count)
        # On undirected lines the square group can swap rows with columns
        # and the two diagonals independently. Sort whole words within each pair.
        for i in (0, 2):
            a, b = truncated[i], truncated[i+1]
            truncated[i], truncated[i+1] = np.minimum(a, b), np.maximum(a, b)
        results[f"square{radius}"] = partition(truncated, base, edge_count)
    return results
