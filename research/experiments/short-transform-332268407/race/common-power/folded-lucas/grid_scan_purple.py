"""Count full-height six-column overlays on the original Prime Grid."""
from heapq import nlargest
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_scan_winners import address, scan
from grid_strip_holdout import LAST, PRIMES, ROWS, SPAN, WIDTH

GAPS = range(2310, WIDTH-SPAN+1, 2310)
FIRST = (ROWS+1) % 7 + 1
STARTS = range(FIRST, WIDTH-SPAN+1, 7)


def upper_counts():
    """Sieve once for the 14 reference shifts and the compressed band search."""
    totals = {gap: np.zeros(WIDTH-gap, dtype=np.int64) for gap in GAPS}
    packed = np.empty((WIDTH, (ROWS+1)//16), dtype=np.uint8)
    for start in range(0, ROWS, 128):
        stop = min(start+128, ROWS)
        low = LAST-stop*WIDTH+1
        flags = np.ones((stop-start)*WIDTH, dtype=bool)
        for p in PRIMES:
            first = max(p*p, low+(-low) % p)
            flags[first-low::p] = False
        rows = flags[::-1].reshape(-1, WIDTH)
        # Above the center every prime is odd. In two successive rows a
        # given column has only one eligible cell. Even shifts preserve it.
        pairs = rows[::2].copy()
        pairs[:len(rows)//2] |= rows[1::2]
        packed[:, start//16:(stop+15)//16] = np.packbits(pairs.T, axis=1)
        for gap, counts in totals.items():
            counts += (rows[:, :-gap] & rows[:, gap:]).sum(axis=0, dtype=np.int32)
    return totals, packed


def full_ranking(packed, middle, reference):
    def band_bits(left):
        # Reflection reverses the order of both strips equally. Store
        # their reflected columns in ascending order on both sides.
        top = packed[left:left+SPAN].tobytes()
        lower = packed[WIDTH-left-SPAN:WIDTH-left].tobytes()
        center = np.packbits(middle[left:left+SPAN]).tobytes()
        return int.from_bytes(top+lower+center, "little")

    masks = {x: band_bits(x) for x in STARTS}
    for count, left, gap, *_ in reference:
        assert (masks[left] & masks[left+gap]).bit_count() == count

    # Odd shifts switch parity even across the fold. Only the two
    # occurrences of prime 2 can participate in such an overlap.
    def scores():
        for i, left in enumerate(STARTS):
            mask = masks[left]
            for right in STARTS[i+2::2]:
                yield (mask & masks[right]).bit_count(), left, right

    top = nlargest(10, scores(), key=lambda r: (r[0], -r[1], -r[2]))
    assert top[-1][0] > 2
    shortlist = {(x, x+gap) for _, x, gap, live, *_ in reference if gap == 30030 and live == 11}
    print("All snapped pairs, even shifts", len(STARTS)*(len(STARTS)-1)//2,
          sum(len(STARTS[i+2::2]) for i in range(len(STARTS))))
    print("Full top ten", top)
    print("Shortlist retained", sum((x, y) in shortlist for _, x, y in top))
    return top[0]


def bands(values):
    return np.lib.stride_tricks.sliding_window_view(values, SPAN).sum(axis=1)


def rank_pairs():
    # A rule using only coordinates. Of the fourteen gaps, only 30030
    # preserves a further prime divisor, 13. Test its cleanest bands first.
    columns = np.arange(WIDTH)
    clear = np.gcd(LAST-columns, WIDTH) == 1
    choices = {}
    for gap in GAPS:
        possible = bands(clear[:-gap] & clear[gap:])
        live = possible+possible[::-1]
        assert live.max() == 11
        choices[gap] = live

    totals, packed = upper_counts()
    middle = np.array([fmpz(1+abs(x-ROWS)).is_prime() for x in range(WIDTH)], dtype=bool)
    rankings = []
    for gap, counts in totals.items():
        top = bands(counts)
        bottom = top[::-1]
        center = bands(middle[:-gap] & middle[gap:])
        full = top+center+bottom
        assert np.array_equal(full, full[::-1])
        if gap == 2310:
            sample = np.arange(7914, 8994, 6)-gap
            assert sample[top[sample].argmax()]+gap == 8706 and max(top[sample]) == 1667
            assert sample[full[sample].argmax()]+gap == 8622 and max(full[sample]) == 3045
            assert (full[sample] > full[8706-gap]).sum() == 10
        if gap == 30030:
            assert (top[1062], center[1062], bottom[1062]) == (1844, 1, 1503)
        starts = range(FIRST, len(full), 7)
        for left in starts:
            rankings.append((int(full[left]), left, gap, int(choices[gap][left]),
                             int(top[left]), int(center[left]), int(bottom[left])))
        print("Gap, bands, maximum", gap, len(starts), max(full[FIRST::7]))
    rankings.sort(key=lambda r: (-r[0], r[1], r[2]))
    for name, selected in (
        ("11 clear", [r for r in rankings if r[3] == 11]),
        ("30030 and 11 clear", [r for r in rankings if r[2] == 30030 and r[3] == 11]),
    ):
        print(name, "kept, total, top ten retained", len(selected), len(rankings),
              sum(r in selected for r in rankings[:10]))
    print("Total, left, gap, clear, upper, center, lower", rankings[:5])
    total, left, right = full_ranking(packed, middle, rankings)
    return total, left, right


def verify(best):
    total, left, right = best
    per_row = []
    for y in range(WIDTH):
        matches = 0
        for x in range(left, left+SPAN):
            if (fmpz(address("column", x, y)).is_prime()
                    and fmpz(address("column", x+right-left, y)).is_prime()):
                matches += 1
        per_row.append(matches)
    print("Upper, center, lower", sum(per_row[:ROWS]), per_row[ROWS], sum(per_row[ROWS+1:]))
    assert sum(per_row) == total
    windows = np.convolve(per_row, np.ones(28, dtype=int), mode="valid")
    print("Best 28 rows, start, matches", windows.argmax(), windows.max())
    # Challenge the winning source with every destination in the actual viewer.
    worker = scan("column", left)
    assert worker["count"] >= total
    if worker["to"] == right:
        assert worker["count"] == total


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    winner = rank_pairs()
    print("Ranking CPU seconds", process_time()-started)
    verify(winner)
