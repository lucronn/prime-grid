"""Recompute and verify the extended screen for 1 + 4^j 3^p."""
from hashlib import sha256
from math import ceil, exp, expm1, gcd, log, log1p, prod
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

import grid_eisenstein_slice as grid

MASK = Path(__file__).with_suffix(".bits")
DIGEST = "4fa1d6cb01293f85d807797bbcc72f37ea3b0ca175aba68fde37a0acfce0bb8e"
ROW_BYTES = grid.WIDTH//8
COUNTS = {4096: 15_240_251, 8192: 14_331_471, 16384: 13_372_463, 32768: 12_564_754}


def unpack(packed):
    for i in range(0, len(packed), ROW_BYTES):
        yield int.from_bytes(packed[i:i+ROW_BYTES], "little")


def rows():
    """Yield (p, survivor bits) in increasing p order with column j at bit j-1."""
    packed = MASK.read_bytes()
    exponents = grid.prime_range(grid.P, grid.LAST)
    if len(packed) != ROW_BYTES*len(exponents) or sha256(packed).hexdigest() != DIGEST:
        raise ValueError("Unexpected Eisenstein mask length or digest")
    yield from zip(exponents, unpack(packed), strict=True)


def patterns(divisors):
    """A shift of each repeated strike pattern covers an entire row."""
    for q in divisors:
        if q % 3 == 2:
            continue
        value, target, strike = 1, (q-1)//3, None
        for h in range(1, q):
            value = value*4 % q
            if value == target:
                strike = h
            if value == 1:
                break
        if strike is not None:
            copies = (grid.WIDTH+h-1)//h
            yield h, strike, ((1 << (copies*h))-1)//((1 << h)-1)


def transferred(exponents):
    initial = grid.transferred(exponents)
    assert sha256(initial).hexdigest() == grid.DIGEST
    cells = list(unpack(initial))
    assert sum(x.bit_count() for x in cells) == COUNTS[grid.LIMIT]
    expected = float(COUNTS[grid.LIMIT])
    for end in (8192, 16384, 32768):
        divisors = grid.prime_range(end//2+1, end)
        strikes = list(patterns(divisors))
        for row, p in enumerate(exponents):
            excluded = 0
            for h, c, repeated in strikes:
                excluded |= repeated << ((p*c-1) % h)
            cells[row] &= ~excluded
        expected *= prod(1-1/q for q in divisors)
        count = sum(x.bit_count() for x in cells)
        assert count == COUNTS[end]
        print("Cutoff, strike classes, survivors, generic estimate, ratio",
              end, len(strikes), count, expected, count/expected)
    return b"".join(x.to_bytes(ROW_BYTES, "little") for x in cells)


def independent(exponents):
    """Construct every row from scratch, bypassing the p=1 strike transfer."""
    p = np.array(exponents, dtype=np.int64)
    high, low = np.divmod(p-grid.P, 256)
    active = np.ones((len(p), grid.WIDTH), dtype=bool)
    for q in range(5, max(COUNTS)+1, 2):
        if not fmpz(q).is_prime():
            continue
        # Negative values denote missing powers. If no repeat fits, each
        # position occurs at most once and the next stride leaves the row.
        column = np.full(q, -1, dtype=np.int32)
        value = 1
        for stride in range(1, grid.WIDTH+1):
            value = 4*value % q
            column[value] = stride-1
            if value == 1:
                break
        # Separate high and low digits of p-grid.P to reuse inverse powers.
        lows = np.array([pow(3, -i, q) for i in range(256)], dtype=np.int64)
        highs = np.array([pow(3, -(grid.P+256*i), q)
                          for i in range(int(high.max())+1)], dtype=np.int64)
        first = column[-lows[low]*highs[high] % q]
        r = np.flatnonzero(first >= 0)
        j = first[r]
        while len(r):
            active[r, j] = False
            j += stride
            keep = j < grid.WIDTH
            r, j = r[keep], j[keep]
    assert active[0].sum() == 3052 and active[-1].sum() == 3055
    return np.packbits(active, bitorder="little").tobytes()


def modeled(limit):
    count = COUNTS[limit]
    survival = prod(1-1/q for q in grid.prime_range(2, limit))
    low = 1/((grid.LAST*log(3)+grid.WIDTH*log(4)+log(2))*survival)
    high = 1/((grid.P*log(3)+log(4))*survival)
    for rate in (low, high):
        half = ceil(-log(2)/log1p(-rate))
        print("Cutoff, rate, P(any), tests at 50%, seconds each", limit,
              rate, -expm1(count*log1p(-rate)), half, 31536000/half)

    def bound(scale):
        v = scale*low/(1-scale*low)
        return exp(count*log1p(-scale*high))*(count*v + count*(count-1)//2*v*v)

    print("Independent model lower bound for one or two", bound(1))
    for outside in (0., 5.):
        inside = 1.
        assert bound(inside) > 0.5 > bound(outside)
        for _ in range(50):
            mid = (outside+inside)/2
            if bound(mid) >= 0.5:
                inside = mid
            else:
                outside = mid
        print("Rate scale at 50% crossing", inside)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for mask generation")
    ctx.threads = 1
    start = process_time()
    exponents = grid.prime_range(grid.P, grid.LAST)
    assert len(exponents) == 4096 and grid.LIMIT == 4096
    actual = transferred(exponents)
    assert sha256(actual).hexdigest() == DIGEST
    assert actual == independent(exponents)
    if not MASK.exists():
        with TemporaryDirectory(dir=MASK.parent) as folder:
            temporary = Path(folder)/MASK.name
            temporary.write_bytes(actual)
            MASK.hardlink_to(temporary)
    assert MASK.read_bytes() == actual
    per_row = []
    occupied = 0
    for _, bits in rows():
        per_row.append(bits.bit_count())
        occupied |= bits
    assert sum(per_row) == COUNTS[32768]
    assert occupied == sum(1 << (j-1) for j in range(1, grid.WIDTH+1) if gcd(j, 6) > 1)
    print("Empty columns, row range", grid.WIDTH-occupied.bit_count(), min(per_row), max(per_row))
    print("Verified SHA-256", DIGEST)
    modeled(4096)
    modeled(32768)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
