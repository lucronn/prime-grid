"""Maximal runs among Prime Grid labels, held-out shifts and two large progressions."""
from math import isqrt
from sys import argv
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_seven_pixels import EXPONENTS, TABLE, lifted, pixels
from grid_strip_holdout import small_primes
from mersenne_grid_selection import LAST, WIDTH


def triples(row):
    return row[:-2] & row[1:-1] & row[2:]


def visible(e):
    """Find all signed shifts h giving three consecutive prime pairs."""
    x, lower, first = pixels(e)
    y, higher, second = pixels(e+2)
    assert x[0] == 3 and y[0] <= 2*x[0]+615
    starts = np.flatnonzero(triples(first))
    # Include both signs so a step of 12 can also cross zero.
    signed = set(map(int, y[second]))
    signed.update(-v for v in list(signed))
    targets = [v for v in signed if v+12 in signed and v+24 in signed]
    shifts = {}
    for i in starts:
        for top in targets:
            h = int((top-2*x[i])//3)
            shifts.setdefault(h, []).append(int(i))
    assert all(h % 5 == 0 for h in shifts)
    print("Visible triples at power", e, sorted(shifts.items()))

    # Replay the repeated shift separately against every eligible pair.
    mapped = 2*x+615
    size = int(np.count_nonzero(mapped <= y[-1]))
    index = (mapped[:size]-y[0])//6
    assert np.array_equal(y[index], mapped[:size])
    paired = first[:size] & second[index]
    assert np.flatnonzero(triples(paired)).tolist() == shifts[205]
    assert not np.any(triples(paired)[:-1] & paired[3:])
    start, = shifts[205]
    print("Compared and paired", size, int(paired.sum()))
    for row in (lower[start:start+3], higher[index[start:start+3]]):
        print("Value and coordinates", [(int(v), int((LAST-v) % WIDTH),
                                          int((LAST-v)//WIDTH)) for v in row])
    return shifts, start, lower[:size], higher[index], first[:size], second[index]


def controls():
    active = [q for q in small_primes(405) if q > 5 and pow(14, q//2, q) == 1]
    return [h for h in range(5, 406, 20) if all(h % q for q in active)]


def fresh_flags(e, labels):
    n = (1 << e)-7*labels**2
    assert np.all(n > 1 << (e-1))
    screen = np.ones(len(n), bool)
    for q in small_primes(997):
        if q <= 3 or pow(14, q//2, q) != 1:
            continue
        zeros = np.flatnonzero(n[:q] % q == 0)
        assert len(zeros) == 2
        for k in zeros:
            screen[k::q] = False
    flags = np.array([bool(fmpz(int(t)).is_prime()) for t in n])
    assert np.all(~flags | screen)
    return flags, screen


def fresh(e):
    # Use a common range with every number in the upper half of its power interval.
    x = np.arange(3, (isqrt((1 << (e+1))//7)-3*405)//2+1, 6)
    y = 2*x[0]+3*5+12*np.arange(len(x)+100)
    first, eligible = fresh_flags(e, x)
    second, other = fresh_flags(e+2, y)
    counts = []
    for h in controls():
        offset = (h-5)//4
        window = slice(offset, offset+len(x))
        assert np.array_equal(y[window], 2*x+3*h)
        pair = first & second[window]
        pool = eligible & other[window]
        counts.append([pair.sum(), triples(pair).sum(), pool.sum(), triples(pool).sum()])
    return len(x), np.array(counts)


def holdout():
    target = controls().index(205)
    assert len(controls()) == 16
    total = np.zeros(4, np.int64)
    expected = 0
    positions = 0
    for e in (31, 35, 39, 43):
        size, rows = fresh(e)
        hit = rows[target]
        other = rows.sum(axis=0)-hit
        estimate = hit[2]*other[0]/other[2]
        print(e, size, hit.tolist(), other.tolist(), round(estimate, 3))
        expected += estimate
        total += hit
        positions += size
    assert positions == 175_052
    assert total.tolist() == [2478, 0, 13746, 115]
    assert 2469.31 < expected < 2469.33
    print("Total positions, pairs, runs, control estimate",
          positions, total[0], total[1], round(expected, 3))
    return positions, total, expected


def find_run():
    """First nonnegative length-three run on both trial screens at shift -111."""
    with np.load(TABLE) as archive:
        assert tuple(archive["exponents"]) == EXPONENTS
        p, gap, left, right = archive["columns"].astype(np.int64).T
        bounds = archive["bounds"]
    delta = -111
    assert p[(left-right-delta) % p == 0].tolist() == [5, 11, 13, 33721]
    masks = []
    for center, shift, (start, stop) in zip((left, right), (0, delta), bounds, strict=True):
        flags = np.ones(100_000, bool)
        assert start <= shift and len(flags)+shift <= stop
        for q, a, b in zip(p, (gap-center-shift) % p, (-gap-center-shift) % p, strict=True):
            flags[a::q] = False
            flags[b::q] = False
        masks.append(flags)
    first = int(np.flatnonzero(triples(masks[0] & masks[1]))[0])
    for center, j in ((left, first), (right, first+delta)):
        assert [((k+center[0])**2-gap[0]**2) % 5 == 0 for k in range(j-1, j+4)] == [
            True, False, False, False, True]
    assert first == 64_804
    print("First screened run on each progression", first, first+delta)
    return first, first+delta


def deeper(starts):
    """Check six individual values by gcd against every prime through 2^24-1."""
    modulus = fmpz.primorial_ui((1 << 24)-1)
    root = lifted((max(EXPONENTS)-3)//2-28)
    for e, first in zip(EXPONENTS, starts, strict=True):
        r = (e-3)//2-28
        unit = fmpz(1) << (r-1)
        x = root & (unit-1)
        k = (-int(x % 3)*pow(2, 1-r, 3)) % 3
        label = (x+(3*first+k)*unit) % modulus
        stride = 3*unit % modulus
        power = pow(fmpz(2), e, modulus)
        for i in range(3):
            value = (power-7*label*label) % modulus
            divisor = value.gcd(modulus)
            print(e, first+i, "gcd", divisor)
            assert divisor == 1
            label = (label+stride) % modulus


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    assert visible(23)[0].keys() & visible(27)[0].keys() == {205}
    holdout()
    starts = find_run()
    if "--deep" in argv:
        deeper(starts)
    print("CPU seconds", round(process_time()-started, 3))
