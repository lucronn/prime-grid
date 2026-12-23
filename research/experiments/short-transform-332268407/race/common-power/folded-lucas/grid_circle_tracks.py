"""Read up to four marks from seven progressions, then use an integer lift on one finalist."""
from collections import Counter
from math import gcd, isqrt
from random import Random
from time import perf_counter

from flint import arb, ctx, fmpz, fq_default_ctx, fq_default_poly_ctx
import numpy as np

from grid_circle_single import LENGTH, Q, RESIDUE, bounds, single_row
from grid_record_pixels import LAST, viewer_rows

ROWS = 7
BITS = 27
FIELD = fq_default_ctx(2, BITS, "a")
RING = fq_default_poly_ctx(FIELD)
ODD = (1, 3, 5, 7)


def probability():
    bounds()
    a, b, f = map(arb, ("1.62860429e-8", "1.62860529e-8", "8.592164e-10"))
    assert (ROWS+1)*LENGTH == 1 << BITS
    for k in range(10):
        assert k*(5-k) <= 6*int(1 <= k <= 4)
    mean = ROWS*LENGTH*a
    pairs = ROWS*(arb("1.24")+ROWS-1)*(LENGTH*b)**2
    extras = ROWS*LENGTH*f
    chance = (4*mean-pairs)/6-extras
    print("Seven rows: expected primes lower, pairs upper, extras upper", mean, pairs, extras)
    print("Lower bound for a verified output with exact reads", chance)
    assert chance > arb("0.54358317")


def element(label):
    assert 0 <= label < 1 << BITS
    return FIELD([(label >> i) & 1 for i in range(BITS)])


def unpack(value):
    return sum(int(bit) << i for i, bit in enumerate(value.to_list()))


def shift(vector, label):
    """Multiply by Ψ(label) in the algebra with three square-zero variables."""
    result = vector.copy()
    power = element(label)
    for bit in (1, 2, 4):
        for j in range(8):
            if j & bit:
                result[j] += power*result[j ^ bit]
        power = power**2
    return result


def aggregate(bits, starts, stride, length):
    """Evaluate the factored kernel against a bounded table of Gaussian parities."""
    assert len(starts) == ROWS and 0 < length <= LENGTH and length & (length-1) == 0
    assert stride > 0 and max(starts)+(length-1)*stride < len(bits)

    def block(first, width):
        if width == 1:
            return [FIELD(int(bits[first]))]+[FIELD.zero()]*7
        half = width//2
        left = block(first, half)
        right = shift(block(first+half*stride, half), half)
        return [a+b for a, b in zip(left, right)]

    total = [FIELD.zero()]*8
    for row, start in enumerate(starts, 1):
        lifted = shift(block(start, length), row*length)
        total = [a+b for a, b in zip(total, lifted)]
    return [total[j] for j in ODD]


def moments(labels):
    points = [element(key) for key in labels]
    return [sum((x**j for x in points), FIELD.zero()) for j in ODD]


def solve(rows):
    """Unique solution of a linear system of size at most four, or None if singular."""
    for j in range(len(rows)):
        pivot = next((i for i in range(j, len(rows)) if not rows[i][j].is_zero()), None)
        if pivot is None:
            return None
        rows[j], rows[pivot] = rows[pivot], rows[j]
        rows[j] = [v/rows[j][j] for v in rows[j]]
        for i, row in enumerate(rows):
            if i != j and not row[j].is_zero():
                rows[i] = [v+row[j]*w for v, w in zip(row, rows[j])]
    return [row[-1] for row in rows]


def recover(odd, length):
    """Always verify any returned position. More than four marks can imitate a sparse set."""
    sums = [FIELD.zero()]*9
    for j, value in zip(ODD, odd, strict=True):
        sums[j] = value
    for j in (2, 4, 6, 8):
        sums[j] = sums[j//2]**2
    for k in range(4, 0, -1):
        coefficients = solve([sums[1+i:2+i+k] for i in range(k)])
        if coefficients is None:
            continue
        roots = RING(coefficients+[FIELD.one()]).roots()
        labels = sorted(unpack(root) for root, multiplicity in roots)
        if len(labels) != k or labels[0] < length or labels[-1] >= (ROWS+1)*length:
            return []
        return labels if moments(labels) == odd else []
    return []


def weighted_row(cap, start=0):
    """Integer coefficients in a bounded interval, with odd-coordinate weights."""
    maximum = Q*cap+RESIDUE
    assert 0 <= start <= cap and maximum < 1 << 40
    y = np.arange(4, isqrt(maximum)+1, 4, dtype=np.int64)
    offsets = (y[y*y % Q == 16]**2-16)//Q
    sums = np.zeros(cap-start+1, np.int64)
    count = np.zeros(cap-start+1, np.int32)
    for x in range(1, isqrt(maximum)+1, 2):
        if x*x % Q != 1:
            continue
        base = (x*x-1)//Q
        first = offsets.searchsorted(start-base)
        last = offsets.searchsorted(cap-base, side="right")
        ids = base-start+offsets[first:last]
        sums[ids] += x
        count[ids] += 1
    return sums, count


def accepts(n, value):
    if not (value > 0 and value % 2 and value*value < n):
        return False
    square = n-value*value
    return isqrt(square)**2 == square and gcd(n, value) == 1


def visible():
    cap = (LAST-RESIDUE)//Q
    maximum = Q*cap+RESIDUE
    start = perf_counter()
    sums, count = weighted_row(cap)
    marks = (sums & 1).astype(np.uint8)
    assert np.array_equal(count & 1, marks)
    single = int(np.count_nonzero(count == 1))
    marked = np.flatnonzero(marks)
    verified = np.zeros(cap+1, np.uint8)
    for idx in marked.tolist():
        verified[idx] = accepts(Q*idx+RESIDUE, int(sums[idx]))
    elapsed = perf_counter()-start
    start = perf_counter()
    raw = viewer_rows(f"process.stdout.write(primeProgression({maximum},{cap+1},{Q}).reverse());")
    prime = np.frombuffer(raw, np.uint8)
    print("Weighted grid seconds, HTML flags including Node launch", elapsed, perf_counter()-start)
    assert np.array_equal(verified, prime)
    print("Visible labels, marks, singletons, verified primes", cap+1, len(marked), single, prime.sum())
    for condition in (count == 1, count > 1):
        idx = int(np.flatnonzero(condition & (marks != prime))[0])
        n = Q*idx+RESIDUE
        print("Rejected mark", n, int(count[idx]), int(sums[idx]), gcd(n, int(sums[idx])))
    for idx in Random(2141).sample(range(cap+1), 10000):
        assert bool(fmpz(RESIDUE+Q*idx).is_prime()) == bool(verified[idx])
    return sums, marks, prime


def grid_tests(sums, marks, prime):
    # Compare the first 98,304 entries with a separate carry-free binary product.
    cap = 3*(1 << 15)-1
    series = single_row(cap)
    assert series.to_bytes((cap+8)//8, "little") == np.packbits(marks[:cap+1], bitorder="little").tobytes()
    rng = Random(9699690)
    x = 1 << 20
    assert 3*x < len(sums)
    for length in (2, 4, 8):
        stats = Counter()
        for trial in range(256):
            starts = [rng.randrange(x, 2*x) for _ in range(ROWS)]
            if trial == 0:
                starts[-1] = starts[0]
            stride = rng.randint(1, x//length)
            odd = aggregate(marks, starts, stride, length)
            labels = [r*length+i for r, start in enumerate(starts, 1) for i in range(length)
                      if marks[start+i*stride]]
            assert moments(labels) == odd
            decoded = recover(odd, length)
            if len(labels) <= 4:
                assert decoded == labels
                stats["within capacity"] += 1
            else:
                stats["over capacity"] += 1
            if decoded:
                row, i = divmod(decoded[0], length)
                idx = starts[row-1]+i*stride
                n, value = RESIDUE+Q*idx, int(sums[idx])
                result = accepts(n, value)
                assert result == bool(prime[idx]) == bool(fmpz(n).is_prime())
                stats["prime" if result else "rejected"] += 1
                if len(labels) > 4:
                    stats["aliases"] += 1
        print("Grid columns per row, 256 batches", length, stats)


def wide_tests():
    """Synthetic nonzero marks at the real position width. No prize-scale prime flags."""
    rng = Random(2310)
    for k in range(5):
        for trial in range(128):
            keys = rng.sample(range(LENGTH, (ROWS+1)*LENGTH), k)
            if trial == 0 and k >= 2:
                keys[:2] = [LENGTH, (ROWS+1)*LENGTH-1]
            if trial == 1 and k == 4:
                keys = list(range(LENGTH, LENGTH+4))
            assert recover(moments(keys), LENGTH) == sorted(keys)
            total = [FIELD.zero()]*8
            for key in keys:
                row, i = divmod(key, LENGTH)
                vector = [FIELD.one()]+[FIELD.zero()]*7
                for j in range(24):
                    if not (i >> j) & 1:
                        vector = shift(vector, 1 << j)
                vector = shift(vector, (row+1)*LENGTH-1)
                total = [a+b for a, b in zip(total, vector)]
            assert [total[j] for j in ODD] == moments(keys)
    print("Full-width synthetic sets tested", 640)
    # Twelve marks in a four-dimensional binary face can imitate the other four.
    face = list(range(LENGTH, LENGTH+16))
    assert moments(face[4:]) == moments(face[:4])
    assert recover(moments(face[4:]), LENGTH) == face[:4]
    print("Over-capacity alias reproduced", face[:4])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    ctx.prec = 160
    probability()
    wide_tests()
    grid_tests(*visible())
