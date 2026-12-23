"""Count 13x² + y² + 2z² = 2^e and compare to both halves of Prime Grid."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_cube_control import field, forms
from grid_igusa_code import column_weights
from grid_run_theta import odd_pairs
from grid_sphere_tree import viewer
from mersenne_grid_selection import LAST

GRAM = np.array([[4, 1, 1], [1, 2, 0], [1, 0, 4]], dtype=np.int64)
A = np.array([[-2, 0, 0], [0, -2, 0], [1, 0, 2]])
B = np.array([[-2, -1, -1], [0, 2, 0], [0, 0, 2]])
S = np.array([[1, 0, 0], [-1, -1, 0], [0, 0, 1]])
MOVES = (A, B, S @ B @ S)
SEED = np.array([1, -2, 0])
SAMPLES = (19, 21, 23, 25, 27, 29)


def total(e):
    m = e // 2
    if e % 2 == 0:
        return 1 << (m-2)
    return ((1 << (m-1))+(-1)**m)//3


def points(e):
    """Primitive norm vectors in directions 001, 100, 110. Keep just one sign for each triple."""
    if e % 2:
        start = 5
        directions = (np.empty((0, 3), np.int64), np.array([SEED, -SEED]),
                      np.array([S @ SEED, -S @ SEED]))
    else:
        start = 4
        directions = tuple(np.array([v, -v]) for v in np.array([[0, 0, 1], [1, 0, 0], [1, -1, 0]]))
    assert e >= start
    for _ in range(start, e, 2):
        directions = tuple(
            np.vstack([rows for j, rows in enumerate(directions) if i != j]) @ op.T
            for i, op in enumerate(MOVES)
        )
    # Direction 100 fixes the relative sign of z. The sign of x fixes the last choice.
    selected = directions[1]
    x, b, c = selected[selected[:, 0] > 0].T
    y, z = abs(x+4*c), abs(x+2*b)
    assert np.all(13*x*x+y*y+2*z*z == 1 << e)
    assert len(x) == total(e)
    return x, y, z


def scan(e):
    """Classify a whole strip before clipping it to the HTML's visible range."""
    x, y, z = points(e)
    limit = isqrt((1 << e)//13)
    counts = np.bincount(x, minlength=limit+1)
    primitive = np.zeros(limit+1, bool)
    primitive[x] = np.gcd(y, z) == 1
    labels = np.arange(1, limit+1, 2)
    values = (1 << e)-13*labels**2
    hits = counts[labels] % 2 == 1
    single = counts[labels] == 1
    prime = single & primitive[labels]
    assert np.array_equal(hits, [odd_pairs(int(n)) for n in values])
    assert np.array_equal(prime, [bool(fmpz(int(n)).is_prime()) for n in values])
    if e in SAMPLES:
        visible = values <= LAST
        flags = viewer(e, labels[visible], 13)
        assert np.array_equal(flags, prime[visible])
        print("e, visible, odd, single, prime", e, int(visible.sum()),
              int(hits[visible].sum()), int(single[visible].sum()), int(flags.sum()))
    return labels, values, hits, single, prime


def field_check(maximum=18):
    """Compare the rational 13-isogeny map, binary traces, reduced forms and integer factors."""
    classes = forms(4 << maximum)
    sums = {1: 0}
    totals = np.zeros(4, np.int64)
    for degree in range(2, maximum+1):
        size = 1 << degree
        period = size-1
        powers, logs = field(degree)
        indices = np.arange(period)
        quadratic = 1 ^ powers ^ powers[2*indices % period]
        linear = 1 ^ powers
        regular = (quadratic != 0) & (linear != 0)
        images = (indices[regular]-4*logs[quadratic[regular]]-6*logs[linear[regular]]) % period
        sums[degree] = int(np.bitwise_xor.reduce(powers[images]))
        assert sums[degree] == int(degree >= 4 and degree % 2 == 0)
        if degree % 2:
            continue
        d = degree//2
        h = 2 << d
        trace = np.zeros(period, np.int64)
        for i in range(degree):
            trace ^= powers[(indices << i) % period]
        z = size+1-4*column_weights(trace)
        roots = np.bincount(images, minlength=period)
        assert set(roots) <= {0, 1, 2, 14}
        mark = roots == 1
        bins = (z[mark]+h-1)//4
        counts = np.bincount(bins, minlength=1 << d)
        weighted = np.zeros_like(counts)
        np.bitwise_xor.at(weighted, bins, powers[mark])
        hits = 0
        for i, b in enumerate(range(1, 2*h, 4)):
            a = 2*h-b
            disc = a*b
            scalar = int(classes[disc//169]) if disc % 169 == 0 else 0
            expected = int(classes[disc])-scalar if disc % 13 == 0 else 0
            assert counts[i] == expected
            if b % 8 == 5:
                bit = b == 13*isqrt(b//13)**2 and odd_pairs(a)
                assert weighted[i] == bit == (expected//(degree & -degree) % 2)
                hits += int(bit)
        assert hits % 2 == sums[degree] ^ sums[d]
        totals += [period, len(counts), len(counts)//2, hits]
    print("Even fields, parameters, traces, selected, hits", totals.tolist())


def check():
    for op in MOVES:
        assert np.array_equal(op @ op, 4*np.eye(3))
        assert np.array_equal(op.T @ GRAM @ op, 4*GRAM)
    aggregate = np.zeros(4, np.int64)
    for e in range(4, 32):
        labels, values, hits, single, prime = scan(e)
        if e <= 15:
            x, y, z = points(e)
            direct = set()
            for label, value in zip(labels.tolist(), values.tolist(), strict=True):
                for w in range(1, isqrt(value//2)+1, 2):
                    t = isqrt(value-2*w*w)
                    if t*t+2*w*w == value:
                        direct.add((label, t, w))
            assert set(zip(x, y, z, strict=True)) == direct
        if e in SAMPLES:
            visible = values <= LAST
            aggregate += [visible.sum(), hits[visible].sum(), single[visible].sum(), prime[visible].sum()]
        if e == 27:
            strip = values % 81 == 1
            assert labels[strip & hits].tolist() == [191, 353, 457, 1105, 1487, 2077, 3107]
            assert values[strip & hits & ~prime].tolist() == [25*5_349_739]
    print("Visible, odd, single, prime", aggregate.tolist())
    assert aggregate.tolist() == [6301, 1046, 994, 866]
    field_check()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    check()
    print("CPU seconds", round(process_time()-start, 3))
