"""One two-square test for nine fourfold layers. Check the actual viewer and scaled batches."""
from ctypes import CDLL, c_uint32
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time_ns

from flint import fmpz, nmod_poly
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_prefix_holdout import read_grid, STRIDE, CENTER
from proth_eta import GEN, FIELD, RING, generator, pentagonal, position, triangular

LAYERS = range(1, 10)
K = 1 << 22
SHIFT = 232
LINES = 32


def odd_pairs(n):
    return prod(int(v+1) for p, v in fmpz(n).factor()) % 4 == 2


def parallel(lib):
    """Read only fresh pixels, without wrapping at the left edge of the upper grid."""
    length = CENTER-SHIFT*LINES
    high = 1+SHIFT*LINES+STRIDE*length
    data = viewer_sieve(high, f"""
    for (let s=1; s<={LINES}; s++) {{
        const high = 1+{SHIFT}*s+{STRIDE*length};
        process.stdout.write(primeProgression(high, {length}, {STRIDE}).reverse());
    }}
    """)
    truth = np.frombuffer(data, np.uint8).reshape(LINES, length).astype(bool)
    s = np.arange(1, LINES+1)[:, None]
    k = np.arange(1, length+1)[None, :]
    numbers = 1 + SHIFT*s + STRIDE*k
    eligible = numbers % 24 == 17
    raw = np.zeros_like(truth)
    full = np.zeros(STRIDE, np.uint8)
    exact = np.zeros_like(full)
    parity = np.zeros_like(full)
    for i in range(LINES):
        offset = 1+SHIFT*(i+1)
        lib.full_sieve(offset, full)
        lib.square_sieve(offset, exact, parity)
        assert np.array_equal(full, exact)
        assert np.array_equal(exact[1:length+1], truth[i] & eligible[i])
        raw[i] = parity[1:length+1] & eligible[i]
    assert all(bool(p) == bool(fmpz(int(n)).is_prime())
               for p, n in zip(truth[eligible], numbers[eligible]))
    assert (raw[eligible] | ~truth[eligible]).all()
    extra = raw & ~truth
    both = extra.copy()
    print("Fresh parallel lines, steps, eligible, raw, extra, primes",
          LINES, length, int(eligible.sum()), int(raw.sum()), int(extra.sum()),
          int(truth[eligible].sum()))
    for p, base, direction in [(5, 18, 1), (7, 34, -1)]:
        predicted = (k-base-direction*s) % (p*p) == 0
        assert np.array_equal(predicted, numbers % (p*p) == 0)
        assert not truth[predicted].any()
        matched = extra & predicted
        both &= predicted
        assert matched.any(axis=1).all()
        print("Square, all multiples, extra hits, lines with extra hits",
              p*p, int(predicted.sum()), int(matched.sum()), int(matched.any(axis=1).sum()))
    assert (int(eligible.sum()), int(raw.sum()), int(extra.sum()), int(both.sum())) == (
        95563, 17727, 2124, 28)
    print("Extra hits in both", int(both.sum()))
    return raw, extra


def viewer():
    rows = read_grid()
    steps, _, truth, screened = rows[:4]
    numbers = 1+STRIDE*steps
    keep = numbers % 5 != 0
    assert not truth[~keep].any()
    expected = np.zeros(STRIDE, np.uint8)
    expected[steps] = truth
    result = np.zeros_like(expected)
    parity = np.zeros_like(expected)
    raw = np.zeros_like(expected)
    with TemporaryDirectory() as folder:
        path = Path(folder) / "scan.dylib"
        run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
             "-dynamiclib", str(Path(__file__).with_suffix(".cpp")), "-o", str(path)], check=True)
        lib = CDLL(str(path))
        vec = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS")
        lib.separate.argtypes = lib.screened.argtypes = [vec]
        lib.shared.argtypes = [vec, vec]
        lib.full_sieve.argtypes = [c_uint32, vec]
        lib.square_sieve.argtypes = [c_uint32, vec, vec]
        lib.separate.restype = lib.screened.restype = lib.shared.restype = None
        lib.full_sieve.restype = lib.square_sieve.restype = None
        methods = (lambda: lib.separate(result), lambda: lib.screened(result),
                   lambda: lib.shared(result, parity), lambda: lib.full_sieve(1, result),
                   lambda: lib.square_sieve(1, result, raw))
        times = [[] for _ in methods]
        for i in range(55):
            for j in range(len(methods)):
                which = (i+j) % len(methods)
                start = process_time_ns()
                methods[which]()
                times[which].append((process_time_ns()-start)/1e6)
                assert np.array_equal(expected, result)
        lines = parallel(lib)
    selected = parity[steps].astype(bool) & keep
    assert (int(keep.sum()), int(selected.sum()), int(truth.sum())) == (5824, 1166, 1083)
    assert np.array_equal(parity[steps[keep]], raw[steps[keep]])
    assert all(bool(bit) == odd_pairs(int(n)) for bit, n in zip(raw[steps], numbers))
    print("Viewer, eligible, passes, primes, extra passes after trial through 251",
          len(steps), int(keep.sum()), int(selected.sum()), int(truth.sum()),
          numbers[selected & ~truth.astype(bool) & screened.astype(bool)].tolist())
    for name, segment in [("Grid", steps < STRIDE//2), ("Extension", steps >= STRIDE//2)]:
        passes = raw[steps[segment]].astype(bool)
        primes = truth[segment].astype(bool)
        assert (passes | ~primes).all()
        print(name, "positions, odd parities, square removals, primes",
              int(segment.sum()), int(passes.sum()), int((passes & ~primes).sum()), int(primes.sum()))
    print("Separate, sieve+Proth, shared+Proth, complete sieve, parity+squares, median CPU ms",
          *(round(median(row), 5) for row in times))
    return lines


def series_check(size):
    """Expand the Euler products separately from the lattice-point count."""
    high = 12*(size-1)+13
    counts = np.zeros(size, np.uint8)
    for x in range(3, isqrt(high)+1, 6):
        y = np.arange(2, isqrt(high-x*x)+1, 2)
        y = y[y % 3 != 0]
        counts[(x*x+y*y-13)//12] ^= 1
    euler = nmod_poly(pentagonal(1, size), 2)
    numerator = triangular(3, size)**3
    series = numerator.mul_low(euler.inverse_series_trunc(size), size)
    assert series == nmod_poly(counts.tolist(), 2)
    checked = 0
    for a in range(5, isqrt(high)+1, 12):
        for n in range(17, high//a+1, 24):
            if gcd(a, n) == 1:
                assert counts[(a*n-13)//12] == (odd_pairs(a) and odd_pairs(n))
                checked += 1
    print("Series coefficients, parity comparisons", size, checked)


def index(t, i):
    return (t-1)*K+i+1


def pair_word(hits):
    total = FIELD.zero()
    third = FIELD.zero()
    for t, i in hits:
        x = GEN**index(t, i)
        total += x
        third += x**3
    return total, third


def locate(total, third):
    """Use the same two field moments as the 52-bit eta decoder."""
    if total.is_zero():
        return [] if third.is_zero() else None
    product = (third + total**3)/total
    if product.is_zero():
        indices = [position(total)]
    else:
        roots = RING([product, total, 1]).roots()
        if len(roots) != 2:
            return None
        indices = sorted(position(x) for x, _ in roots)
    if indices[-1] > K*len(LAYERS):
        return None
    return [(1+(j-1)//K, (j-1) % K) for j in indices]


def decoder_checks():
    generator()
    points = [(t, i) for t in LAYERS for i in (0, K-1)]
    rng = Random(64313)
    cases = [()] + [(p,) for p in points] + list(combinations(points, 2))
    for _ in range(128):
        a, b = sorted(rng.sample(range(K*len(LAYERS)), 2))
        cases.append(tuple((1+x//K, x % K) for x in (a, b)))
    for support in cases:
        assert locate(*pair_word(support)) == list(support)
    print("Decoded supplied supports", len(cases))


def annulus(center, width):
    """Compute exactly one contiguous parity interval by scanning just the shell."""
    top = center + 12*width - 7
    assert top < 1 << 50 and center % 12 == 8
    coeffs = np.zeros(width, np.uint8)
    for start in range(3, isqrt(top)+1, 6*65536):
        x = np.arange(start, min(isqrt(top)+1, start+6*65536), 6, dtype=np.int64)
        upper = top-x*x
        # Correct a floating square-root seed in exact integer arithmetic.
        y = np.sqrt(upper).astype(np.int64)
        y -= (y*y > upper)
        y += ((y+1)*(y+1) <= upper)
        assert ((y*y <= upper) & ((y+1)*(y+1) > upper)).all()
        y -= y % 2
        while len(x):
            delta = x*x+y*y-center
            valid = (y > 0) & (delta >= 5)
            values = delta[valid & (y % 3 != 0)]
            assert (values % 12 == 5).all()
            np.bitwise_xor.at(coeffs, (values-5)//12, 1)
            x, y = x[valid], y[valid]-2
    return coeffs


def batch(L, m, width):
    y = L*L << m
    assert L*L < 1 << m and m % 2 and L % 3 and L % 2 and 1 <= width <= K
    assert all(L % (12*i+5) == 0 for i in range(width))
    start = process_time_ns()
    coeffs = [annulus(y << (2*t), width) for t in LAYERS]
    # Use polynomial evaluation, without testing primality to build the moments.
    moments = []
    for beta in (GEN, GEN**3):
        step = beta**K
        value = FIELD.zero()
        for block in reversed(coeffs):
            value = value*step + RING(block.tolist())(beta)
        moments.append(beta*value)
    elapsed = (process_time_ns()-start)/1e6
    start = process_time_ns()
    direct = []
    for t in LAYERS:
        for i in range(width):
            n = 1 + ((y//(12*i+5)) << (2*t))
            if pow(3, (n-1)//2, n) == n-1:
                direct.append((t, i))
    direct_ms = (process_time_ns()-start)/1e6
    hits = []
    proven = []
    for t, block in zip(LAYERS, coeffs):
        for i, bit in enumerate(block):
            a = 12*i+5
            n = 1+((y//a) << (2*t))
            assert gcd(n, a) == 1
            assert bit == (odd_pairs(a) and odd_pairs(n))
            if bit:
                hits.append((t, i))
            if fmpz(n).is_prime():
                proven.append((t, i))
    assert direct == proven and tuple(moments) == pair_word(hits)
    if len(hits) <= 2:
        decoded = locate(*moments)
        assert decoded == hits
        certified = []
        for t, i in decoded:
            n = 1+((y//(12*i+5)) << (2*t))
            if pow(3, (n-1)//2, n) == n-1:
                certified.append((t, i))
        assert certified == [(t, i) for t, i in proven if odd_pairs(12*i+5)]
    if (L, m, width) == (125, 17, 1):
        assert hits == [(6, 0), (8, 0)] and proven == [(6, 0)]
        assert 1+((y//5) << 16) == 13**2 * 158837547929
    print("L, m, raw, prime, projection and direct CPU ms",
          L, m, hits, proven, round(elapsed, 4), round(direct_ms, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    viewer()
    series_check(25000)
    decoder_checks()
    # The last control supplies one real prime and a composite with a squared divisor.
    for values in [(5, 5, 1), (5, 13, 1), (5, 15, 1), (85, 13, 2),
                   (85, 17, 2), (125, 17, 1)]:
        batch(*values)
