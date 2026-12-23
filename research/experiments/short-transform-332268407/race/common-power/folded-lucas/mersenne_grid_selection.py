"""Replay the actual pixel grid as a selection rule for Mersenne exponents."""

from collections import Counter
from hashlib import sha256
from math import gcd, isqrt, sqrt
from pathlib import Path
from runpy import run_path
from struct import unpack
from time import process_time
from zlib import decompressobj

import numpy as np
from flint import fmpz

from principal_mersenne_sign_return_sieve import (
    EXCLUDED, FIRST, REMAINING, STOP, direct, eligible, prime_table, prior,
    remove_verified, trace_check,
)

GRID = Path.home() / "Pictures/Prime Grid/Prime Grid.png"
DIGEST = "cb98d8f1ec5c481472ba87847ed15b4cca82ffce130e76cf1653e15e4a5ef7a6"
WIDTH = 32_767
D = WIDTH-1
LAST = (WIDTH*WIDTH+1)//2
PREFIX = Path(__file__).resolve().parents[2] / "ll-prefix"
RADIUS = 6
POSITIONS = (0, 3, 8, 16, 27, 40, 56)
FRESH = "f953a5a3423ca6fe1c075c667a147b582f2731750d1211989f127d5fa191696f"
AFTER_BOTH = "692f47554f33e9c528043b5ff34d95d146a67ae4d767af9829693546cf1ba80a"
# Direct PrimeNet exponent reports for the three rarest 9 by 9 historical patterns.
REPORTS = {
    338_056_517: (1_211_491_111_633_799, 133_184_520_852_501_857),
    368_019_317: (13_984_734_047,),
    368_220_617: (10_227_058_834_819_616_133_353,),
    438_550_997: (19_646_207_563_607,),
    429_531_701: (320_954_918_158_972_561,),
    478_814_321: (187_556_385_805_420_844_183,),
}


def obstruction():
    """A certificate on M itself, distinct from a pattern at its exponent."""
    valid = []
    for d in range(455):
        if all(any(gcd(pow(2, p, 455)-1+(j-i)*d, 455) > 1
                   for j in range(4) if j != i)
               for p in (1, 5, 7, 11) for i in range(4)):
            valid.append(d)
    assert D % 455 == 6 and 6 in valid
    assert len(valid) == 32
    assert [m for m in range(1, 13) if (2**m-2) % 455 in valid] == [3]
    for p in (2, 3, 5, 7, 11, 13):
        n = 2**p-1
        for i in range(4):
            assert any(x < 2 or not fmpz(x).is_prime()
                       for x in (n+(j-i)*D for j in range(4)))
    assert all(fmpz(67+30*i).is_prime() for i in range(4))
    assert 67+2*30 == 2**7-1
    print("covered residues up to sign", [d for d in valid if d < 228])
    print("Mersenne columns", sorted((LAST+1-2**i) % WIDTH
                                      for i in range(15) if gcd(i, 15) == 1))


def current():
    old = prior()
    pairs = eligible(old)
    hits = pairs[direct(pairs, 32)]
    assert sha256(hits).hexdigest() == EXCLUDED
    exponents = remove_verified(old, hits)
    assert len(exponents) == 7_347_215 and sha256(exponents).hexdigest() == REMAINING
    return exponents


def pixels():
    """Stream the screen region, unpacking only the prime bit of each index."""
    stride = 1+(WIDTH+1)//2
    y = 0
    buffer = b""
    decoder = decompressobj()
    with GRID.open("rb") as f:
        assert f.read(8) == b"\x89PNG\r\n\x1a\n"
        while True:
            size, tag = unpack(">I4s", f.read(8))
            body = f.read(size)
            f.read(4)
            if tag == b"IEND":
                return
            if tag != b"IDAT":
                continue
            buffer += decoder.decompress(body)
            while len(buffer) >= 128*stride:
                packed = np.frombuffer(buffer[:128*stride], np.uint8).reshape(128, stride)
                buffer = buffer[128*stride:]
                assert not packed[:, 0].any()
                raw = np.empty((128, WIDTH+1), dtype=bool)
                raw[:, ::2] = packed[:, 1:] >= 32
                raw[:, 1::2] = (packed[:, 1:] & 15) >= 2
                yield y, raw[:, :WIDTH]
                y += 128


def offsets(radius, color):
    """Only positions coprime to six can be bright in these exponent ranges."""
    points = []
    for dy in range(-radius, radius+1):
        for dx in range(-radius, radius+1):
            if max(abs(dx), abs(dy)) != radius:
                continue
            if (color-dy*WIDTH-dx) % 6 in (1, 5):
                points.append((dy, dx))
    assert len(points) == POSITIONS[radius]-POSITIONS[radius-1]
    return points


def scalar(p):
    """Recover the same signature from literal integers, without reading the image."""
    x = (LAST-p) % WIDTH
    code = int(p % 6 == 5)
    for radius in range(1, RADIUS+1):
        for dy, dx in offsets(radius, p % 6):
            n = p-dy*WIDTH-dx
            bright = 0 <= x+dx < WIDTH and n >= 2 and fmpz(n).is_prime()
            code = 2*code+int(bright)
    return code


def encode(values):
    """Exact centered square patches. Off-grid positions are dark."""
    assert sha256(GRID.read_bytes()).hexdigest() == DIGEST
    result = np.zeros(len(values), dtype=np.uint64)
    done = 0
    run = np.zeros(len(values), dtype=bool)
    tail = np.zeros((2*RADIUS, WIDTH), dtype=bool)
    for top, rows in pixels():
        first = top-RADIUS
        if LAST-first*WIDTH < FIRST:
            break
        board = np.vstack((tail, rows))
        tail = rows[-2*RADIUS:]
        lo, hi = np.searchsorted(values, [LAST-(first+128)*WIDTH+1, LAST-first*WIDTH+1])
        if hi == lo:
            continue
        p = values[lo:hi]
        board = np.pad(board, ((0, 0), (RADIUS, RADIUS)))
        y, x = np.divmod(LAST-p, WIDTH)
        x = x.astype(np.int32)+RADIUS
        y = y.astype(np.int32)-first+RADIUS
        assert board[y, x].all()
        # Exact maximal runs on the up-right diagonal, independent of signature encoding.
        for slot in range(4):
            member = (p % 5 == slot+1)
            for j in range(-slot, 4-slot):
                if j:
                    member &= board[y-j, x+j]
            run[lo:hi] |= member
        for color in (1, 5):
            subset = (p % 6 == color)
            a, b = y[subset], x[subset]
            bits = np.full(len(a), int(color == 5), dtype=np.uint64)
            for r in range(1, RADIUS+1):
                for dy, dx in offsets(r, color):
                    bits <<= 1
                    bits |= board[a+dy, b+dx]
            result[lo:hi][subset] = bits
        done += hi-lo
    assert done == len(values)
    for i in np.linspace(0, len(values)-1, 257, dtype=int):
        assert result[i] == scalar(int(values[i]))
    members = values[run]
    assert sha256(members).hexdigest() == "77d5bac91f9db553bae8f0f8e88e2d5a304a6fb303c9f0c7eee67ba08aa84dcd"
    print("position and color", Counter((p % 5, p % 6) for p in map(int, members)))
    return result, run


def minimum_cost(positives, population, target):
    """Fewest accepted records if whole signature classes are kept."""
    cost = [0]+[len(population)+1]*target
    for label, count in Counter(positives).items():
        mass = int(np.searchsorted(population, label, side="right")
                   -np.searchsorted(population, label))
        for k in range(target, 0, -1):
            cost[k] = min(cost[k], cost[max(0, k-count)]+mass)
    return cost[target]


def match_counts(axes, labels):
    low = np.searchsorted(axes, labels)
    return np.searchsorted(axes, labels, side="right")-low


def sizes(spectrum):
    """Count equal adjacent values in chunks, preserving runs at chunk boundaries."""
    total = small = 0
    least = len(spectrum)
    start = 0
    for i in range(1, len(spectrum), 1 << 18):
        stop = min(i+(1 << 18), len(spectrum))
        cuts = np.flatnonzero(spectrum[i:stop] != spectrum[i-1:stop-1])+i
        if not len(cuts):
            continue
        counts = np.diff(cuts, prepend=start)
        total += len(counts)
        least = min(least, counts.min())
        small += counts[counts < 67].sum()
        start = cuts[-1]
    tail = len(spectrum)-start
    return total+1, min(least, tail), small+(tail if tail < 67 else 0)


def evaluate(codes):
    groups = run_path(str(PREFIX/"screen.py"))["sets"]()
    early = [p for p in groups["old_primes"] if p > RADIUS*(WIDTH+1)+3]
    later = groups["new_primes"]
    negative = groups["verified_composites"]+groups["certificates"]
    assert min(negative) > RADIUS*(WIDTH+1)+3
    assert len(later) == 14 and len(negative) == 2160
    print("older examples", early, "later", later)
    old, new, rejected = (np.array([scalar(p) for p in inputs], dtype=np.uint64)
                          for inputs in (early, later, negative))
    # After sorting, taking prefixes preserves order. No lookup on the winner labels.
    codes.sort()
    print("size, classes, min class, under 67 cells, least records for 7 and 14,",
          "historical matches in later/negative/pool")
    for r in range(1, RADIUS+1):
        shift = POSITIONS[-1]-POSITIONS[r]
        selected = np.unique(old >> shift)
        labels = new >> shift
        spectrum = codes >> shift
        if r == 4:
            assert sorted(match_counts(spectrum, labels)) == [
                2, 2, 5, 14, 15, 18, 19, 41, 41, 54, 73, 94, 151, 457]
        print(2*r+1, *sizes(spectrum),
              minimum_cost(labels, spectrum, 7), minimum_cost(labels, spectrum, 14),
              np.isin(labels, selected).sum(), np.isin(rejected >> shift, selected).sum(),
              match_counts(spectrum, selected).sum())
        del spectrum


def eligible_pairs(pool, step, residue):
    """Test q = step*p+1 along its permitted reduced residue class."""
    start = FIRST + (residue-FIRST) % 12
    stride = 12*step
    low = step*start+1
    flags = np.ones((STOP-start)//12+1, dtype=bool)
    for r in prime_table(isqrt(step*STOP+1)):
        if stride % r:
            flags[-low*pow(stride, -1, r) % r::r] = False
    idx = np.flatnonzero(pool % 12 == residue)
    return idx[flags[(pool[idx]-start)//12]]


def next_checks(pool, run):
    """Directional test after conditioning on q prime, before evaluating either residue."""
    archived = []
    for step, residue in ((34, 7), (38, 5)):
        idx = eligible_pairs(pool, step, residue)
        pairs = pool[idx]
        assert np.all(pairs % 5 != (-pow(step, -1, 5)) % 5)
        forecast = run[idx]
        print("screen", step, "eligible", len(pairs), "run", int(forecast.sum()),
              "fixed before powering", sha256(pairs[forecast]).hexdigest(), flush=True)
        archived.append((step, pairs, forecast))
    excluded = []
    for step, pairs, forecast in archived:
        hit = direct(pairs, step)
        actual = hit & forecast
        for p in map(int, pairs[forecast]):
            q = step*p+1
            assert fmpz(q).is_prime()
        check = np.fromiter((pow(2, p, step*p+1) == 1 for p in map(int, pairs[forecast])),
                            dtype=bool)
        assert np.array_equal(check, hit[forecast])
        for p in map(int, pairs[hit]):
            q = step*p+1
            assert fmpz(q).is_prime() and pow(2, p, q) == 1 and trace_check(p, q)
        n, m = len(pairs), int(forecast.sum())
        rate = hit.mean()
        expected = m*rate
        var = m*rate*(1-rate)*(n-m)/(n-1)
        print("step, hits, run hits, expected, variance, z", step, int(hit.sum()),
              int(actual.sum()), expected, var, (actual.sum()-expected)/sqrt(var))
        excluded.append(pairs[hit])
    removed = np.union1d(*excluded)
    assert len(removed) == 25_330 and sha256(removed).hexdigest() == FRESH
    result = remove_verified(pool, removed)
    assert len(result) == 7_321_885 and sha256(result).hexdigest() == AFTER_BOTH
    assert int(pool.sum()) == int(result.sum())+int(removed.sum())
    print("removed, checksum", len(removed), sha256(removed).hexdigest())
    print("remaining, sum, checksum", len(result), result.sum(), sha256(result).hexdigest())
    return result


def reuse(pool):
    hits = np.array(sorted(REPORTS), dtype="<u4")
    for p, factors in REPORTS.items():
        assert fmpz(p).is_prime()
        for q in factors:
            assert fmpz(q).is_prime() and q.bit_length() < p
            assert (q-1) % (2*p) == 0 and pow(2, p, q) == 1 and trace_check(p, q)
    overlap = np.setdiff1d(hits, pool, assume_unique=True)
    assert list(overlap) == [368_019_317] and REPORTS[368_019_317][0] == 38*368_019_317+1
    fresh = np.setdiff1d(hits, overlap, assume_unique=True)
    after = remove_verified(pool, fresh)
    print("fresh reports", len(fresh), sha256(fresh).hexdigest())
    print("final count, sum, digest", len(after), int(after.sum()), sha256(after).hexdigest())
    assert len(after) == 7_321_880 and int(after.sum()) + int(fresh.sum()) == int(pool.sum())
    return after


def main():
    started = process_time()
    obstruction()
    before = current()
    print("reconstructed in CPU s", round(process_time()-started, 3), flush=True)
    codes, run = encode(before)
    evaluate(codes)
    reuse(next_checks(before, run))
    print("total CPU s", round(process_time()-started, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    main()
