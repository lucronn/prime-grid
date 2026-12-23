"""Test the viewer's spacing on the two small benchmark lines and a full-wheel control."""
from fractions import Fraction
from math import gcd, isqrt, prod
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_diagonal_holdout import WINNER
from grid_order_new_theta36_circle import LENGTH, U, W, compile_reader, decode, read, unpack
from grid_strip_holdout import BLOCK, CUTOFF, Score, small_primes


NEXT_PRIMES = (23, 29, 31, 37)
SHIFT = prod(NEXT_PRIMES)


def flags(first, step, length):
    """Sieve one increasing line, preserving a trial prime when it is itself a label."""
    assert gcd(first, step) == 1 and first > CUTOFF
    limit = isqrt(first + step*(length-1))
    assert limit >= CUTOFF
    prime = np.ones(length, dtype=bool)
    for p in small_primes(limit):
        if step % p:
            offset = -first*pow(step, -1, p) % p
            if first + offset*step == p:
                offset += p
            prime[offset::p] = False
        if p == CUTOFF:
            screened = prime.copy()
    wheel = prod(small_primes(CUTOFF))
    for i in range(0, length, 1009):
        n = first + step*i
        assert prime[i] == bool(fmpz(n).is_prime())
        assert screened[i] == (gcd(n, wheel) == 1)
    return prime, screened


def score_pairs(prime, screened, shift, raw, filtered):
    """Pair successive disjoint stretches. Each label occurs at most once per shift."""
    used = len(prime)//(2*shift)*(2*shift)
    blocks = np.arange(0, used//2, BLOCK)

    def sides(mask):
        pairs = mask[:used].reshape(-1, 2, shift)
        return pairs[:, 0].ravel(), pairs[:, 1].ravel()

    def counts(mask):
        return np.add.reduceat(mask, blocks, dtype=np.int64)

    left, right = sides(prime)
    a, b = sides(screened)
    eligible = a & b
    assert not ((left & right) & ~eligible).any()
    hits = counts(left & right)
    raw.add(np.diff(blocks, append=len(left)), counts(left), counts(right), hits)
    filtered.add(counts(eligible), counts(eligible & left), counts(eligible & right), hits)


def benchmark():
    q = 131_071
    degrees = [(q-1)//2 + q*a for a in (3, 4)]
    stride = q*7
    with TemporaryDirectory() as folder:
        kernel = compile_reader(folder)
        left, right = (read(kernel, start, stride, LENGTH) for start in degrees)
        word = left + U**LENGTH * right
        positions = decode(kernel, word, 2*LENGTH)
        print("Actual dense word and decoded positions", hex(unpack(word)), positions)
        assert unpack(word) == 0x1976583454A55 and positions == []
    raw, filtered = Score(), Score()
    total = 0
    for start in degrees:
        prime, screened = flags(24*start+13, 24*stride, LENGTH)
        total += int(prime.sum())
        score_pairs(prime, screened, WINNER, raw, filtered)
    assert total == 4_802_078 and raw.eligible == 22_499_400
    assert (filtered.eligible, filtered.picks, filtered.hits) == (3_724_422, 1_131_611, 344_317)
    assert round(filtered.expected, 4) == 344_090.8594
    print("Benchmark primes", total)
    raw.report("Benchmark, raw")
    filtered.report("Benchmark, through 251")


def wheel_control():
    assert W % WINNER == 0 and SHIFT < LENGTH < SHIFT*41
    assert tuple(p for p in small_primes(41) if W % p) == NEXT_PRIMES+(41,)
    ratio = prod(Fraction(p-1, p-2) for p in NEXT_PRIMES)
    print("Best extra shift, local pair survival ratio", SHIFT, ratio, float(ratio))
    # Keep all wheel residues of the prize family and omit the large product q.
    first, step = 1+6*W, 8*W
    prime, screened = flags(first, step, 6*SHIFT)
    blocked = np.zeros(SHIFT, dtype=bool)
    for p in NEXT_PRIMES:
        blocked[-first*pow(step, -1, p) % p::p] = True
    expected = SHIFT - prod(p-1 for p in NEXT_PRIMES)
    assert blocked.sum() == expected == 99_769
    residues = (first + step*np.arange(SHIFT, dtype=np.int64)) % SHIFT
    assert np.array_equal(blocked, np.gcd(residues, SHIFT) > 1)
    assert not screened.reshape(6, SHIFT)[:, blocked].any()
    print("Columns ruled out per repeat and total", expected, 6*expected)
    print("Wheel labels and primes", len(prime), int(prime.sum()))
    for shift, hits, mean in ((1, 73_594, 73_609.43), (WINNER, 73_531, 73_755.46),
                              (SHIFT, 85_080, 85_234.75)):
        for p in small_primes(CUTOFF):
            allowed = sum((first+step*i)*(first+step*(i+shift)) % p != 0 for i in range(p))
            excluded = len({0, shift % p}) if step % p else 0
            assert allowed == p - excluded
        raw, filtered = Score(), Score()
        score_pairs(prime, screened, shift, raw, filtered)
        assert filtered.hits == hits and round(filtered.expected, 2) == mean
        raw.report(f"Wheel, shift {shift}, raw")
        filtered.report(f"Wheel, shift {shift}, through 251")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the verification run")
    ctx.threads = 1
    start_time = process_time()
    benchmark()
    wheel_control()
    print("CPU seconds", round(process_time()-start_time, 3))
