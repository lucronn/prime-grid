"""Independent replay of all paired runs from the trillion-start search."""

from math import gcd, isqrt
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np
from gmpy2 import is_prime

from structure import primes_through

STEP = 30_030
LIMIT = 10**12
FIRST_NINE = 713_747_849_123
SCREENED = {2: 186108, 4: 54524, 6: 208275, 8: 391760, 10: 350911, 12: 132063}
EXPECTED = {
    2: [119867344781, 179435262509],
    4: [18766269667, 503921619217, 673301682979],
    6: [390531069917],
    8: [13064633, 3487217501, 127066460771, 214550037851, 330043053401,
        479526276371, 713747849123, 713747879153, 713747909183],
    10: [2476305439, 242849608171, 490844006683],
    12: [198241030627, 303263823229, 526300782167]
}


def replay(binary, gap):
    raw = run([binary, str(gap)], timeout=90, stdout=PIPE, check=True)
    survivors = np.frombuffer(raw.stdout, dtype=np.uint64)
    assert len(np.unique(survivors)) == len(survivors) == SCREENED[gap]
    # Start testing with the top of the right column, in the opposite order.
    offsets = [i * STEP + dx for dx in (gap, 0) for i in reversed(range(7))]
    candidates = list(range(2, 720)) + survivors.tolist()
    starts = sorted(n for n in candidates if all(is_prime(n + x) for x in offsets))
    assert starts == EXPECTED[gap]
    assert all(n + 2 * STEP <= LIMIT for n in starts)
    print("Gap, survivors, seven-row starts", gap, len(survivors), starts)
    return starts


def check():
    primes = primes_through(isqrt(LIMIT + 16 * STEP))
    def divisor(n):
        for p in primes:
            if p*p > n:
                break
            if n % p == 0:
                return p
        return None

    totals = []
    for gap, starts in EXPECTED.items():
        for n in starts:
            if n - STEP in starts:
                continue
            h = 7
            while n + (h - 6) * STEP in starts:
                h += 1
            totals.append((h, n, gap))
            for i in range(h):
                a = n + i * STEP
                assert divisor(a) is None and divisor(a + gap) is None
    assert [row for row in totals if row[0] >= 8] == [(9, FIRST_NINE, 8)]
    print("Runs, seven-row windows", len(totals), sum(map(len, EXPECTED.values())))
    for n, height in ((13_064_633, 7), (FIRST_NINE, 9)):
        assert n % 2730 == 1583 and n % 105 == 8
        for i in range(height):
            a = n + i * STEP
            assert [x for x in range(9) if divisor(a + x) is None] == [0, 8]
            assert [gcd(a + x, STEP) for x in (2, 4, 6)] == [5, 3, 7]
        print("Neighbor divisors", n, [divisor(n + i*STEP + x)
                                       for i in (-1, height) for x in (0, 8)])


def main():
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "replay"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=30)
        for gap in EXPECTED:
            replay(binary, gap)
    check()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
