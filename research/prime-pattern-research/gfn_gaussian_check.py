"""Independently check Gaussian label signs, first strikes and forced residue ties."""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import comb, gcd, isqrt
from pathlib import Path
from random import Random
from struct import pack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from flint import fmpz


M = 1 << 22
LOW, HIGH = 77_137_927, 90_999_986
TRACE = "90345f0ff8402d986a6f9f2d64877947e46e3f7f36bde23020db482651e6c066"


def tie_laws():
    checked = Counter()
    for p in range(3, 98, 2):
        if not fmpz(p).is_prime():
            continue
        order = p-(1 if p % 4 == 1 else -1)
        for m in (8, 16, 32):
            units = ties = exceptions = 0
            for a, b in product(range(p), repeat=2):
                x, y = a, b
                for _ in range(m.bit_length()-1):
                    x, y = (x*x-y*y) % p, (2*x*y) % p
                if (a*a+b*b) % p:
                    units += 1
                    ties += y == 0
                elif a or b:
                    assert p % 4 == 1 and y
                    exceptions += 1
            assert ties*order == gcd(m, order)*units
            assert exceptions == (2*(p-1) if p % 4 == 1 else 0)
            checked.update(units=units, ties=ties, exceptions=exceptions, panels=1)
    forced = sorted(p for j in range(2, 23) for p in (2**j-1, 2**j+1) if fmpz(p).is_prime())
    print("Unit laws", checked, "forced at target", forced)
    assert forced == [3, 5, 7, 17, 31, 127, 257, 8191, 65537, 131071, 524287]


def panel():
    m = 16
    counts = Counter()
    for a in range(25, 33):
        for b in range(1, a):
            g = a*a+b*b
            if g % 3 == 0:
                continue
            shift = 1
            while 2**(shift*m//2) <= (1+g**(m//2))**2:
                shift += 1
            f = 1 << (shift*m//2)
            terms = [(-1)**(k//2)*comb(m, k)*a**(m-k)*b**k for k in range(m+1)]
            x, y = sum(terms[::2]), sum(terms[1::2])
            assert x*x+y*y == g**m
            for sign in (-1, 1):
                n = (f*x)**2+(f*y+sign)**2
                passed = pow(3, (n-1)//2, n) == n-1
                assert passed == bool(fmpz(n).is_prime())
                counts.update(labels=1, primes=int(passed))
    print("Independent Euler panel", counts)


def signed_sample():
    """Count b via the prefix cardinality and invert the rank by binary search."""
    ranks = sorted(Random(20261221571).sample(range(9_676_776), 4096))
    cursor = total = 0
    rows = []
    for a in range(2, isqrt(HIGH)+1):
        upper = min(a-1, isqrt(HIGH-a*a))
        below = isqrt(max(0, LOW-1-a*a))
        if below >= upper:
            continue

        def prefix(b):
            return b if a % 3 else b-b//3

        size = 2*(prefix(upper)-prefix(below))
        while cursor < len(ranks) and ranks[cursor] < total+size:
            rank = ranks[cursor]
            ordinal = (rank-total)//2+prefix(below)+1
            lo, hi = below+1, upper
            while lo < hi:
                mid = (lo+hi)//2
                if prefix(mid) >= ordinal:
                    hi = mid
                else:
                    lo = mid+1
            assert 0 < lo < a and (lo % 3 or a % 3) and LOW <= a*a+lo*lo <= HIGH
            rows.append((a, lo, 2*(rank%2)-1))
            cursor += 1
        total += size
    assert total == 9_676_776 and cursor == len(ranks) == len(set(rows))
    return ranks, rows


# Use the same two-coordinate recurrence at every q, including inert positions.
# Every intermediate before reduction is below 2^74.
DIRECT = r"""
#include <cstdint>
#include <cstdio>
#include <cassert>
#include <vector>

using Word = unsigned long long;
static_assert(sizeof(Word)==8);
using Wide = unsigned __int128;
int main() {
    unsigned positions;
    assert(std::scanf("%u", &positions)==1);
    std::vector<Word> primes(positions);
    for (Word& q : primes) {
        assert(std::scanf("%llu", &q)==1);
        assert(q < (Word(1)<<36));
    }
    int a, b, sign;
    while (std::scanf("%d%d%d", &a, &b, &sign)==3) {
        Word hit = 0;
        for (Word q : primes) {
            Word x = (Word(a-b)<<26)%q;
            Word y = (Word(a+b)<<26)%q;
            for (int j=0; j<22; ++j) {
                Word next = Wide(x+q-y)*(x+y)%q;
                y = Wide(2*x)*y%q;
                x = next;
            }
            Word t = (y+q+sign)%q;
            if ((Wide(x)*x+Wide(t)*t)%q == 0) {
                hit = q;
                break;
            }
        }
        std::printf("%llu\n", hit);
    }
    assert(std::feof(stdin));
}
"""


def replay():
    ranks, rows = signed_sample()
    primes = sorted(q for step, delta in ((4*M, 1), (2*M, -1))
                    for q in range(step+delta, 2**36, step) if fmpz(q).is_prime())
    assert len(primes) == 982
    lines = [str(len(primes)), " ".join(map(str, primes))]
    lines += [f"{a} {b} {sign}" for a, b, sign in rows]
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"direct"
        run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3",
             "-x", "c++", "-", "-o", binary], input=DIRECT, text=True, check=True, timeout=20)
        result = run([binary], input="\n".join(lines)+"\n", text=True, stdout=PIPE, check=True, timeout=30)
    first = list(map(int, result.stdout.splitlines()))
    digest = sha256(b"".join(pack("<IQ", r, q) for r, q in zip(ranks, first, strict=True)))
    assert digest.hexdigest() == TRACE
    print("Physical counts, SHA", len(primes), sum(not q or q >= 2**32 for q in first),
          first.count(0), digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    tie_laws()
    panel()
    replay()
