"""Check the device carry comparator against integer arithmetic and alternate signed words."""

from array import array
from collections import Counter
from math import prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_discovery_direct_short as short
from gfn_discovery_direct_host import folded
from gfn_discovery_direct_kernel import CASES, FIXED, ROOT, initializer

HEADER = "gfn_discovery_middle_equal.cuh"
BASIS = "middle_basis.inc"


def basis(plan):
    fields = CASES[plan.s][0]+FIXED
    assert prod(fields[:5]) == plan.s and prod(fields[:6]) > 4*plan.radix+2
    scale = [plan.scale[plan.primes.index(q)] for q in fields]
    radix = [short.center(plan.radix*z, q) for q, z in zip(fields, scale, strict=True)]
    assert radix[:5] == [0]*5 and max(fields) < 1 << 31
    return initializer([initializer(fields), initializer(scale), initializer(radix),
                        pow(scale[0], -1, fields[0])])+"\n"


HOST = r"""
#include "gfn_discovery_middle_equal.cuh"
#include <cstdio>
#include <vector>

int main() {
    using namespace middle_equal;
    int n;
    while (std::fread(&n, sizeof(n), 1, stdin)) {
        if (n <= 0 || n > 4096) return 1;
        const int size = 11*n;
        std::vector<U> words(4*size);
        U* c = words.data();
        if (std::fread(c, sizeof(U), words.size(), stdin) != words.size()) return 2;
        U mask = 0;
        for (int i=0; i<n; ++i)
            mask |= compare_digit(c,c+size,c+2*size,c+3*size,i,n);
        std::printf("%u\n",mask);
    }
}
"""


def synthesize(plan, rng, counts, targeted):
    n, b = 256, plan.radix
    draws = [rng.randrange(8192)*8+4 for _ in range(n)]
    if targeted:
        # Put the ideal projection next to a rounding discontinuity modulo 1.
        c = [short.nearest(plan.s*(65536-u), plan.a*65536) for u in draws]
    else:
        bound = int(short.GUARD*plan.s*short.T)
        c = [rng.randint(-bound, bound) for _ in range(n)]
    with patch.object(short, "correct", folded):
        a, left = plan.step(c, draws, rng, Counter())
        z, right = plan.step(c, draws, rng, Counter())
    expected = short.value([512*plan.a*t for t in c], b)
    assert short.value(a, b) == short.value(z, b) == expected
    changes = [y-x for x, y in zip(a, z, strict=True)]
    outgoing = [short.nearest(-delta, b) for delta in changes]
    assert max(map(abs, outgoing)) <= 1
    assert changes == [u-b*k for u, k in zip(short.shift(outgoing), outgoing, strict=True)]
    counts["digits"] += n
    counts["changed digits"] += sum(x != 0 for x in changes)
    counts["nonzero carries"] += sum(x != 0 for x in outgoing)
    counts["changed words"] += sum(x != y for row, other in zip(left, right, strict=True)
                                   for x, y in zip(row, other, strict=True))
    order = [plan.primes.index(q) for q in CASES[plan.s][0]+FIXED]
    return [[row[j] for j in order for row in image] for image in (left, right)]


def replay(folder, s, stats):
    rng = Random(20261221733)
    plan = short.ShortPlan(s, 1, raw=True)
    (folder/BASIS).write_text(basis(plan))
    binary = folder/"compare"
    run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         "-Wall", "-Wextra", "-Werror", "-I", folder, "-I", ROOT, "-x", "c++", "-", "-o", binary],
        text=True, input=HOST, check=True, timeout=30)
    data, masks = array("i"), []

    def packet(c, r, mask=0, *, d=None, x=None):
        n, remainder = divmod(len(c), 11)
        assert not remainder and data.itemsize == 4
        data.append(n)
        for row in (c, r, c if d is None else d, r if x is None else x):
            assert len(row) == 11*n
            data.extend(row)
        masks.append(mask)

    for multiplier in (1, 3):
        other = short.ShortPlan(s, multiplier, raw=True)
        assert basis(other) == basis(plan)
        for targeted in (False, True):
            packet(*synthesize(other, rng, stats[targeted], targeted))

    fields = CASES[s][0]+FIXED
    n, b = 8, plan.radix

    def image(digits):
        return [short.center(v*plan.scale[plan.primes.index(q)], q) for q in fields for v in digits]

    for sign in (-1, 1):
        for pos in range(n):
            for size in (1, 2):
                k = [0]*n
                k[pos] = sign*size
                left = [sign*b if i == pos else 0 for i in range(n)]
                right = [a+u-b*t for a, u, t in zip(left, short.shift(k), k, strict=True)]
                assert max(map(abs, right)) <= b
                assert short.value(left, b) == short.value(right, b)
                c, r = image(left), image(right)
                packet(c, r)
                bad = right.copy()
                bad[(pos+1)%n] *= -1
                assert short.value(left, b) != short.value(bad, b)
                packet(c, image(bad), 1)
                bad = left.copy()
                bad[pos] -= sign*b
                assert short.value(left, b) != short.value(bad, b)
                packet(c, image(bad), 1)
                for j in range(11):
                    damaged = r.copy()
                    damaged[j*n+pos] ^= 1
                    packet(c, damaged, 1)
                packet(c, r, 2, d=r)
                packet(c, r, 4, x=c)
    zero = [0]*(11*n)
    for j, q in enumerate(fields):
        altered = zero.copy()
        altered[j*n] = q if j >= 5 else -q
        packet(zero, altered, int(j >= 5))
        altered[j*n] = -(1 << 31)
        packet(zero, altered, 1)
    swapped = image([1]*n)
    swapped[:n], swapped[n:2*n] = swapped[n:2*n], swapped[:n]
    packet(image([1]*n), swapped, 1)
    verdict = run([binary], input=data.tobytes(), capture_output=True, check=True, timeout=10)
    actual = list(map(int, verdict.stdout.split()))
    assert actual == masks, [(i, x, y) for i, (x, y) in enumerate(zip(actual, masks)) if x != y][:5]
    print("Endpoint, accepted and rejected masks", s, Counter(actual))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable integer checks")
    counts = [Counter(), Counter()]
    for endpoint in CASES:
        with TemporaryDirectory() as tmp:
            replay(Path(tmp), endpoint, counts)
    for label, row in zip(("random", "threshold"), counts, strict=True):
        print(label, dict(row))
    assert counts[1]["nonzero carries"] and counts[1]["changed words"]
