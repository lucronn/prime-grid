"""Check the shift-49 scalar CRT and signed split against Python integers."""

from fractions import Fraction
from pathlib import Path
from random import Random
from resource import RUSAGE_CHILDREN, getrusage
from struct import Struct
from subprocess import run
import sys
from tempfile import TemporaryDirectory
from time import process_time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "phi10"))
from packed import FIELDS, M, Q, bound

LOW, HIGH = 1_234_208_654, 1_267_207_312
PRIMES = [p for p, _, _ in FIELDS]
SCALES = [5*pow(128, -1, p) % p for p in PRIMES]
REQUEST = Struct("=8I")
REPLY = Struct("=5q")

DRIVER = r"""
#include <cstdio>
#include "grid_phi10_shift49.h"
using namespace grid_phi10_shift49;

int main() {
    uint32_t row[8];
    while (std::fread(row, sizeof row, 1, stdin) == 1) {
        const auto params = make_params(row[0]);
        const uint32_t mode = row[1];
        int64_t out[5]{};
        if (mode == 1 || mode == 11) {
            // Exercise both the default layout and a nontrivial field stride.
            uint32_t fields[12]{};
            for (int i = 0; i < 6; ++i) fields[2*i] = row[i+2];
            const Parts parts = mode == 1 ? split<1>(row+2, params) : split<11>(fields, params, 2);
            out[0] = parts.first.lo;
            out[1] = parts.first.hi;
            out[2] = parts.second.lo;
            out[3] = parts.second.hi;
            out[4] = parts.third;
        } else {
            uint32_t r = row[2];
            switch (mode) {
                case 24: out[0] = divide<24>(r, row[3], params); break;
                case 25: out[0] = divide<25>(r, row[3], params); break;
                case 27: out[0] = divide<27>(r, row[3], params); break;
                case 28: out[0] = divide<28>(r, row[3], params); break;
                default: return 1;
            }
            out[1] = r;
        }
        if (std::fwrite(out, sizeof out, 1, stdout) != 1) return 2;
    }
    return std::ferror(stdin) ? 3 : 0;
}
"""


def bounds():
    # The normalized convolution bound decreases as B increases.
    b = LOW << 49
    assert M*(18*b*b + 25*(32*b+160))*11 < 25*8_304_722*b*b
    assert 1000*bound(HIGH << 49, M) < 473*Q
    assert (2**24 + 8_304_722 + 1)*HIGH < 2**55
    assert Fraction(2**30, LOW) + Fraction(HIGH, 2**34) < Fraction(944, 1000)
    assert LOW > 2**30 and HIGH < 2**31

    # Before rounding the multiple of Q, the error from dropping bits
    # of all six cofactors and the final numerator is below 0.001.
    denominator = Q >> 165
    assert denominator == 17398
    assert 1000*(Fraction(sum(PRIMES), 2**40) + 1 + 6) < denominator

    # Bound both signs of every column, including the previous signed carry.
    offsets = (0, 25, 49, 74, 98, 125, 192)
    biases = (0, 2**23, HIGH//2, 2**23, HIGH**2//2 + 7*2**24, HIGH**2//8)
    carry = 0
    for start, stop, bias in zip(offsets, offsets[1:], biases):
        width = stop-start
        def column(x):
            return (x >> start) % (1 << width)
        positive = sum((p-1)*column(Q//p) for p in PRIMES)
        negative = 6*column(Q)
        size = 11*max(positive, negative) + bias + carry
        assert size < 2**63
        carry = (size + (1 << width)-1) >> width


def split_cases(d, multiplier, rng):
    b = d << 49
    limit = bound(b, M)
    # Include the signed extremities and both sides of each rounding seam.
    cases = {0, 1, -1, limit, -limit, limit-1, 1-limit}
    for seam in (b//2, b*b//2, (b*b-b)//2, (b*b+b)//2):
        for sign in (-1, 1):
            middle = sign*seam//multiplier
            cases.update((middle-1, middle, middle+1))
    cases.update(rng.randint(-limit, limit) for _ in range(8))
    for c in sorted(cases):
        residues = [c*scale % p for p, scale in zip(PRIMES, SCALES)]
        yield REQUEST.pack(d, multiplier, *residues), c


def division_cases(d, bits):
    base = 1 << bits
    cases = {0, 1, base-1, base, d*base-1}
    for q in (1, 2, base//2, base-1):
        cases.update((q*d-1, q*d, q*d+1))
    for n in sorted(cases):
        r, x = divmod(n, base)
        yield REQUEST.pack(d, bits, r, x, 0, 0, 0, 0), n


def check(exe):
    rng = Random(490011)
    ds = [LOW, LOW+1, HIGH-1, HIGH] + [rng.randint(LOW, HIGH) for _ in range(124)]
    inputs = []
    for d in ds:
        for multiplier in (1, 11):
            inputs.extend(split_cases(d, multiplier, rng))
        for bits in (24, 25, 27, 28):
            inputs.extend(division_cases(d, bits))
    raw = b"".join(request for request, _ in inputs)
    output = run(["rtk", "proxy", exe], input=raw, stdout=-1, check=True).stdout
    assert len(output) == len(inputs)*REPLY.size
    splits = divisions = corrections = 0
    branches = set()
    for (request, n), response in zip(inputs, REPLY.iter_unpack(output)):
        d, mode, *_ = REQUEST.unpack(request)
        if mode > 11:
            q, r = divmod(n, d)
            assert response[:2] == (q, r), (d, mode, n, response)
            estimate = ((n >> 30)*(2**62//d)) >> 32
            assert q-estimate in (0, 1)
            corrections += q-estimate
            branches.add((d % 2, mode, q-estimate))
            divisions += 1
            continue
        lo1, hi1, lo2, hi2, third = response
        assert -2**48 <= lo1 < 2**48 and -2**48 <= lo2 < 2**48
        b = d << 49
        upper, first = divmod(n*mode+b//2, b)
        high, second = divmod(upper+b//2, b)
        expected = first-b//2, second-b//2, high
        actual = lo1 + (hi1 << 49), lo2 + (hi2 << 49), third
        assert actual == expected, (d, mode, n, actual, expected)
        splits += 1
    assert len(branches) == 16
    print("Radices, signed splits, divisions, corrections", len(ds), splits, divisions, corrections)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    bounds()
    with TemporaryDirectory() as temp:
        binary = Path(temp) / "check"
        run(["rtk", "proxy", "clang++", "-std=c++17", "-O2", "-Wall", "-Wextra",
             "-Werror", "-I", HERE, "-x", "c++", "-", "-o", binary],
            input=DRIVER.encode(), check=True)
        check(binary)
    children = getrusage(RUSAGE_CHILDREN)
    print("CPU seconds including compilation", process_time()-start+children.ru_utime+children.ru_stime)
