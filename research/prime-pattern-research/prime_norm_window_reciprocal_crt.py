"""Run scalarLift and scalarPadding on one CPU lane against Python integers."""

from math import prod
from pathlib import Path
from random import Random
import re
from subprocess import run
from tempfile import TemporaryDirectory


FIELDS = 2113929217, 2095054849, 4076863489
P, Q, R = FIELDS
MODULUS = prod(FIELDS)
PAD = 18 << 20
LENGTH = 2*4_613_789
LIVE = 2*LENGTH-1
H = 2**35
CUTOFF = MODULUS//(2*(H+1)**2)


def cpu_source():
    # Replace address spaces and Metal attributes. Each buffer exposes
    # only its expected slot and traps reads or writes at another index.
    code = Path(__file__).with_suffix(".metal").read_text()
    code = re.sub(r"\s*\[\[.*?\]\]", "", code)
    code = re.sub(r"device (?:const )?(uint|long|Word) \*", r"Slot<\1>& ", code)
    return r"""
#include <stdio.h>
#define kernel
#define device
#define constant constexpr
using uint = unsigned;
using atomic_uint = uint;
struct Word { uint lo, mid, hi; };
inline uint mulhi(uint x, uint y) { return (static_cast<unsigned long long>(x)*y) >> 32; }
#define atomic_store_explicit(dst, val, order) (*(dst) = (val))
template<class T> struct Slot {
    uint expected;
    T value;
    bool touched = false;
    T& operator[](uint i) {
        if (i != expected) __builtin_trap();
        touched = true;
        return value;
    }
};
""" + code + r"""
int main() {
    uint padding, i, a, b, c, read, failed;
    long digit;
    while (scanf("%u%u%u%u%u%ld%u%u", &padding, &i, &a, &b, &c, &digit, &read, &failed) == 8) {
        Slot<uint> x{i,a}, y{i,b}, z{i,c};
        Slot<long> digits{read ? i/2 : ~0u, digit};
        Slot<Word> raw{i, {}};
        if (padding) scalarPadding(x, y, z, &failed, i-18455155u);
        else scalarLift(x, y, z, digits, raw, &failed, i);
        if (x.touched + y.touched + z.touched != (i < 18874368u ? 3 : 0)) __builtin_trap();
        printf("%u %d %d %08x%08x%08x\n", failed, digits.touched, raw.touched,
               raw.value.hi, raw.value.mid, raw.value.lo);
    }
}
"""


def check(matched):
    assert CUTOFF*(H+1)**2 < (R//2)*P*Q
    assert LENGTH*(H+1)**2 < MODULUS
    rng = Random(173962)
    scales = [PAD*pow(2**32, -3 if matched else 1, p) % p for p in FIELDS]
    rows, expected = [], []
    indices = [0, 1, LENGTH-2, LENGTH-1, LENGTH, LIVE-2, LIVE-1]
    for edge in (CUTOFF, LIVE-1-CUTOFF):
        indices.extend(range(edge-2, edge+3))
    indices.extend(rng.randrange(LIVE) for _ in range(512))
    for i in indices:
        limit = min(i+1, LIVE-i)*(H+1)**2
        read = int(CUTOFF <= i < LIVE-CUTOFF and i % 2 == 0)
        for value in (0, 1, -1, limit, -limit, rng.randint(-limit, limit),
                      min(limit, MODULUS//2), max(-limit, -MODULUS//2)):
            if i % 2:
                value -= (value & 1)*(1 if value > 0 else -1)
            fields = [value*scale % p for p, scale in zip(FIELDS, scales, strict=True)]
            digit = -H-1 if value & 1 else H
            rows.append((0, i, *fields, digit, read, 0))
            expected.append((0, read, 1, value % 2**96))
    live_cases = len(rows)
    for i in (LIVE, LIVE+1, LIVE+2, PAD-1, PAD, PAD+255):
        for fields in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
            for prior in (0, 1):
                failed = int(prior or (i < PAD and any(fields)))
                if i < PAD:
                    rows.append((0, i, *fields, 0, 0, prior))
                    expected.append((failed, 0, int(i < LIVE+2), 0))
                rows.append((1, i, *fields, 0, 0, prior))
                expected.append((failed, 0, 0, 0))
    data = "".join(" ".join(map(str, row))+"\n" for row in rows)
    with TemporaryDirectory() as temp:
        exe = str(Path(temp)/"lane")
        defines = ["-DMATCHED_CENTER=1"] if matched else []
        run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror", *defines,
             "-x", "c++", "-", "-o", exe], text=True, input=cpu_source(), check=True)
        result = run([exe], text=True, input=data, capture_output=True, check=True)
    for want, line in zip(expected, result.stdout.splitlines(), strict=True):
        flag, read, wrote, bits = line.split()
        assert (int(flag), int(read), int(wrote), int(bits, 16)) == want
    standalone = sum(row[0] for row in rows)
    print("matched", matched, "live, parity reads, scalarLift padding, scalarPadding", live_cases,
          sum(v[1] for v in expected), len(rows)-live_cases-standalone, standalone)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    check(False)
    check(True)


if __name__ == "__main__":
    main()
