"""Replay the CUDA power routines on the CPU against Python modular powers."""
from hashlib import sha256
import json
from pathlib import Path
from random import Random
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
PROJECT = Path.home() / "Projects/eff-prime-search"
STRIDE = 10 << 20
RADIX = 1 << 64
TARGET = (79_200_457, 53)

RUNTIME = r"""
#pragma once
#include <cmath>
#include <cstdint>
#define __device__
#define __forceinline__ inline
inline float __ll2float_rn(long long x) { return float(x); }
inline int __float2int_rn(float x) { return int(std::nearbyint(x)); }
inline float __frcp_rn(float x) { return 1.0f / x; }
inline uint64_t __umul64hi(uint64_t x, uint64_t y) {
    return (__uint128_t(x) * y) >> 64;
}
"""

HOST = r"""
#include <cinttypes>
#include <cstdio>
#include "phi10_power.cuh"

int main() {
    uint64_t k, odd;
    uint32_t shift;
    while (std::scanf("%" SCNu64 " %" SCNu64 " %" SCNu32, &k, &odd, &shift) == 3) {
        std::printf("%" PRIu64 " %" PRIu64 "\n",
                    phi_power(k, odd, shift), phi_minus_one(k));
    }
    return std::feof(stdin) ? 0 : 1;
}
"""


def known_factors():
    factors = json.loads((HERE.parent / "deeper.json").read_bytes())["result"]["deeper"]["factors"]
    for row in factors:
        base, q = row["B"], row["q"]
        shift = (base & -base).bit_length() - 1
        odd = base >> shift
        k, rem = divmod(q - 1, STRIDE)
        x = pow(base, 1 << 20, q)
        if rem or not (1 << 44 < q < 1 << 51) or (x**4 - x**3 + x*x - x + 1) % q:
            raise ValueError(("invalid divisor", row))
        yield k, odd, shift


def scheduled_bases():
    rows = json.loads((HERE.parent / "plans.json").read_bytes())["schedules"]
    bases = [(row["odd_part"], row["v2"]) for row in rows]
    if len(set(bases)) != 27 or bases[0] != TARGET:
        raise ValueError("unexpected schedule")
    for (odd, shift), row in zip(bases, rows, strict=True):
        if not (odd & 1 and odd < 1 << 40 and 0 <= shift <= 63 and row["B"] == odd << shift):
            raise ValueError(("invalid base", row["rank"]))
    return bases


def samples(bases):
    # Straddle the fast seed cutoff and the 32-bit multiplier boundary.
    first = ((1 << 44) - 1) // STRIDE + 1
    last = ((1 << 62) - 2) // STRIDE
    cutoff = ((1 << 46) - 1) // STRIDE
    edges = [first, first + 1, cutoff, cutoff + 1, last - 1, last]
    edges.extend((1 << 32) + delta for delta in (-1, 0, 1))
    for k in edges:
        for odd, shift in bases:
            yield k, odd, shift
        for odd in (1, TARGET[0], (1 << 29) - 1, (1 << 29) + 1,
                    (1 << 32) - 1, (1 << 32) + 1, (1 << 40) - 1):
            for shift in (0, 16, 36, 44, 52, 53, 54, 56, 63):
                yield k, odd, shift

    rng = Random(332_352_450)
    for bit in range(44, 62):
        low = ((1 << bit) - 1) // STRIDE + 1
        high = ((1 << (bit + 1)) - 2) // STRIDE
        for odd, shift in bases:
            yield rng.randint(low, high), odd, shift
        for shift in range(64):
            yield rng.randint(low, high), rng.randrange(1 << 32, 1 << 40) | 1, shift
        for _ in range(256):
            k = rng.randint(low, high)
            yield k, *TARGET
            yield k, rng.getrandbits(32) | 1, rng.randrange(64)


def verify():
    controls = list(known_factors())
    if len(controls) != 7:
        raise ValueError("expected seven known divisors")
    bases = scheduled_bases()
    cases = controls + list(samples(bases))
    raw = "".join(f"{k} {odd} {shift}\n" for k, odd, shift in cases)
    header = (HERE / "phi10_power.cuh").read_bytes()
    quartet = (PROJECT / "quartet_tf_power.cuh").read_bytes()
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        (root / "phi10_power.cuh").write_bytes(header)
        (root / "quartet_tf_power.cuh").write_bytes(quartet)
        (root / "cuda_runtime.h").write_text(RUNTIME)
        exe = root / "check"
        subprocess.run(["clang++", "-std=c++17", "-O2", "-ffp-contract=off",
                        "-fsanitize=undefined", "-fno-sanitize-recover=all",
                        "-I", root, "-x", "c++", "-", "-o", exe],
                       cwd=root, input=HOST, text=True, check=True, timeout=15)
        output = subprocess.check_output([exe], text=True, input=raw, timeout=5)

    for i, (case, line) in enumerate(zip(cases, output.splitlines(), strict=True)):
        k, odd, shift = case
        q = STRIDE * k + 1
        expected = pow(odd << shift, STRIDE // 2, q) * RADIX % q, -RADIX % q
        got = tuple(map(int, line.split()))
        if got != expected or (i < len(controls) and got[0] != got[1]):
            raise ValueError(("power mismatch", case, q, got, expected))
    return dict(cases=len(cases), known_factors=len(controls), scheduled_bases=len(bases),
                wide_cases=sum(odd >= 1 << 32 for _, odd, _ in cases),
                target_cases=sum(case[1:] == TARGET for case in cases),
                header_sha256=sha256(header).hexdigest(), quartet_sha256=sha256(quartet).hexdigest(),
                output_sha256=sha256(output.encode()).hexdigest())


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
