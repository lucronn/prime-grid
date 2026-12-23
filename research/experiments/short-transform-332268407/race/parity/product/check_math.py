"""CPU checks for the weighted pre-carry product checksum in checksum.cl."""

import json
import subprocess
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
from random import Random

P = 332268407
N = 1 << 23
Q = (1 << 32) - 17
ORDER = (Q - 1) // 2
CRT = ((1 << 31) - 1) * ((1 << 61) - 1)
MASK = (1 << 32) - 1


def root(n):
    return pow(2, pow(n, -1, ORDER), Q)


def check_weights():
    factors = (7, 17, 18046081)
    assert ORDER == 7 * 17 * 18046081
    for number in (Q, *factors):
        assert all(number % d for d in range(2, isqrt(number) + 1))
    t = root(N)
    assert pow(t, N, Q) == 2
    for base in (2, t):
        assert pow(base, ORDER, Q) == 1
        assert all(pow(base, ORDER // f, Q) != 1 for f in factors)

    step = P % N
    on_wrap = pow(t, N - step, Q)
    regular = on_wrap * ((Q + 1) // 2) % Q
    assert regular == pow(t, -step, Q)
    # Exactly P % N negative residue steps cross zero during a full cycle.
    assert pow(regular, N - step, Q) * pow(on_wrap, step, Q) % Q == 1
    width = 512
    height = N // (2 * width)
    starts = (0, 2 * height - 1, N // 2 - 1, N - 256)
    for start in starts:
        residue = -P * start % N
        weight = pow(t, residue, Q)
        for i in range(start, start + 256):
            col, offset = divmod(i, 2 * height)
            slot = 2 * ((offset // 2) * width + col) + (i & 1)
            row, column = divmod(slot // 2, width)
            assert 2 * (column * height + row) + (slot & 1) == i
            weight = weight * (on_wrap if residue < step else regular) % Q
            residue = (residue - step) & (N - 1)
            assert weight == pow(t, -P * (i + 1) % N, Q)
    return dict(q=Q, order=ORDER, root=t, regular=regular, on_wrap=on_wrap,
                sampled_steps=len(starts) * 256)


def check_convolutions(rng):
    # Derive coefficient shifts independently from the digit bit positions.
    checked = 0
    for n in (8, 16, 32, 64):
        t = root(n)
        for p in range(39 * n + 1, 40 * n, 2):
            starts = [(i * p + n - 1) // n for i in range(n + 1)]
            bounds = [1 << (b - a - 1) for a, b in zip(starts, starts[1:])]
            x = [rng.randrange(-b, b) for b in bounds]
            y = [rng.randrange(-b, b) for b in bounds]
            coeffs = [0] * n
            for i, a in enumerate(x):
                for j, b in enumerate(y):
                    wrap, k = divmod(i + j, n)
                    shift = starts[i] + starts[j] - starts[k] - p * wrap
                    coeffs[k] += (a * b) << shift
            weights = [pow(t, -p * i % n, Q) for i in range(n)]
            sx, sy, sc = [sum(a * w for a, w in zip(v, weights)) % Q
                          for v in (x, y, coeffs)]
            assert sx * sy % Q == sc
            checked += 1
    return checked


def check_wraps():
    # The residues permute 0..N-1. Distinct weights cannot agree because
    # ord(t) > N, or be negatives because ord(t) is odd.
    assert gcd(P, N) == 1 and ORDER > N and ORDER % 2 and CRT % Q
    t = root(N)
    collision = (0, 8057157, 4523608)
    indices = (*collision, 1, 8191, N // 2, N - 1)
    errors = [CRT * pow(t, -P * i % N, Q) % Q for i in indices]
    for e in errors:
        assert all(m * e % Q for m in (-2, -1, 1, 2))
    for a, b in combinations(errors, 2):
        assert all((s * a + u * b) % Q for s, u in product((-1, 1), repeat=2))
    assert (errors[0] + errors[1] - errors[2]) % Q == 0
    return dict(crt_syndrome_at_zero=CRT % Q, single_unit_detected=True, two_unit_detected=True,
                undetected_three_units=list(zip(collision, (1, 1, -1))))


def check_shader(rng):
    # Evaluate the actual helper bodies as C++ constant expressions. The SIMD
    # stand-in models 32 identical lanes, including the maximum partial sum.
    preamble = """
using u32 = unsigned int;
using i32 = int;
using u64 = unsigned long long;
using i64 = long long;
struct i96 { u32 lo, mid, hi; };
struct uint2 { u32 x, y; };
constexpr u32 i96_lo32(i96 c) { return c.lo; }
constexpr u32 i96_mid32(i96 c) { return c.mid; }
constexpr u32 i96_hi32(i96 c) { return c.hi; }
constexpr u32 simd_sum(u32 s) { return 32u * s; }
"""
    source = Path(__file__).with_name("checksum.cl").read_text()
    for prefix in ("u32 check", "u64 check"):
        source = source.replace(prefix, "constexpr " + prefix)
    checks = []

    def expect(call, expected):
        checks.append(f"static_assert({call} == {expected}ull);")

    for bits in (64, 96):
        bound = 1 << (bits - 1)
        values = [-bound, -Q, -1, 0, 1, Q, bound - 1]
        values += [rng.randrange(-bound, bound) for _ in range(128)]
        for value in values:
            if bits == 64:
                raw = value % (1 << 64)
                expect(f"checkReduce({raw}ull)", raw % Q)
                expect(f"checkDigit((i64){raw}ull)", value % Q)
            else:
                limbs = ", ".join(f"{(value >> shift) & MASK}u" for shift in (0, 32, 64))
                expect(f"checkCoefficient({{{limbs}}})", value % Q)
    for _ in range(64):
        a, b, x, y = [rng.randrange(Q) for _ in range(4)]
        expect(f"checkPair({a}u,{b}u,{{{x}u,{y}u}})", (a * x) % Q + (b * y) % Q)
    for subtotal in (0, 65535, Q - 1, 1 << 32, 16 * (Q - 1)):
        expect(f"checkSubgroup({subtotal}ull)", 32 * subtotal % Q)
    subprocess.run(["clang++", "-std=c++17", "-x", "c++", "-fsyntax-only", "-"],
                   input="\n".join([preamble, source, *checks]), text=True, check=True)
    return len(checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    generator = Random(332268407)
    result = dict(weights=check_weights(), small_products=check_convolutions(generator),
                  wraps=check_wraps(), cpu_shader_assertions=check_shader(generator))
    print(json.dumps(result, indent=2))
