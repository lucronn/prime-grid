"""Host replay for Phi_10 trial powers when 2^62 < q < 2^64."""
from hashlib import sha256
import json
from pathlib import Path
from random import Random
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check_power import RADIX, RUNTIME, STRIDE, TARGET, scheduled_bases

FIRST = ((1 << 62) - 1) // STRIDE + 1
LAST = (RADIX - 2) // STRIDE
THIRD = (RADIX // 3 - 1) // STRIDE
HALF = (RADIX // 2 - 1) // STRIDE
HOST_RUNTIME = RUNTIME + r"""
inline double __ull2double_rn(uint64_t x) { return double(x); }
inline uint64_t __double2ull_rd(double x) { return uint64_t(x); }
"""
HOST = r"""
#include <cinttypes>
#include <cstdio>
#include "unsigned.cuh"

int main() {
    uint64_t k, odd;
    uint32_t shift;
    while (std::scanf("%" SCNu64 " %" SCNu64 " %" SCNu32, &k, &odd, &shift) == 3) {
        const uint64_t q = (10ULL << 20)*k+1;
        const double scale = 0x1p41/__ull2double_rn(q);
        const uint64_t x = shift41(odd << (shift-18), q, scale);
        std::printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
                    x, shift41(x, q, scale), phi64_power(k, odd, shift), phi64_minus_one(k));
    }
    return std::feof(stdin) ? 0 : 1;
}
"""


def generator(k, q):
    # An element of exact order q-1 certifies q prime, even without an
    # independent primality test. Factor q-1 = 2^21 * 5 * k completely.
    if pow(2, q - 1, q) != 1:
        return None
    factors = {2, 5}
    while not k & 1:
        k //= 2
    d = 3
    while d*d <= k:
        while k % d == 0:
            factors.add(d)
            k //= d
        d += 2
    if k > 1:
        factors.add(k)
    for g in range(2, 128):
        if pow(g, q - 1, q) == 1 and all(pow(g, (q - 1) // p, q) != 1 for p in factors):
            return g
    return None


def positives():
    # Two examples at each endpoint and one on either side of each
    # transition in floor(R/q). The argument named odd can be even here.
    for origin, step, count in ((FIRST, 1, 2), (THIRD, -1, 1), (THIRD + 1, 1, 1),
                                (HALF, -1, 1), (HALF + 1, 1, 1), (LAST, -1, 2)):
        for k in range(origin, origin + step*1000, step):
            q = STRIDE*k + 1
            g = generator(k, q)
            if g is None:
                continue
            odd = pow(g, k, q) * pow(1 << 18, -1, q) % q
            x = pow(odd << 18, 1 << 20, q)
            if (x**4 - x**3 + x*x - x + 1) % q or pow(x, 5, q) != q - 1:
                raise ValueError(("invalid Phi_10 control", k, odd))
            yield k, odd, 18
            count -= 1
            if not count:
                break
        if count:
            raise ValueError(("missing positive controls", origin, step))


def samples(bases):
    for k in (FIRST, FIRST + 1, THIRD, THIRD + 1, HALF, HALF + 1, LAST - 1, LAST):
        q = STRIDE*k + 1
        for odd, shift in bases:
            yield k, odd, shift
        for shift in range(18, 64):
            yield k, 1, shift
            yield k, (q - 1) >> (shift - 18), shift
        # Exact indices on both sides of a change of quotient in shift41.
        for n in (1, 2, 3, (1 << 40) - 1, 1 << 40, (1 << 40) + 1,
                  (1 << 41) - 2, (1 << 41) - 1):
            edge = (q*n) >> 41
            for offset in (-1, 0, 1, 2):
                yield k, edge + offset, 18

    rng = Random(64_332_352_450)
    for _ in range(4096):
        k = rng.randint(FIRST, LAST)
        q = STRIDE*k + 1
        yield k, *TARGET
        shift = rng.randint(18, 63)
        yield k, rng.randint(1, (q - 1) >> (shift - 18)), shift
        n = rng.randrange(1, 1 << 41)
        yield k, ((q*n) >> 41) + rng.randrange(2), 18


def verify():
    controls = list(positives())
    if len({k for k, _, _ in controls}) != 8:
        raise ValueError("expected eight distinct positive controls")
    bases = scheduled_bases()
    cases = controls + list(samples(bases))
    for k, odd, shift in cases:
        if not (FIRST <= k <= LAST and 18 <= shift <= 63 and 0 < odd << (shift - 18) < STRIDE*k + 1):
            raise ValueError(("unsupported seed", k, odd, shift))
    raw = "".join(f"{k} {odd} {shift}\n" for k, odd, shift in cases)
    header = (HERE / "unsigned.cuh").read_bytes()
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        (root / "unsigned.cuh").write_bytes(header)
        (root / "cuda_runtime.h").write_text(HOST_RUNTIME)
        exe = root / "check"
        subprocess.run(["clang++", "-std=c++17", "-O2", "-ffp-contract=off",
                        "-fsanitize=undefined", "-fno-sanitize-recover=all",
                        "-I", root, "-x", "c++", "-", "-o", exe],
                       cwd=root, input=HOST, text=True, check=True, timeout=15)
        output = subprocess.check_output([exe], text=True, input=raw, timeout=5)
    for i, (case, line) in enumerate(zip(cases, output.splitlines(), strict=True)):
        k, odd, shift = case
        q = STRIDE*k + 1
        base = odd << shift
        expected = (base << 23) % q, base*RADIX % q, pow(base, STRIDE // 2, q)*RADIX % q, -RADIX % q
        got = tuple(map(int, line.split()))
        if got != expected or (i < len(controls) and got[2] != got[3]):
            raise ValueError(("unsigned mismatch", case, q, got, expected))
    return dict(cases=len(cases), positives=len(controls), scheduled_bases=len(bases),
                target_cases=sum(case[1:] == TARGET for case in cases),
                top_bit_cases=sum(k > HALF for k, _, _ in cases),
                header_sha256=sha256(header).hexdigest(),
                output_sha256=sha256(output.encode()).hexdigest())


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
