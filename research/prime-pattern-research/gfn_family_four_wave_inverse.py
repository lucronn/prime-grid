"""Check the CUDA inverse seeds and all 23 squares against exact integer powers."""

from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from struct import iter_unpack, pack, unpack_from
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from flint import fmpz

from gfn_family_four_gate import serial_prefix
from gfn_family_four_wave_plan import DIGEST


WIDTHS = (33, 36, 40, 41, *range(73, 86))
RADIX = 1 << 87
WRONG_T = (1 << 48)+2

DRIVER = r"""
#define FOUR_WAVE_SERIAL
#include "gfn_family_four_wave.cuh"
#include <cstdio>
using namespace four_wave;

int main() {
    static_assert(left == 77 && sizeof(Digits) == 12);
    Plan plan;
    if (std::fread(&plan, sizeof(plan), 1, stdin) != 1) return 2;
    W t;
    while (std::fread(&t, sizeof(t), 1, stdin) == 1) {
        const Position p(4*t);
        for (U i=0; i<left; ++i) {
            Digits z = inverse_seed(p,t,plan.prime[i]);
            Digits powers[24];
            powers[0] = z;
            for (U j=1; j<=23; ++j) {
                z = inverse_gate::square(z,p.modulus,0);
                if (z.value() >= 2*p.q) return 3;
                powers[j] = canonical(p,z);
            }
            if (std::fwrite(powers,sizeof(powers),1,stdout) != 1) return 4;
        }
    }
    // The constructor takes 4*t, but using the same argument in reciprocal
    // changes its modulus. At this prime the two residues differ modulo 5.
    constexpr W changed = (W(1)<<48)+2;
    const Position p(4*changed);
    const Digits wrong = inverse_seed(p,4*changed,5);
    if (std::fwrite(&wrong,sizeof(wrong),1,stdout) != 1) return 5;
    return std::feof(stdin) && std::fflush(stdout)==0 ? 0 : 6;
}
"""


def cases(seeds):
    """One prime and one composite coprime to all seeds at each width."""
    product = prod(seeds)
    for bits in WIDTHS:
        first = 1 << (bits-25)
        # Approach the upper arithmetic limit from below in the 85-bit band.
        start, step = (2*first-1, -1) if bits == 85 else (first, 1)
        seen = set()
        for t in range(start, start+4096*step, step):
            q = (t << 24)+1
            if q.bit_length() != bits or gcd(q,product) != 1:
                continue
            prime = bool(fmpz(q).is_prime())
            if prime not in seen:
                seen.add(prime)
                yield t
            if len(seen) == 2:
                break
        assert len(seen) == 2, bits


def verify(folder, plan_bytes):
    """Compile in the supplied header directory and compare every returned limb."""
    if not __debug__:
        raise RuntimeError("Enable inverse checks")
    assert sha256(plan_bytes).hexdigest() == DIGEST
    primes = unpack_from("<82I",plan_bytes)
    seeds = primes[:77]
    positions = list(cases(primes))
    assert len(positions) == 34 and WRONG_T in positions and seeds[1] == 5
    data = plan_bytes + b"".join(pack("<Q",t) for t in positions)
    with TemporaryDirectory(dir=folder) as tmp:
        binary = Path(tmp).resolve()/"inverse"
        run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-x", "c++", "-", "-o", binary],
            input=serial_prefix()+DRIVER, text=True, cwd=folder, check=True, timeout=30)
        result = run([binary], input=data, stdout=PIPE, cwd=folder, check=True, timeout=30)

    count = len(positions)*len(seeds)
    assert len(result.stdout) == 12*(24*count+1)
    records = iter_unpack("<3I",result.stdout)
    for t in positions:
        q = (t << 24)+1
        for seed in seeds:
            for j in range(24):
                a,b,c = next(records)
                assert max(a,b,c) < 1 << 29
                expected = RADIX*pow(seed,-(1 << j),q) % q
                assert a+(b<<29)+(c<<58) == expected, (t,seed,j)
    a,b,c = next(records)
    q = (WRONG_T << 24)+1
    assert fmpz(q).is_prime() and a+(b<<29)+(c<<58) != RADIX*pow(5,-1,q) % q
    assert next(records,None) is None
    print("Prime and composite moduli per class, inverses, squares, wrong-t rejections",
          len(WIDTHS), count, 23*count, 1)
