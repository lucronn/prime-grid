"""Host checks for both grid divisors, signed carries and small GMP checkpoints."""

from pathlib import Path
from struct import pack
from subprocess import run
from tempfile import TemporaryDirectory
from unittest.mock import patch

from gfn_bases import carry
from gfn_five_sources import _replace
from gfn_grid_quartet import adapt
from gfn_rectangle_carry import replay
from gfn_rounded_t4 import configuration
from gfn_symmetric_carry import bounds


CASES = (("low", 425_666_959_249, 1), ("high", 55_826_137_939, 4))


CHECK = r"""
void check() {
    using Wide = unsigned __int128;
    const Wide base = (Wide(quartet_radix::D)*quartet_radix::D) << (2*grid_shift);
    assert(base == gmp_check::radix);
    constexpr unsigned limit = 1u<<28;
    int changes[2] = {};
    for (unsigned digit : {0u,1u,2u,limit/2-1,limit/2,limit-2,limit-1,limit}) {
        for (int delta : {-1,0,1}) {
            const Wide value = digit*base+delta;
            if (value >= base*limit) continue;
            const Wide before = value >> 28;
            quartet_lazy::Remainder r = {uint64_t(before>>16),unsigned(before)&65535};
            const unsigned estimate = __umulhi(unsigned(r.hi>>32),quartet_radix::reciprocal)>>3;
            const unsigned q = quartet_lazy::divide28(r,unsigned(value)&(limit-1));
            assert(q == value/base && (Wide(r.hi)<<16)+r.lo == value%base);
            assert(q-estimate<=1);
            ++changes[q-estimate];
        }
    }
    assert(changes[0] && changes[1]);
    uint32_t before[192], after[192], lazy[192];
    uint8_t parity[32];
    for (auto p : {before,after,lazy}) assert(std::fread(p,4,192,stdin)==192);
    assert(std::fread(parity,1,32,stdin)==32);
    assert(gmp_check::verify_prefix(before,after));
    assert(gmp_check::verify_result(before,after,3));
    assert(!gmp_check::verify_result(before,after,1));
    assert(lazy_check::verify_equivalent(after,lazy,parity));
    std::cout << "D " << quartet_radix::D << " quotient edges without/with correction "
              << changes[0] << "/" << changes[1] << "\n";
}
"""


def checkpoint(d, shift):
    base = (d << shift)**2
    modulus = base**32+1
    seed = pow(3, 5000, modulus)
    result = 3*seed**2 % modulus

    def digits(x, offset):
        row = []
        for _ in range(32):
            x, y = divmod(x+offset, base)
            row.append(y-offset)
        row[0] -= x
        return row

    def image(values, fields):
        return pack("<192I", *(v % q for q in fields for v in values))

    lazy = digits(result, base//2)
    return (image(digits(seed, 0), carry.REF)+image(digits(result, 0), carry.REF)
            +image(lazy, carry.LAZY)+bytes(x & 1 for x in lazy))


def main(folder, fixtures=CASES):
    bounds()
    headers = {}
    cases = []
    calls = []
    payload = bytearray()
    for point, d, shift in fixtures:
        data = configuration(point).payload()
        adapt(data, d, shift)
        headers[d] = f"""#define QUARTET_ODD {d}ULL
#define PACKED_D {d}ULL
#define GFN_BASE_SHIFT {shift}
constexpr unsigned grid_shift = GFN_BASE_SHIFT;
{data["quartet_radix.h"]}
#undef QUARTET_ODD
#undef PACKED_D
#undef GFN_BASE_SHIFT
"""
        wide = data["quartet_carry.cuh"].split("inline void carry_square")[0]
        lazy = data["quartet_lazy_carry.cuh"].split("inline void carry_lazy")[0]
        if cases:
            assert (wide, lazy) == kernels
        kernels = wide, lazy
        validator = _replace(data["quartet_validate.cpp"], "int depth = 22;", "int depth = 5;")
        equivalent = _replace(data["quartet_lazy_validate.cpp"], "1UL << 22;", "1UL << 5;")
        cases.append(f"""
namespace grid_{point} {{
{carry.clean(headers[d])}
{carry.clean(lazy)}
#define GFN_BASE_SHIFT grid_shift
namespace gmp_check {{
{carry.clean(validator)}
}}
namespace lazy_check {{
{carry.clean(equivalent)}
}}
#undef GFN_BASE_SHIFT
{CHECK}
}}
""")
        calls.append(f"grid_{point}::check();")
        payload.extend(checkpoint(d, shift))
    with patch.object(carry, "COUNT", 1024), patch.object(carry, "INPUTS", ()):
        setup = carry.host_code().split("int main(){")[0]
        replay(folder, list(headers), *kernels, 48, headers.__getitem__,
               radix_expression="(Z(static_cast<unsigned long>(D))*static_cast<unsigned long>(D))"
                                "<<(2*grid_shift)")
    program = setup+"""
#include <array>
#include <cstdio>
namespace quartet_schedule {
constexpr struct { unsigned first; } prefix = {10001};
constexpr unsigned witness = 3, multiplier = 3;
}
"""+"".join(cases)+"int main() {"+"".join(calls)+"}\n"
    binary = folder/"grid"
    run(["clang++", "-std=c++17", "-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", "-x", "c++", "-",
         "-lgmpxx", "-lgmp", "-o", binary], input=program, text=True, timeout=30, check=True)
    run([binary], input=payload, timeout=10, check=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for the grid controls")
    with TemporaryDirectory() as tmp:
        main(Path(tmp))
