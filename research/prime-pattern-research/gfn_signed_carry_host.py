"""Replay the signed GFN carry at every lane and check the next Shoup butterfly."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import gfn_boundary_host as boundary
from gfn_compact_host import HERE
from gfn_compact_t4 import configuration
from gfn_tail_host import FIELDS


PROGRAM = r"""
#include <array>
#include <limits>
inline S __mulhi(S a, S b) { return S((I(a)*b)>>32); }
#define __global__
#define __shared__ static
#define __syncthreads() ((void)0)
namespace quartet_lazy {
constexpr U threads = 256, N = length;
using Split = Parts;
template<U a>
Split split(const U*, const uint8_t*, U i) {
    static_assert(a == 1 || a == 3);
    return parts(i);
}
}
namespace lazy {
SHOUP
}
CARRY_KERNEL

constexpr U fields[] = {FIELD_LIST};
U words[6*length];
uint8_t parity[length];
U lifted = 0, above_signed = 0, edge_checks = 0;

template<U q>
void edges(U psi) {
    const lazy::Shoup field(q);
    const auto root = field.encode(psi, q);
    const I limit = unit+(1<<24)+1;
    const S top = D/2+1;
    U previous = 0;
    for (S high : {-top, -top+1, -1, 0, 1, top-1, top}) {
        for (I low : std::array<I,15>{-limit, -unit, -I(q)-1, -I(q), -I(q)+1,
                -(I(1)<<28), -1, 0, 1, (I(1)<<28)-1, q-1, q, q+1, unit, limit}) {
            const U y = gfn_signed_carry::encode<q,SHIFT>(low, high);
            const Wide x = Wide(high)*unit+low;
            assert(y < 3*q && y%q == (x%q+q)%q);
            U a=previous, b=y;
            field.apply<false>(a, b, root);
            const U weighted = W(y)*psi%q;
            assert(a < 4*q && b < 4*q);
            assert(a%q == (W(previous)+weighted)%q && b%q == (W(previous)+q-weighted)%q);
            previous = y;
            ++edge_checks;
        }
    }
    assert((gfn_signed_carry::encode<q,SHIFT>(q, 0) == 2*q));
}

// The kernel only reads values at lower lane indices after each barrier.
// Increasing thread order makes those predecessor values available.
template<U Halo>
void sweep() {
    constexpr U stride = quartet_lazy::threads-Halo;
    constexpr U blocks = (length+stride-1)/stride;
    std::fill_n(parity,length,2);
    U stored = 0;
    for (blockIdx.x=0; blockIdx.x<blocks; ++blockIdx.x) {
        for (threadIdx.x=0; threadIdx.x<quartet_lazy::threads; ++threadIdx.x) {
            const U lane = threadIdx.x;
            const U pos = blockIdx.x*stride+lane-Halo;
            const bool live = lane >= Halo && pos < length;
            if (live) assert(pos == stored && parity[pos] == 2);
            if (blockIdx.x&1) quartet_lazy::carry_signed<1,Halo>(nullptr,words,nullptr,parity);
            else quartet_lazy::carry_signed<3,Halo>(nullptr,words,nullptr,parity);
            if (!live) continue;
            const Wide digit = reference(pos);
            assert(parity[pos] == (U(digit)&1));
            for (U j=0; j<6; ++j) {
                const U q = fields[j], y = words[j*length+pos];
                assert(y < 3*q && y%q == (digit%q+q)%q);
                lifted += y >= 2*q;
                above_signed += y > std::numeric_limits<S>::max();
            }
            ++stored;
        }
    }
    assert(stored == length);
}

int main() {
    for (I odd : {RADIX_ENDPOINTS}) {
        D = odd;
        EDGE_CALLS
        sweep<2>();
        sweep<8>();
    }
    assert(lifted && above_signed);
    std::printf("Digits %u fields %u lifts >=2q %u above INT_MAX %u edge butterflies %u\n",
                4*length,24*length,lifted,above_signed,edge_checks);
}
"""


def program(shift):
    case = "clipped-three" if shift == 48 else "signed-three"
    payload = configuration(case).payload()
    kernel = payload["gfn_signed_kernel.cuh"]
    assert kernel == configuration(case+"-low").payload()["gfn_signed_kernel.cuh"]
    assert "(quartet_lazy::N + threads-halo-1)/(threads-halo)" in kernel
    assert all(f"carry_signed<{m},halo>" in kernel for m in (1, 3))
    assert ("carry_signed<5,halo>" in kernel) == (shift == 53)
    shoup = boundary.section(payload["quartet_lazy.cuh"], "struct Shoup {", "template<class Field>\nvoid prepare")
    prefix = boundary.PROGRAM.split("// All shuffles go upward")[0]
    prefix = prefix.replace("I(1)<<53", f"I(1)<<{shift}").replace("quartet_radix { S D;", "quartet_radix { I D;")
    ends = "2468413345LL, 2911999967LL" if shift == 48 else "77137917, 90999999"
    code = PROGRAM.replace("RADIX_ENDPOINTS", ends).replace("SHIFT", str(shift))
    code = code.replace("SHOUP", shoup).replace("CARRY_KERNEL", kernel.split("template<unsigned halo>")[0])
    code = code.replace("FIELD_LIST", ", ".join(str(q) for q, _ in FIELDS))
    return prefix + code.replace("EDGE_CALLS", "\n        ".join(f"edges<{q}>({psi});" for q, psi in FIELDS))


def sectors(halo):
    size = 1 << 22
    stride = 256-halo
    blocks = (size+stride-1)//stride
    reads = writes = 0
    for block in range(blocks):
        start = block*stride-halo
        for warp in range(start, start+256, 32):
            reads += (warp+31)//8-warp//8+1
            lo, hi = max(start+halo, warp), min(size, warp+32)
            if lo < hi:
                writes += (hi-1)//8-lo//8+1
    print("Halo, blocks, input and output sectors", halo, blocks, 6*reads, 6*writes)
    return 6*(reads+writes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    assert (sectors(2), sectors(8)) == (7_505_424, 6_393_024)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"signed"
        for shift in (53, 48):
            print("Shift", shift, flush=True)
            subprocess.run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3",
                            "-I", str(HERE), "-x", "c++", "-", "-o", binary],
                           input=program(shift), text=True, check=True, timeout=20)
            subprocess.run([binary], check=True, timeout=30)
