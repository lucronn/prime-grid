"""Check full-width clipped and packed GFN triple squares against an exact dense polynomial."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from gfn_boundary_host import section
from gfn_compact_host import HERE
from gfn_compact_t4 import configuration, signed_kernel
import gfn_deferred_carry as deferred
from gfn_strip_middle_host import program as middle_source
from gfn_strip_square import ORACLE, host


PROGRAM = r"""
#include "quartet_radix.h"
using S = int32_t;
using I = int64_t;
using Z = __int128;
inline S __mulhi(S x, S y) { return S((I(x)*y)>>32); }
constexpr U size = transform::size;
constexpr Z base = RADIX_EXPRESSION;
uint8_t parity[size], next_bit[size];
ORACLE_CODE

// Current columns use two transposes. The middle uses four. Each replay
// reads the completed snapshots for earlier transposes in its block.
namespace lazy {
using transform::reorder;
COLUMN_CODE
}
namespace tail_trial {
using lazy::Shoup;
using lazy::run;
using transform::reorder;
MIDDLE_CODE
}
#undef __shared__
#define __shared__ static
#define __syncthreads() ((void)0)
#include "host_carry.h"
SIGNED_CODE

template<U q>
U encode(I delta) {
    const Z digit = common+delta;
    const U x = gfn_signed_carry::encode<q,48>(I(digit & ((Z(1)<<48)-1)),S(digit >> 48));
    assert(x < 3*q && x%q == (common+delta)%q);
    return x;
}

void columns(bool inverse, U field, U* dst, const U* src, const uint2* table) {
    for (U block=0; block<512; ++block) {
        blockIdx = {block,field};
        for (transform::stage=0; transform::stage<=2; ++transform::stage) {
            for (threadIdx.x=0; threadIdx.x<512; ++threadIdx.x) {
                transform::pass = 0;
                if (inverse) lazy::columns<lazy::Shoup,true>(dst,src,table);
                else lazy::columns<lazy::Shoup,false>(dst,src,table);
                assert(transform::pass == 2);
            }
        }
    }
}

void square(U field, U (*input)(I)) {
    const U q = lazy::primes[field];
    lazy::moduli[field] = q;
    std::unique_ptr<uint2[]> table(new uint2[lazy::length*6]);
    lazy::prepare<lazy::Shoup>(table.get()+field*lazy::length,field);
    std::unique_ptr<U[]> work(new U[6*size]);
    U* digits = transformed.get()+field*size;
    std::fill_n(digits,size,input(0));
    for (int j=0; j<3; ++j) digits[index_of_change[j]] = input(change[j]);
    columns(false,field,work.get(),transformed.get(),table.get());
    for (U block=0; block<1024; ++block) {
        blockIdx = {block,field};
        const U physical = (block>>1)^((block&1) ? 1023 : 0);
        U* row = work.get()+field*size+physical*4096;
        std::array<U,4096> saved;
        std::copy_n(row,4096,saved.begin());
        for (transform::stage=0; transform::stage<=4; ++transform::stage) {
            std::copy_n(saved.data(),4096,row);
            for (threadIdx.x=0; threadIdx.x<256; ++threadIdx.x) {
                transform::pass = 0;
                tail_trial::middle<2>(work.get(),table.get());
                assert(transform::pass == 4);
            }
        }
    }
    columns(true,field,transformed.get(),work.get(),table.get());
    for (U i=0; i<size; ++i) {
        const auto t = coefficient(i);
        const Z residue = ((t.w*base+t.v)%q*base+t.u)%q;
        assert(digits[i] < q && W(digits[i])*2048%q == (residue+q)%q);
    }
    std::printf("Matched field %u\n",q);
}

template<U Halo>
void carry() {
    // Only earlier lanes supply halo values, so increasing order suffices.
    std::unique_ptr<U[]> output(new U[6*size]);
    std::fill_n(next_bit,size,2);
    constexpr U stride = quartet_lazy::threads-Halo;
    for (blockIdx.x=0; blockIdx.x*stride<size; ++blockIdx.x)
        for (threadIdx.x=0; threadIdx.x<quartet_lazy::threads; ++threadIdx.x)
            quartet_lazy::carry_signed<3,Halo>(transformed.get(),output.get(),parity,next_bit);
    U negative = 0, lifts = 0;
    for (U i=0; i<size; ++i) {
        const Z value = expected(i,3);
        negative += value < 0;
        assert(next_bit[i] == (U(value)&1));
        for (U j=0; j<6; ++j) {
            const U q = lazy::primes[j], y = output[j*size+i];
            assert(y < 3*q && y%q == (value%q+q)%q);
            lifts += y >= 2*q;
        }
    }
    assert(negative == size/2 && lifts > 0);
    std::printf("Halo %u, signed digits %u, fields %u, negative %u, lifts %u\n",
                Halo,size,6*size,negative,lifts);
}

// Both inputs have 1 at position 2 and B/4 at L-1. The plain square
// adds 1 at position 1. The triple instead adds floor(B/12) at L-2.
template<U Multiplier>
void sparse_wrap() {
    constexpr bool triple = Multiplier == 3;
    constexpr Z a = base/12;
    std::fill_n(parity,size,0);
    parity[2] = 1;
    if (triple) parity[size-2] = U(a)&1;
    else parity[1] = 1;
    std::unique_ptr<U[]> output(new U[6*size]);
    constexpr Z coeff[] = {triple ? -2*a : -base/2,-base/2,triple ? 0 : 1,triple ? 0 : 2,1};
    constexpr Z target[] = {triple ? -6*a : -base/2,-base/2,triple ? -1 : 1,triple ? 0 : 2,Multiplier};
    for (U j=0; j<6; ++j) {
        const U q = lazy::primes[j];
        const W inverse = transform::power(2048,q-2,q);
        U* t = transformed.get()+j*size;
        std::fill_n(t,256,0);
        std::fill_n(t+size-8,8,0);
        for (U i=0; i<5; ++i)
            t[i] = W((coeff[i]%q+q)%q)*inverse%q;
        // The wrap at L-2 contributes −B²/16. Avoid forming B².
        t[size-2] = W(q-(base/16%q)*(base%q)%q)*inverse%q;
        if (triple) {
            t[size-3] = W(q-(a%q)*(base/2%q)%q)*inverse%q;
            t[size-4] = W(q-(a%q)*(a%q)%q)*inverse%q;
        }
    }
    blockIdx.x = 0;
    for (threadIdx.x=0; threadIdx.x<256; ++threadIdx.x)
        quartet_lazy::carry_signed<Multiplier,8>(transformed.get(),output.get(),parity,next_bit);
    for (U i=0; i<5; ++i) {
        assert(next_bit[i] == (U(target[i])&1));
        for (U j=0; j<6; ++j) {
            const U q = lazy::primes[j];
            if (output[j*size+i]%q != (target[i]%q+q)%q)
                throw std::runtime_error("failed sparse predecessor control");
        }
    }
    std::printf("Matched sparse wrap %u\n",Multiplier);
}

int main() {
    sparse_wrap<1>();
    sparse_wrap<3>();
    std::fill_n(parity,size,1);
    for (U pos : index_of_change) parity[pos] = 0;
    SQUARE_CALLS
    carry<2>();
    carry<8>();
}
"""


def build(data, packed):
    transform = middle_source().split('#include "gfn_strip_middle.cuh"')[0]
    transform = transform.replace("snapshot[passes][4096]", "snapshot[passes][8192]")
    transform = transform.replace("constexpr int passes = 8;", "constexpr int passes = 4;")
    oracle = "\n".join([
        section(host.PROGRAM, "struct Terms", "#if defined(DENSE_SQUARE)"),
        section(ORACLE, "// All L digits", "template<bool Inverse>"),
        section(host.PROGRAM, "Terms scaled(", "template<U q, U inverse>"),
    ])
    base = "Z(quartet_radix::square)<<16" if packed else "Z(quartet_radix::D)<<48"
    code = PROGRAM.replace("RADIX_EXPRESSION", base).replace("ORACLE_CODE", oracle)
    code = code.replace("COLUMN_CODE", section(data["quartet_lazy.cuh"],
                        "template<class Field, bool Inverse>", "template<class Field, bool Paired, int Blocks>"))
    code = code.replace("MIDDLE_CODE", section(data["gfn_tail.cu"],
                        "template<int Degree, class Field=Shoup>", "template<int Degree>\nstruct Variant"))
    code = code.replace("SIGNED_CODE", data["gfn_signed_kernel.cuh"].split("template<unsigned halo>")[0])
    calls = [f"square({i},encode<lazy::primes[{i}]>);" for i in range(6)]
    return transform+code.replace("SQUARE_CALLS", "\n    ".join(calls))


def packed_payload(data):
    """Use the doubled exponent's redundant quotient limbs and signed converter."""
    d = 68_183*51_868
    assert d == 3_536_515_844 and deferred.LOW <= d <= deferred.HIGH
    high = (deferred.HIGH**2 >> 33)+5
    low = 3*(1 << 48)+(1 << 24)+2
    assert high < 1 << 31
    for q, _ in host.FIELDS:
        r = ((1 << 48)+q//2)%q-q//2
        assert low+high*abs(r) < 1 << 59
    source = data["quartet_lazy_carry.cuh"]
    launcher = source[source.index("inline void carry_lazy"):]
    lazy = deferred.header(True)+launcher
    result = data.copy()
    result["quartet_radix.h"] = deferred.packed.radix(d)
    result["quartet_lazy_carry.cuh"] = lazy
    result["gfn_signed_kernel.cuh"] = signed_kernel(lazy, 48)
    return result


def replay(payload, packed):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/"quartet_radix.h").write_text(payload["quartet_radix.h"])
        carry = section(payload["quartet_lazy_carry.cuh"], "namespace quartet_lazy {", "inline void carry_lazy")
        (folder/"host_carry.h").write_text(carry)
        binary = folder/"square"
        subprocess.run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                        "-I", tmp, "-I", str(HERE), "-x", "c++", "-", "-o", binary],
                       input=build(payload, packed), text=True, check=True, timeout=20)
        subprocess.run([binary], check=True, timeout=45)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    clipped = configuration("clipped-three").payload()
    print("Clipped", flush=True)
    replay(clipped, False)
    print("Packed", flush=True)
    replay(packed_payload(clipped), True)
