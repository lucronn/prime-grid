"""Split the old paired FP block into two independent 2:1 mixed blocks."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_float_middle_t4 import Trial, TRANSFORM
from gfn_discovery_float_middle_native import MIDDLE
from gfn_discovery_match_t4 import manifest
from gfn_five_sources import _replace


ROOT = Path(__file__).parent
OPS = "gfn_discovery_float_ops.h"
INTEGER = "gfn_skipped_pair_transform.cuh"
SQUARE = "gfn_discovery_float_square.cpp"
HEADERS = (OPS, TRANSFORM, "gfn_discovery_float_pack.h", "gfn_discovery_float_roots.h",
           "gfn_dither_ntt.h", INTEGER, "gfn_parity_oriented.cuh", "gfn_parity_dither_ntt.h")

DEVICE = r"""#include <cuda_runtime.h>
#include "gfn_skipped_pair_transform.cuh"
#include "gfn_discovery_float_transform.cuh"

namespace fp = float_ntt;
namespace integer = folded_transform::detail;
using float_pack::Split;
using U = uint32_t;

// Each of two launches has grid (512,2), block 768 and 51,200 dynamic shared bytes.
// Thread groups [0,256), [256,512), [512,768) use barriers 1, 2, 3.
static_assert(sizeof(integer::TileWord)*1088==17408);
template<bool Small>
__global__ void __launch_bounds__(768,1)
balanced(U* dst, const U* src, const folded_transform::Bank* roots,
         Split packed_dst, Split packed_src, const fp::Bank* banks) {
    extern __shared__ __align__(16) unsigned char scratch[];
    const int t = threadIdx.x;
    if (t<256) {
        fp::row_single<Small>(packed_dst,packed_src,banks,reinterpret_cast<float*>(scratch));
    } else {
        const int part = (t>>8)-1;
        const int field = 2*fp::field_index<Small>(blockIdx.y)+part;
        auto* row = reinterpret_cast<integer::TileWord*>(scratch+16384+part*17408);
        integer::integer_row(dst,src,roots,field,blockIdx.x,t&255,row);
    }
}
template __global__ void balanced<true>(U*, const U*, const folded_transform::Bank*,
                                         Split, Split, const fp::Bank*);
template __global__ void balanced<false>(U*, const U*, const folded_transform::Bank*,
                                          Split, Split, const fp::Bank*);
"""


def sources():
    data = Trial.payload()
    assert manifest(data) == MIDDLE
    inputs = {name: data[name] for name in HEADERS}
    inputs[INTEGER] = _replace(inputs[INTEGER], 'asm volatile("barrier.sync 2, 256;" ::: "memory");',
        'asm volatile("barrier.sync %0, 256;" :: "r"(2+(threadIdx.x>>9)) : "memory");')
    inputs[OPS] = _replace(inputs[OPS], "float_pack::slot((thread>>4)&1,digit,thread/32,thread%16)",
                          "float_pack::slot(0,digit,thread/16,thread%16)")
    source = inputs[TRANSFORM]
    for old, new in (
        ("barrier.sync 1, 512;", "barrier.sync 1, 256;"),
        ("void row_pair(", "void row_single("),
        ("const int physical = 2*int(blockIdx.x);", "const int physical = int(blockIdx.x);"),
        ("const int start = physical+((t>>4)&1);", "const int start = physical;"),
        ("const int natural = row+16*(t/256);", "const int natural = row;"),
        ("(t/32*4+field)*float_pack::span+physical*16+t%32",
         "(t/16*4+field)*float_pack::span+physical*16+t%16"),
    ):
        source = _replace(source, old, new)
    inputs[TRANSFORM] = source
    inputs["square.cu"] = DEVICE
    return inputs


def ownership():
    integer, packed = set(), set()
    for small in (True, False):
        for y in range(2):
            field = y if small else y+2
            for block in range(512):
                packed.add((field, block))
                for part in range(2):
                    t = 256*(1+part)
                    assert 2+(t>>9) == 2+((t+255)>>9) == 2+part
                    integer.add((field*2+part, block))
    assert packed == {(i, b) for i in range(4) for b in range(512)}
    assert integer == {(i, b) for i in range(8) for b in range(512)}
    print("Disjoint FP and integer rows", len(packed), len(integer))


def host_square():
    """Use the original column passes and CPU oracles with a 256-lane middle."""
    source = (ROOT/SQUARE).read_text()
    before, middle = source.split("template<int From, int To>")
    middle, after = middle.split("void transform_field(")
    for old, new, count in (
        ("t<512", "t<256", 7), ("scratch[8192]", "scratch[4096]", 1),
        ("physical+=2", "++physical", 1), ("physical+((t>>4)&1)", "physical", 2),
        ("t/32*4*float_pack::span+physical*16+t%32",
         "t/16*4*float_pack::span+physical*16+t%16", 2),
        ("(row+16*(t/256))", "row", 3),
    ):
        assert middle.count(old) == count, (old, middle.count(old))
        middle = middle.replace(old, new)
    return before+"template<int From, int To>"+middle+"void transform_field("+after


def replay(inputs):
    import gfn_discovery_float_chain as chain
    from gfn_discovery_float_emit import make_plan, write_headers
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        for name, body in inputs.items():
            (folder/name).write_text(body)
        (folder/SQUARE).write_text(host_square())
        flags = ["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                 "-fno-fast-math", "-ffp-contract=off", "-fsanitize=undefined",
                 "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT]
        binary = folder/"check"
        run([*flags, folder/SQUARE, "-o", binary], check=True, timeout=90)
        run([binary], check=True, timeout=120)
        chain.stage(folder)
        write_headers(folder, make_plan(484))
        run([*flags, "-DCHAIN_REPLAY", ROOT/"gfn_discovery_float_chain.cpp",
             folder/SQUARE, "-o", binary], check=True, timeout=90)
        run([binary], check=True, timeout=120)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=Path)
    args = parser.parse_args()
    ownership()
    inputs = sources()
    print("Layout manifest", manifest(inputs))
    if args.stage:
        args.stage.mkdir(parents=True)
        for name, body in inputs.items():
            (args.stage/name).write_text(body)
    else:
        replay(inputs)
