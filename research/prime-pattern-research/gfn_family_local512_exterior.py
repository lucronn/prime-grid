"""Stage the two-column d=484 pipelines and compile their sm_75 virtual instructions."""

from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

HEADER = "gfn_family_local512_exterior.cuh"
PIPELINES = f"""#include <{HEADER}>
template __global__ void paired_exterior::pipeline<1>(
    unsigned*, const pair_transform::Bank*, const uint16_t*, const uint8_t*, uint8_t*);
template __global__ void paired_exterior::pipeline<3>(
    unsigned*, const pair_transform::Bank*, const uint16_t*, const uint8_t*, uint8_t*);
"""
CONVERSIONS = f"""#include <{HEADER}>
template __global__ void paired_exterior::convert_image<false>(unsigned*, const unsigned*);
template __global__ void paired_exterior::convert_image<true>(unsigned*, const unsigned*);
template __global__ void paired_exterior::convert_side<false,uint8_t>(uint8_t*, const uint8_t*);
template __global__ void paired_exterior::convert_side<true,uint8_t>(uint8_t*, const uint8_t*);
template __global__ void paired_exterior::convert_side<false,uint16_t>(uint16_t*, const uint16_t*);
template __global__ void paired_exterior::convert_side<true,uint16_t>(uint16_t*, const uint16_t*);
"""


def phase(body):
    """Keep the exact skipped arithmetic and change the global and shared ports."""
    from gfn_five_sources import _replace

    body = _replace(
        body,
        """template<int Width, bool Before, bool Inverse>
STRIP_INLINE void phase(U* image, S* stripe, const Bank* table, S* scratch, int lane""",
        """template<bool Before, bool Inverse>
PAIR_STEP void phase(U* image, U* slab, const Bank* table, int lane, int start""",
    )
    body = _replace(
        body,
        """    const int inside = lane%16+(lane/16)*32;
    const int outside = resident::slot<Width>(outer/16,lane%16);""",
        """    S* scratch = reinterpret_cast<S*>(slab);
    const int inside = paired_exterior::image(0,lane/16,start+(lane&1));
    const int outside = paired_exterior::transpose<256>(outer,0);""",
    )
    assert body.count("resident::transpose<Width,") == 68
    body = body.replace("resident::transpose<Width,", "paired_exterior::transpose<")
    for i in range(16):
        original = f"stripe[outside+{i}*32*Width]"
        target = f"scratch[outside^paired_exterior::transpose<256>(0,{i})]"
        entry = f"image[inside+{i}*1024]"
        assert body.count(original) == body.count(entry) == 2
        body = body.replace(original, target).replace(entry, f"image[inside+{i}*128]")
    assert "resident::" not in body and "Width" not in body
    return body


def inputs():
    from gfn_discovery_parity_kernel import ROOT, kernel, rounded
    from gfn_discovery_resident import payload

    data = payload()
    result = {
        name: data[name] for name in (rounded.ARITHMETIC, "gfn_dither_ntt.h", kernel.CARRY, kernel.PLAN)
    }
    header = data[rounded.LAYOUT]
    # Keep the original root setup and host functions. Only the paired
    # pipelines are instantiated, so omit the obsolete kernels and launcher.
    for start, end in (
        ("template<int From, int To>\nPAIR_INLINE void reorder", "#endif\n} // namespace detail"),
        ("inline void square(const U* input", "#endif\n} // namespace pair_transform"),
    ):
        at = header.index(start)
        header = header[:at] + header[header.index(end, at) :]
    assert "__global__" not in header
    result[rounded.LAYOUT] = header
    result[HEADER] = (ROOT / HEADER).read_text()
    result["paired_phase.inc"] = phase(data["resident_phase.inc"])
    result["square.cu"] = PIPELINES
    return result


def conversion_inputs():
    return inputs() | {"square.cu": CONVERSIONS}


def conversions(folder, header):
    """Run the emitted conversion code at its real launch shapes with a host fence."""
    first = header.index("#if defined(__CUDACC__) || defined(__CUDA__)\ntemplate<bool Before")
    last = header.index("// Disjoint buffers", first)
    host = header[:first] + header[last:].replace(
        "#endif\n} // namespace paired_exterior", "} // namespace paired_exterior"
    )
    (folder / "paired_host.hpp").write_text(host)
    source = r"""
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <numeric>
#include <vector>

struct Dim { int x, y, z; };
Dim blockIdx{}, threadIdx{};
bool fill;
unsigned __shfl_xor_sync(unsigned, unsigned, unsigned);
#define __global__
#define __launch_bounds__(...)
#define __shared__ static
#define __syncthreads() do { if (fill) return; } while (false)
#include "paired_host.hpp"

using namespace paired_exterior;
template<int Lanes, class F>
void launch(int y, int z, F action) {
    for (int k=0; k<z; ++k)
        for (int j=0; j<y; ++j)
            for (int i=0; i<128; ++i) {
                blockIdx = {i,j,k};
                for (bool first : {true,false}) {
                    // Repeating the same tile writes after the fence is harmless.
                    fill = first;
                    for (threadIdx.x=0; threadIdx.x<Lanes; ++threadIdx.x) action();
                }
            }
}

void fields_check() {
    std::vector<U> old(fields*length), packed(fields*length,~0u);
    std::iota(old.begin(),old.end(),0u);
    launch<256>(64,fields,[&]{convert_image<false>(packed.data(),old.data());});
    for (int f=0; f<fields; ++f)
        for (int i=0; i<length; ++i) {
            const int c = 4*(i/2048)+(i/4)%4;
            const int r = 8*((i/32)%64)+4*((i/16)%2)+i%4;
            const int expected = (((c/32)*fields+f)*rows+r)*32+c%32;
            assert(packed[f*length+i]==U(expected));
        }
    std::fill(old.begin(),old.end(),~0u);
    launch<256>(64,fields,[&]{convert_image<true>(old.data(),packed.data());});
    for (U i=0; i<old.size(); ++i) assert(old[i]==i);
}

template<class T>
void side_check() {
    std::vector<T> old(length), packed(length);
    // All index bits must make the round trip, including the high row bits.
    for (int shift=0; shift<21; shift+=8*sizeof(T)) {
        for (int i=0; i<length; ++i) old[i]=T(i>>shift);
        launch<512>(32,1,[&]{convert_side<false>(packed.data(),old.data());});
        for (int i=0; i<length; ++i) {
            const int c = 2*(i/1024)+(i/16)%2;
            const int r = 256*(i%2)+32*((i/2)%8)+(i/32)%32;
            assert(packed[i]==old[columns_per_row*r+c]);
        }
        for (T& x : old) x ^= T(~0u);
        launch<512>(32,1,[&]{convert_side<true>(old.data(),packed.data());});
        for (int i=0; i<length; ++i) assert(old[i]==T(i>>shift));
    }
}

int main() {
    fields_check();
    side_check<uint8_t>();
    side_check<uint16_t>();
    std::printf("Converted and restored %d field words and %d parity and draw addresses\n",
                fields*length,length);
}
"""
    binary = folder / "conversions"
    run(
        [
            "clang++",
            "-std=c++17",
            "-O2",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-fsanitize=undefined",
            "-fno-sanitize-recover=all",
            "-I",
            folder,
            "-x",
            "c++",
            "-",
            "-o",
            binary,
        ],
        check=True,
        text=True,
        input=source,
        timeout=30,
        cwd=folder,
    )
    run([binary], check=True, timeout=30)


def virtual():
    from gfn_discovery_mont_pair import FUNNEL
    from gfn_discovery_parity_kernel import kernel
    from gfn_dither_columns_ptx import kernel_bodies

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        data = inputs()
        for name, source in data.items():
            (folder / name).write_text(source)
        runtime = kernel.RUNTIME + kernel.WARP + kernel.EXTRA + kernel.SHUFFLE + FUNNEL
        (folder / "cuda_runtime.h").write_text(runtime)
        (folder / "cooperative_groups.h").write_text(kernel.STUB)
        for unit, count in ((PIPELINES, 2), (CONVERSIONS, 6)):
            (folder / "square.cu").write_text(unit)
            signature = sha256()
            for path in sorted(data):
                signature.update(f"{path} {sha256((folder / path).read_bytes()).hexdigest()}\n".encode())
            print("Source map", signature.hexdigest())
            kernels = list(kernel_bodies(folder, "#include <square.cu>\n"))
            assert len(kernels) == count
            for name, body, ops in kernels:
                assert ".local " not in body and "call.uni" not in body
                print(
                    name, ops.total(), "barriers", ops["bar.sync"], "shuffles", ops["shfl.sync.bfly.b32"]
                )
                if unit == PIPELINES:
                    assert "pipeline" in name
                    # Two halo fences, the grid stub, then four fences per pair.
                    assert ops["bar.sync"] == 2 + 1 + 4
                    # Three eight-word exchanges, six halo and seven regular shuffles.
                    assert ops["shfl.sync.bfly.b32"] == 3 * 8 + 6 + 7
                    assert ops["st.global.b32"] == 16 and ops["st.global.b8"] == 1
                    assert ops["ld.global.b16"] == 4 and not ops["ld.global.b8"]
                    print("Global sites", {k: v for k, v in ops.items() if ".global." in k})
                else:
                    assert "convert_" in name and ops["bar.sync"] == 1
        conversions(folder, data[HEADER])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and instruction checks")
    virtual()
