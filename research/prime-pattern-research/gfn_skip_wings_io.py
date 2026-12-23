"""Run the GPU source's actual global index expressions on tagged CPU arrays."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_skip_wings import rounded, sources


def endpoints(source, ring):
    signature = "void ring_columns(" if ring else "columns(U* dst,"
    section = source.split(signature, 1)[1].split("\n}", 1)[0]
    before, rest = section.split("    if constexpr (!Inverse) {", 1)
    after = rest[rest.index("    U* out0 ="):]
    keep = ("    const int ", "    constexpr int ", "    const U* in", "    x.r")
    load = [line for line in before.splitlines() if line.startswith(keep) and "int second" not in line]
    assert len(load) == 25 and after.count("] = U(x.r") == 16
    return "\n".join(load)+"\n"+after


def program(source):
    # No arithmetic between input and output. Each stored element must still
    # hold exactly its unique expected source address, including on the ring.
    return r"""
#include "gfn_pair_transform.cuh"
#include <cassert>
#include <iostream>
#include <numeric>
using namespace pair_transform;
using namespace pair_transform::detail;

struct Index { int x, y; };
template<bool Inverse, bool Held, bool Ring>
void check() {
    constexpr int input = Ring && !Inverse ? 32 : 4096;
    constexpr int output = Ring && Inverse && !Held ? 32 : 4096;
    std::vector<U> from(512*input), to(512*output);
    std::iota(from.begin(),from.end(),1u);
    for (int half : {0,16}) {
        const U* src = from.data()+(Ring ? half : 0);
        U* dst = to.data()+(Ring ? half : 0);
        for (int t=0; t<512; ++t) {
            const Index threadIdx{t,0}, blockIdx{half/16,0};
            ColumnWords x;
            if constexpr (Ring) {
""" + endpoints(source, True) + """
            } else {
""" + endpoints(source, False) + r"""
            }
        }
    }
    for (int col=0; col<32; ++col) {
        for (int t=0; t<32; ++t) {
            const int h = t&1;
            const int outer = 16*h + (t&14) + t/16;
            for (int r=0; r<16; ++r) {
                const int inside = 32*r+t;
                const int outside = 32*(r^(h*(Inverse ? 5 : 2)))+outer;
                const int read = Inverse ? inside : outside;
                const int write = Inverse ? outside : inside;
                assert(to.at(write*output+col)==1+U(read*input+col));
            }
        }
    }
    std::cout << "Inverse held ring verified " << Inverse << Held << Ring << " 16384\n";
}
int main() {
    check<false,false,false>();
    check<true,false,false>();
    check<false,false,true>();
    check<true,false,true>();
    check<true,true,true>();
}
"""


def check(folder):
    headers = sources("wings", "one")
    assert headers[rounded.LAYOUT] == sources("wings", "four")[rounded.LAYOUT]
    for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(headers[name])
    source = folder/"io.cpp"
    source.write_text(program(headers[rounded.LAYOUT]))
    binary = folder/"io"
    run([*rounded.paired.COMPILER, "-I", folder, "-I", rounded.ROOT, source, "-o", binary],
        check=True, timeout=30)
    run([binary], check=True, timeout=10)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
