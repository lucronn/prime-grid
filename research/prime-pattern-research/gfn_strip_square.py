"""Verify one dense full-width 3*x^2 with a closed-form negacyclic convolution."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import gfn_strip_columns_host as columns
import gfn_strip_host as host
import gfn_strip_middle_host as middle
from gfn_boundary_host import section
from gfn_compact_host import ARCHIVE, HERE


ORACLE = r"""
// All L digits are B/2-1, with three sparse changes. The linear terms
// change sign before their support. Quadratic terms wrap at most once.
constexpr U index_of_change[] = {1,8191,257*8192+3};
constexpr I change[] = {-5,-32769,-131071};
constexpr Z common = base/2-1;
std::unique_ptr<U[]> transformed(new U[6*size]);

Terms coefficient(U pos) {
    const I count = 2*I(pos)+2-size;
    I linear = 0, quadratic = 0;
    for (int j=0; j<3; ++j) {
        linear += pos < index_of_change[j] ? -change[j] : change[j];
        for (int k=0; k<3; ++k) {
            const U place = index_of_change[j]+index_of_change[k];
            if (place%size == pos)
                quadratic += (place<size ? 1 : -1)*change[j]*change[k];
        }
    }
    // count*(B^2/4-B+1) + (B-2)*linear + quadratic.
    return {count-2*linear+quadratic,(count%4)*(base/4)-count+linear,S(count/4)};
}

template<bool Inverse>
void column_pass(U* data,U q,const Roots& w) {
    for (U col=0; col<pitch; col+=8) {
        Tile tile;
        for (U r=0; r<height; ++r)
            std::copy_n(data+r*pitch+col,8,tile.data()+r*8);
        const Tile result = run<8,Inverse>(tile,q,w);
        for (U r=0; r<height; ++r)
            std::copy_n(result.data()+r*8,8,data+r*pitch+col);
    }
}

void dense_square() {
    std::fill_n(parity,size,1);
    for (U pos : index_of_change) parity[pos] = 0;
    for (U field=0; field<6; ++field) {
        const U q = lazy::primes[field];
        lazy::moduli[field] = q;
        const lazy::Shoup f(q);
        auto* data = transformed.get()+field*size;
        std::fill_n(data,size,f.product(U(common%q),1));
        for (int j=0; j<3; ++j)
            data[index_of_change[j]] = f.product(U((common+change[j])%q),1);

        // Only this field's table is touched on this pass.
        std::unique_ptr<uint2[]> table(new uint2[lazy::fields*lazy::length]);
        auto* w = table.get()+field*lazy::length;
        lazy::prepare<lazy::Shoup>(w,field);
        Roots roots;
        std::copy_n(w,roots.size(),roots.begin());
        column_pass<false>(data,q,roots);
        for (U block=0; block<height; ++block) {
            blockIdx = {block,field};
            const U physical = (block>>1)^((block&1) ? 511 : 0);
            U* row = data+physical*pitch;
            std::array<U,pitch> saved;
            std::copy_n(row,pitch,saved.begin());
            for (transform::stage=0; transform::stage<=transform::passes; ++transform::stage) {
                std::copy_n(saved.data(),pitch,row);
                for (threadIdx.x=0; threadIdx.x<256; ++threadIdx.x) {
                    transform::pass = 0;
                    gfn_strip::middle(transformed.get(),table.get());
                    assert(transform::pass == transform::passes);
                }
            }
        }
        column_pass<true>(data,q,roots);
        std::printf("Full transform field %u complete\n",field);
    }
}
"""


def transform_source():
    # Compose the same lane emulators that passed the independent local
    # polynomial checks. The two paths share the original Shoup primitives.
    rows = middle.program()
    cols = columns.program()
    return "\n".join([
        section(rows, "#include <array>", "using U = uint32_t;"),
        section(rows, "using std::min;", "inline U __umulhi("),
        section(rows, "struct { U x, y; }", "constexpr int width = 8192;"),
        section(cols, "using Tile =", "using Powers ="),
        section(cols, "constexpr U sentinel =", "constexpr U seed ="),
        section(cols, "Tile snapshots[2]", "template<int Width, int Stride>"),
        section(cols, "template<int Width, bool Inverse>\nTile run", "template<int Width, bool Inverse>\nTile direct"),
    ])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with TemporaryDirectory() as folder:
        path = Path(folder)
        (path/"full_transform.h").write_text(transform_source())
        (path/"closed_form.h").write_text(ORACLE)
        exe = path/"square"
        subprocess.run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                        "-I", str(ARCHIVE), "-I", str(HERE), "-I", folder,
                        "-DQUARTET_ODD=90999989", "-DDENSE_SQUARE",
                        "-x", "c++", "-", "-o", exe], input=host.program(), text=True, check=True)
        subprocess.run([exe], check=True, timeout=60)
