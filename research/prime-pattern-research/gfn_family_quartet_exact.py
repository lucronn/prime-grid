"""Compare the actual d=484 B and mirrored Q signed images on identical inputs."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_parity_chain import stage
from gfn_discovery_shift_slice import host_layout
from gfn_family_quartet import COMPILER, N, host_source, output_limit, plan, rounded
from gfn_family_quartet_staged import integrated, vector_compact
from gfn_five_sources import _replace


PRELUDE = """
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include "octet_host.hpp"
#include "mirror_host.hpp"

struct Differences {
    int words = 0, plus = 0, minus = 0;

    void add(int32_t b, int32_t mirror, int64_t q) {
        const int64_t delta = int64_t(mirror)-b;
        assert(delta%q==0 && std::abs(delta)<=q);
        ++words;
        plus += delta==q;
        minus += delta==-q;
    }

    void report(const char* name) const {
        std::cout << name << " words, exact, different, Q-B=+q, Q-B=-q "
                  << words << " " << words-plus-minus << " " << plus+minus
                  << " " << plus << " " << minus << std::endl;
    }
};
"""


def geometric(p):
    """Keep the generated geometric oracle, including its bad scale/root controls."""
    records = [(q, scale, target*pow(denominator, -1, q) % q, output_limit(q))
               for q, denominator, target, scale in p.fields]
    assert len(records) == 11 and p.d == 484 and N == 1 << 21
    _, marker, body = host_source(records).partition("int main() {")
    assert marker and body.rstrip().endswith("}")
    body = _replace(body, "    std::vector<Bank> bank(1);", """
    Differences all;
    std::vector<Bank> bank(1);
    std::vector<mirror_transform::Bank> second(1);""")
    body = _replace(body, "        replay(data.data(),w);", """
        auto candidate = original;
        assert(candidate==data);
        mirror_transform::detail::make_roots(second.data(),q);
        replay(data.data(),w);
        mirror_host::replay(candidate.data(),second.data());
        Differences field;""")
    body = _replace(body, "            const S out = S(data[i]);", """
            const S out = S(data[i]), mirror = S(candidate[i]);
            assert(std::abs(int64_t(mirror))<=int64_t(plan[3]));
            assert(W((int64_t(mirror)+q)%q)==expected);
            field.add(out,mirror,q);
            all.add(out,mirror,q);""")
    body = _replace(body, "        assert(bad_scale>0);", """
        assert(bad_scale>0);
        std::cout << "Field " << q << " ";
        field.report("geometric");""")
    return "void geometric() {\n    using namespace transform;\n"+body.rstrip()[:-1]+"""
    assert(all.words==fields*size);
    all.report("Full geometric");
}
"""


# The geometric perturbations differ by field, so they do not supply a known
# input parity vector. For the carry use the two-square oracle's common digits.
TYPES = """
#include "gfn_discovery_parity_oracle.h"
#include <gfn_discovery_direct_exit.cuh>
namespace {
namespace ref = parity_oracle;
using ref::I;
using ref::Wide;
using direct::S;
using direct::U;
using Image = std::vector<U>;
using Draws = std::vector<uint16_t>;
using Bits = std::vector<uint8_t>;
constexpr int length = ref::n, fields = direct_exit::fields, width = 32;
constexpr int plane = direct_exit::Layout<>::plane;
}
"""


CONNECTED = """
namespace {
template<bool Inverse>
void compare(const Image& b, const Image& mirror, const char* name) {
    Differences differences;
    for (int j=0; j<fields; ++j) {
        for (int i=0; i<length; ++i) {
            const int index = Inverse ? Grid::source(i)+j*plane : i+j*length;
            differences.add(S(b[index]),S(mirror[index]),ref::prime[j]);
        }
    }
    assert(differences.words==length*fields);
    differences.report(name);
}

template<int Step, int A>
void advance(Image& b, Image& mirror, Image& scratch, Bits& base_bits, Bits& mirror_bits) {
    std::cout << "Connected step and multiplier " << Step << " " << A << std::endl;
    tile(b,scratch);
    b.swap(scratch);
    tile(mirror,scratch);
    mirror.swap(scratch);
    square(b);
    square_mirror(mirror);
    verify<Step,true>(b,base_bits);
    verify<Step,true>(mirror,mirror_bits);
    compare<true>(b,mirror,"Inverse");

    Draws draws(length);
    fill(draws,uint32_t(20261221946ULL+Step));
    Bits next(length,2);
    for (bool second : {false,true}) {
        Image& image = second ? mirror : b;
        Bits& bits = second ? mirror_bits : base_bits;
        std::fill(next.begin(),next.end(),2);
        standalone<A>(image,draws,scratch,bits,next);
        image.swap(scratch);
        bits.swap(next);
        verify<Step,false>(image,bits);
    }
    compare<false>(b,mirror,"Carried");
    int changed = 0;
    for (int i=0; i<length; ++i) changed += base_bits[i]!=mirror_bits[i];
    std::cout << "Parity bits and changes " << length << " " << changed << std::endl;
    assert(changed==0);
}
} // namespace

int main() {
    geometric();
    Image b(fields*length), scratch(fields*length);
    Bits base_bits(length);
    populate(b,base_bits);
    Image mirror = b;
    Bits mirror_bits = base_bits;
    advance<1,1>(b,mirror,scratch,base_bits,mirror_bits);
    advance<2,3>(b,mirror,scratch,base_bits,mirror_bits);
}
"""


def connected(folder):
    # Keep the standalone physical carry and the two closed-form verifiers.
    # The shuffled cooperative replay is checked separately by the staged test.
    chain = (folder/"chain.hpp").read_text()
    chain = _replace(chain, '#include "octet_host.hpp"', "")
    chain = _replace(chain, '#include "cooperative_host.hpp"', TYPES)
    square = chain[chain.index("void square(Image&"):chain.index("template<int A=3>")]
    mirror = _replace(square, "void square(", "void square_mirror(")
    mirror = mirror.replace("transform::replay", "mirror_host::replay")
    mirror = mirror.replace("pair_transform::", "mirror_transform::")
    chain = _replace(chain, square, square+mirror)
    (folder/"chain.hpp").write_text(chain)
    tiled = (folder/"tiled.hpp").read_text()
    tile = tiled[tiled.index("void tile("):tiled.index("template<int A>\nvoid boundary(")]
    oracle = (rounded.ROOT/"gfn_discovery_parity_chain.cpp").read_text()
    checks = oracle[oracle.index("void populate("):oracle.index("void transfer_controls(")]
    return '#include "chain.hpp"\nnamespace {\n'+tile+checks+"}\n"+CONNECTED


def replay(folder, variant=vector_compact, *, require_identical=False):
    p = plan()
    baseline = integrated(p)
    candidate = variant(baseline)
    assert [name for name in baseline if baseline[name] != candidate[name]] == [rounded.LAYOUT]
    stage(folder, baseline)
    layout = host_layout(candidate[rounded.LAYOUT])
    (folder/"mirror.cuh").write_text(layout.replace("pair_transform", "mirror_transform"))
    host = (folder/"octet_host.hpp").read_text()
    host = _replace(host, rounded.LAYOUT, "mirror.cuh")
    host = _replace(host, "namespace transform {", "namespace mirror_host {")
    (folder/"mirror_host.hpp").write_text(host.replace("pair_transform", "mirror_transform"))

    source = folder/"exact.cpp"
    prelude = PRELUDE
    if require_identical:
        prelude = _replace(prelude, "assert(delta%q==0 && std::abs(delta)<=q);",
                           "assert(delta==0 && q>0);")
    source.write_text(prelude+geometric(p)+connected(folder))
    binary = folder/"exact"
    run([*COMPILER, "-I", folder, "-I", rounded.ROOT, source, "-o", binary],
        check=True, timeout=120)
    run([binary], check=True, timeout=240)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed-word checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
