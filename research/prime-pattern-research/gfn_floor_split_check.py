"""Replay the full weighted split ring against natural-order dense carries on the host."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
import gfn_floor_compact as compact
import gfn_ring_split as split


CHECK = r"""
    // Compare the dense compact path against the paired strict path before
    // the input is overwritten. Each coefficient can change its quotient
    // by one, which must cancel exactly in the next digit.
    const auto dense = [&](U i, Lift& x) {
        return dc::lift<false,A>(data.data(),nullptr,length,i,x);
    };
    const auto strict = [&](U i, oct_carry::Lift& x) {
        return oct_carry::lift<true,A>(data.data(),nullptr,length,i,x);
    };
    const auto difference = [](const Quotient& z, const oct_carry::Quotient& other) {
        const I q = oriented::primes[0];
        const I r = (I(1)<<32)%q;
        const I diff = ((I(z.z[0])-other.z[0])*r)%q;
        return diff>q/2 ? diff-q : diff<-q/2 ? diff+q : diff;
    };
    Lift x;
    auto prior = dense(length-2,x);
    auto slope = dense(length-1,x);
    auto previous = dc::quotient<false,A>(x,prior,length-1,draws.back());
    oct_carry::Lift y;
    auto strict_prior = strict(length-2,y);
    auto strict_slope = strict(length-1,y);
    auto strict_previous = oct_carry::quotient<true,A>(y,strict_prior,length-1,draws.back());
    const I wrap = difference(previous,strict_previous);
    I incoming = -wrap;
    int changed = 0;
    for (U i=0; i<length; ++i) {
        const auto next = dense(i,x);
        const auto strict_next = strict(i,y);
        const auto z = dc::quotient<false,A>(x,slope,i,draws[i]);
        const auto other = oct_carry::quotient<true,A>(y,strict_slope,i,draws[i]);
        const I delta = difference(z,other);
        assert(-1<=delta && delta<=1);
        changed += delta!=0;
        U strict_word[fields];
        oct_carry::emit_at<A>(y,other,strict_previous,strict_word,1,i,0);
        dc::emit<A>(x,z,previous,data.data(),nullptr,length,i);
        for (int j=0; j<fields; ++j) {
            const I q = oriented::primes[j], r = (I(1)<<32)%q;
            const I value = S(data[j*length+i]), reference = S(strict_word[j]);
            assert(((I(z.z[j])-other.z[j])*r-delta)%q==0);
            assert(((value-reference)*(r*r%q)+radix[j]*delta-incoming)%q==0);
        }
        if (!i) {
            U wrong[fields];
            dc::emit_at<A>(x,z,previous,wrong,1,1,0);
            for (int j=0; j<fields; ++j)
                assert((I(S(wrong[j]))-S(data[j*length]))%oriented::primes[j]!=0);
        }
        previous = z;
        slope = next;
        strict_previous = other;
        strict_slope = strict_next;
        incoming = delta;
    }
    assert(incoming==wrap && changed>0);
    std::cout << "Strict differences " << changed << ", wrap errors detected " << fields << "\n";
"""


def host_source(files, radix):
    # The host replay uses the same carry and ports as the generated device
    # code. Reconstruct the device text and require agreement before adapting
    # named barriers and virtual lanes for serial execution.
    kernel = files[compact.KERNEL]
    generated = split.split.kernel(kernel)
    generated = _replace(generated, "pair_transform::detail::column_phase",
                         "pair_transform::oct_detail::column_phase")
    assert generated == files[compact.SPLIT_HEADER]
    code = split.host_source(kernel).replace("detail::", "oct_detail::")
    code = _replace(code, "namespace col = pair_transform::detail;",
                    "namespace col = pair_transform::oct_detail;")
    code = _replace(code, "namespace dc = dither_carry;", "namespace dc = inner_carry;")
    code = _replace(code, "#include <gfn_dither_carry.cuh>",
                    '#include "gfn_inner_carry.cuh"\n#include "gfn_oct_carry.cuh"')
    code = _replace(code, "    const auto table = pair_transform::roots();", """
    using namespace pair_transform;
    std::vector<Bank> table(fields);
    for (int j=0; j<fields; ++j) oct_detail::make_roots(&table[j],primes[j]);""")
    start = code.index("    Lift x;", code.index("void separate("))
    end = code.index("    for (int j=0; j<fields; ++j)\n        columns<false>", start)
    values = compact.initializer(radix%q for q in compact.FIELDS)
    return code[:start]+f"    constexpr I radix[] = {values};\n"+CHECK+code[end:]


def check(point):
    files, _ = compact.generate(point)
    shift, d, _ = compact.CASES[point]
    radix = (d << shift)**4
    # Input scale 2^56 represents a signed 32-bit digit times 2^120 at
    # the ordinary R^-2 scale. Bound every possible unmultiplied convolution.
    assert compact.N*(1<<151)**2 < compact.GUARD*compact.Q
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, content in files.items():
            if name.endswith((".h", ".cuh")):
                (folder/name).write_text(content)
        print("Weighted split", point)
        binary = folder/"split"
        compiler = compact.weighted.floor.quartet.COMPILER
        run([*compiler, "-I", folder, "-I", split.replay.ROOT, "-x", "c++", "-", "-o", binary],
            input=host_source(files, radix), cwd=folder, text=True, check=True, timeout=30)
        run([binary], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable split arithmetic checks")
    for point in ("one", "four"):
        check(point)
