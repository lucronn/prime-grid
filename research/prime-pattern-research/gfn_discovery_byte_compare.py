"""Match staged scalar, six-product and four-product columns on one B middle."""

from argparse import ArgumentParser
from pathlib import Path

import gfn_discovery_byte_resident as byte
from gfn_discovery_match_t4 import manifest
from gfn_family_column_middle import LINK, UNIT, sources as scalar_sources
from gfn_five_sources import _replace


ENTRY = "gfn_family_column_link.cuh"
COMMON = "gfn_discovery_skipped_common.cuh"
ORDERS = ("SFM", "MFS", "SMF", "FMS", "MFS", "SFM", "FSM", "MSF")
SUCCESS = "PASS BYTE COMPARISON"

# Each snapshot saved for the first arm is independently lifted on the host.
# Only live words may differ by ±q. A restored word must be the unique
# centered representative produced by boundary::restore, even in slot zero.
COMPARE = """
__global__ void compare_residues(const U* left, const U* right,
                                 const uint8_t* a, const uint8_t* b, bool cold, U* alarm) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    const auto x = boundary::word(left[i]);
    const auto y = boundary::word(right[i]);
    const auto q = publication::active.fields[i/length];
    const auto d = x-y;
    const bool in_range = x > -q && x < q && y > -q && y < q;
    const bool same = cold ? x == y && x >= -(q/2) && x <= q/2
                           : d == 0 || d == q || d == -q;
    const bool valid = i >= length || (a[i] == b[i] && a[i] <= 1);
    if (!in_range || !same || !valid) atomicOr(alarm,1u);
}

"""


def compare_snapshots(common):
    common = _replace(common, "struct Snapshot {", COMPARE + "struct Snapshot {")
    start = common.index("    bool identical(")
    stop = common.index("    ~Snapshot()", start)
    return common[:start] + """    bool matches(const U* input, const uint8_t* parity, bool cold) const {
        static_assert(words%256 == 0);
        check(cudaMemset(alarm,0,sizeof(U)));
        compare_residues<<<words/256,256>>>(image,input,bits,parity,cold,alarm);
        check(cudaGetLastError());
        U mismatch = ~0u;
        check(cudaMemcpy(&mismatch,alarm,sizeof(U),cudaMemcpyDeviceToHost));
        return mismatch==0;
    }

""" + common[stop:]


def full_reference(body):
    """Keep the independent bit walk and check every restart against it."""
    body = _replace(body, """struct Reference {
    static constexpr int blocks = 2;
    static_assert(warm+blocks*mixed==3196);
    U* image[blocks+1] = {};""", """constexpr int endpoint(int block) { return warm+block*mixed; }
static_assert(intervals==4 && groups==2*intervals);
static_assert(endpoint(0)==28 && endpoint(1)==1612 && endpoint(2)==3196 &&
              endpoint(3)==4780 && endpoint(intervals)==6364);

struct Reference {
    U* image[intervals+1] = {};""")
    assert "static_assert(sizeof(exponent_bits)==2+warm+intervals*mixed);" in body
    body = _replace(body, "i<=blocks", "i<=intervals")
    count = "            const int count = i ? mixed : warm;"
    body = _replace(body, count, count + """
            require(offset+count-1==endpoint(i),"ordinary reference step mismatch");""")
    body = _replace(body, "const int offset = warm+1+block*mixed;", "const int offset = endpoint(block)+1;")
    body = _replace(body, "const int step = warm+(1+i/2)*mixed;", "const int step = endpoint(1+i/2);")
    start = body.index("            if (step<=Reference::blocks)")
    stop = body.index("\n        }", start)
    return body[:start] + r"""            const U* expected = reference.image[step];
            ordinary_check::compare_image(live[r].image,live[r].bits,expected);
            ordinary_check::compare_image(cold[r].image,cold[r].bits,expected);
            std::printf("VERIFIED %d %d LIVE+COLD %d %d\n",r,endpoint(step),words,length);""" + body[stop:]


def add_four(data, four):
    """The shared panel is identical. Duplicate only the two differing functions."""
    assert data.keys() == four.keys()
    assert {key for key in data if data[key] != four[key]} == {byte.FAN}
    start = "template<bool Inverse>\nFAN_INLINE Frame evaluate("
    alternate = four[byte.FAN]
    begin = alternate.index(start)
    function = alternate[begin:alternate.index("\n}", begin)+2]
    assert function.count("product<") == 4
    data[byte.FAN] = _replace(data[byte.FAN], start,
                              _replace(function, " evaluate(", " evaluate_four(") + "\n\n" + start)
    outer = data[byte.HEADER]
    begin = outer.index("template<bool Inverse>\n__device__ __forceinline__ void outer(")
    function = outer[begin:outer.index("\n}", begin)+2]
    other = _replace(function, "void outer(", "void outer_four(")
    other = _replace(other, "evaluate<Inverse>", "evaluate_four<Inverse>")
    data[byte.HEADER] = _replace(outer, function, function + "\n\n" + other)


def link(data, scalar):
    """Use one physical dispatch image and six different staged launch handles."""
    boundary = f'#include "{byte.HEADER}"\n'
    control, resident = data[byte.DISPATCH].split(boundary)
    assert scalar[byte.DISPATCH].startswith(control)
    dispatch = scalar[byte.DISPATCH] + "\n" + boundary
    for arm in ("m", "f"):
        label = "resident_" + arm
        body = _replace(resident, "namespace resident {", "namespace " + label + " {")
        body = body.replace("staged[", f"staged_{arm}[")
        assert body.count(f"staged_{arm}[") == 6
        if arm == "f":
            assert body.count("fan::outer<") == 2
            body = body.replace("fan::outer<", "fan::outer_four<")
        dispatch += body + "\n"
        for factor in (1, 3):
            handle = f"Kernel {arm}{factor}()"
            data[ENTRY] += f"\nnamespace column_entry {{ {handle}; }}\n"
            data[LINK] += (f"\nnamespace column_entry {{ {handle} {{ return "
                           f"{label}::pipeline<{factor}>; }} }}\n")
    assert dispatch.count('#include "gfn_family_column.inc"') == 1
    data[byte.DISPATCH] = dispatch


def segment(body, arm):
    """Select the same resident in both the occupancy checks and the launches."""
    assert arm in ("m", "f")
    for factor in (1, 3):
        handle = f"column_entry::s{factor}()"
        assert body.count(handle) == 2
        body = body.replace(handle, f"column_entry::{arm}{factor}()")
    assert body.count("reuse_transform::detail::both") == 2
    return body.replace("both_segment", f"byte_{arm}_segment")


def trial(body):
    # Relabel the existing balanced six permutations after the two warm-ups.
    start = body.index("constexpr char order")
    stop = body.index("constexpr int threes", start)
    order = body[start:stop].translate(str.maketrans("KNB", "SMF"))
    assert ",".join(f'"{s}"' for s in ORDERS) in order
    body = body[:start] + order + body[stop:]
    for old, new in zip("KNB", "SMF", strict=True):
        assert body.count(f"'{old}'") == 2
        body = body.replace(f"'{old}'", f"'{new}'")
    body = _replace(body, '#include "gfn_skipped_segment.cuh"\n#include "gfn_negate_segment.cuh"',
                    '#include "gfn_skipped_pair_transform.cuh"\n'
                    '#include "gfn_byte_m_segment.cuh"\n#include "gfn_byte_f_segment.cuh"')
    for old, new in (("both", "byte_f"), ("negate", "byte_m"), ("folded", "both")):
        assert body.count(old + "_segment::") == 2
        body = body.replace(old + "_segment::", new + "_segment::")
    # Measure ordinary setup for S. Fill the vacant control bytes before
    # comparing M/F. Use the same verified packed device address in all runs.
    begin = body.index("    auto* k = initialize(")
    end = body.index("    check(cudaFree(m));", begin)
    setup = """    auto* k = initialize('S',both_segment::resources,folded_transform::roots,
                         column_entry::s1(),column_entry::s3(),control);
    for (int i=0; i<fields; ++i) fan::pack(control[i],i);
    auto* m = initialize('M',byte_m_segment::resources,fan::roots,
                         column_entry::m1(),column_entry::m3(),control);
    auto* e = initialize('F',byte_f_segment::resources,fan::roots,
                         column_entry::f1(),column_entry::f3(),control);
    std::swap(k,m);
    std::vector<folded_transform::Bank> copy(fields);
    publication::download(copy,k);
    require(!std::memcmp(copy.data(),control.data(),fields*sizeof(copy[0])),"packed bank mismatch");
"""
    body = body[:begin] + setup + body[end:]
    body = _replace(body, "live[r].identical(state.image,state.bits)",
                    "live[r].matches(state.image,state.bits,false)")
    body = _replace(body, "cold[r].identical(state.cold,state.coldBits)",
                    "cold[r].matches(state.cold,state.coldBits,true)")
    body = full_reference(body)
    assert body.count("publication::generate(state.table)") == 1
    assert body.count("Buffers{state.image,work,k,state.draws,") == 3
    assert body.count("column_lift::record(") == 3 and "comparison.verify(reference);" in body
    return _replace(body, "PASS STAGED FAN", SUCCESS)


def sources():
    data = byte.sources()
    add_four(data, byte.sources(four=True))
    link(data, scalar_sources())
    for arm in ("m", "f"):
        data[f"gfn_byte_{arm}_segment.cuh"] = segment(data["gfn_both_segment.cuh"], arm)
    del data["gfn_skipped_segment.cuh"], data["gfn_negate_segment.cuh"]
    data[COMMON] = compare_snapshots(data[COMMON])
    data[UNIT] = trial(data[UNIT])
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable comparison checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=Path)
    args = parser.parse_args()
    payload = sources()
    print("S scalar, M six, F four", ORDERS, manifest(payload))
    if args.stage:
        args.stage.mkdir(parents=True)
        for name, text in payload.items():
            (args.stage/name).write_text(text)
