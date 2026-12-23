"""Stage B and a mirrored Q on the same archived 142-epoch trial."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_match_preflight import DECLARATIONS
from gfn_discovery_match_t4 import isolate, manifest
from gfn_discovery_mont_pair import FUNNEL
import gfn_discovery_shift_launch as sdk
from gfn_discovery_skipped_t4 import isolate as folded
from gfn_family_ordinal_link import UNIT, LINK, COLUMN, DISPATCH, ORIGINAL, TABLE
from gfn_family_packet_stream import DIGESTS, SOURCE
from gfn_family_quartet import compact, plan, rounded
from gfn_family_quartet_ptx import wide_compact, vector_compact
from gfn_family_quartet_staged import integrated, resident
from gfn_family_spacing_check import exponent, plan as reference
from gfn_family_spacing_launch import recorder
from gfn_five_sources import _replace


ENTRY = "gfn_family_column_link.cuh"
LAYOUT = "gfn_quartet_transform.cuh"
SEGMENT = "gfn_quartet_segment.cuh"
VARIANTS = {"vector": vector_compact, "wide": wide_compact, "plain": compact}


def sources(mode):
    data = {p.name: p.read_text() for p in SOURCE.iterdir() if p.suffix in {".cu", ".cuh", ".inc", ".h"}}
    assert manifest(data) == ORIGINAL
    assert all(sha256(data[k].encode()).hexdigest() == v for k, v in DIGESTS.items())
    trial = resident(VARIANTS[mode](integrated(plan())))
    assert trial["gfn_aligned_octet_dispatch.inc"] == data[TABLE]
    text = folded(isolate(trial[rounded.LAYOUT])).replace("folded_transform", "quartet_transform")
    for marker in ("template<int From, int To>\nPAIR_INLINE void reorder", "inline void square("):
        text = _replace(text, "#if defined(__CUDACC__) || defined(__CUDA__)\n"+marker,
                        "#if !defined(COLUMN_KERNELS)\n"+marker)
    data[LAYOUT] = text+"\n#undef QUARTET_WIDE_MAD\n"
    # Reuse the actual resident dispatch, slot one and the carry functions.
    dispatch = data[DISPATCH]
    extra = dispatch[dispatch.index("namespace resident {"):]
    extra = _replace(extra, "namespace resident {", "namespace quartet_resident {")
    extra = extra.replace("folded_transform::", "quartet_transform::")
    extra = _replace(extra, "using quartet_transform::Compact;",
                     "using quartet_transform::Compact;\nusing quartet_transform::Bank;")
    data[DISPATCH] += "\n"+extra.replace("// namespace folded_ring", "// namespace quartet_resident")
    data[ENTRY] += """
#include "gfn_quartet_transform.cuh"
namespace column_entry {
using QuartetKernel = void (*)(unsigned*, const quartet_transform::Bank*, const uint16_t*,
                               const uint8_t*, uint8_t*);
QuartetKernel q1();
QuartetKernel q3();
}
"""
    data[LINK] += """
namespace column_entry {
QuartetKernel q1() { return quartet_resident::pipeline<1>; }
QuartetKernel q3() { return quartet_resident::pipeline<3>; }
}
"""
    data[SEGMENT] = specialize(_replace(data["gfn_both_segment.cuh"], '#include "gfn_reuse_transform.cuh"',
                                        '#include "gfn_quartet_transform.cuh"'))
    data[UNIT] = paired(data[UNIT])
    assert all(data[k] == (SOURCE/k).read_text() for k in (COLUMN, TABLE, "gfn_both_segment.cuh",
               "gfn_reuse_transform.cuh", "gfn_discovery_direct_exit.cuh"))
    return data


def specialize(text):
    return (text.replace("both_segment", "quartet_segment")
            .replace("folded_transform::", "quartet_transform::")
            .replace("reuse_transform::detail::both", "quartet_transform::detail::middle")
            .replace("column_entry::s", "column_entry::q"))


def paired(text):
    text = _replace(text, '#include "gfn_skipped_segment.cuh"\n#include "gfn_negate_segment.cuh"',
                    '#include "gfn_quartet_segment.cuh"')
    first = text.index("constexpr char order")
    end = text.index("constexpr int threes", first)
    text = text[:first]+'constexpr char order[groups][3] = {"BQ","QB","QB","BQ","QB","BQ","BQ","QB"};\n'+text[end:]
    text = _replace(text, "Kernel one, Kernel three, std::vector<folded_transform::Bank>& control)",
                    "Kernel one, Kernel three)")
    first = text.index("    // K and the two signed variants")
    end = text.index("    for (int factor", first)
    text = text[:first]+"""    std::vector<T> control(fields);
    check(cudaMemcpy(control.data(),device,fields*sizeof(T),cudaMemcpyDeviceToHost));
    require(!std::memcmp(host.data(),control.data(),fields*sizeof(T)),"root bank mismatch");
"""+text[end:]
    text = _replace(text, "void compare(const folded_transform::Bank* k)",
                    "void compare(const folded_transform::Bank* k, const quartet_transform::Bank* q)")
    text = _replace(text, "slot<3", "slot<2")
    text = _replace(text, "sensor.sample(r,3)", "sensor.sample(r,2)")
    first = text.index("                case 'K':")
    end = text.index("                case 'B':", first)
    text = text[:first]+"""                case 'Q':
                    run(r,slot,quartet_segment::Buffers{state.image,work,q,state.draws,
                                                       state.bits,arms[1].next});
                    break;
"""+text[end:]
    first = text.index("    std::vector<folded_transform::Bank> control;")
    end = text.index("    Comparison comparison;", first)
    text = text[:first]+"""    auto* k = initialize('B',both_segment::resources,folded_transform::roots,
                         column_entry::s1(),column_entry::s3());
    auto* q = initialize('Q',quartet_segment::resources,quartet_transform::roots,
                         column_entry::q1(),column_entry::q3());
"""+text[end:]
    text = _replace(text, "comparison.compare(k);", "comparison.compare(k,q);")
    text = _replace(text, "    check(cudaFree(k));", "    check(cudaFree(q));\n    check(cudaFree(k));")
    return _replace(text, "PASS STAGED MIDDLE", "PASS QUARTET PAIR")


def write(folder, data):
    for name, source in data.items():
        (folder/name).write_text(source)


def preflight(folder):
    runtime = sdk.RUNTIME+sdk.WARP+sdk.EXTRA+sdk.SHUFFLE+sdk.HOST+DECLARATIONS+FUNNEL
    (folder/"cuda_runtime.h").write_text(runtime)
    (folder/"cooperative_groups.h").write_text(sdk.STUB)
    (folder/"sys").mkdir()
    (folder/"sys/random.h").write_text("#pragma once\n")
    flags = [sdk.CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib"]
    for unit in (UNIT, LINK):
        run([*flags, "-isystem", "/opt/homebrew/include", "-fsyntax-only", unit],
            cwd=folder, check=True, timeout=30)
    host = [*flags, "--cuda-host-only", "-c"]
    run([*host, LINK], cwd=folder, check=True, timeout=30)
    bits = exponent(reference().radix).digits(2)[1:]
    original = recorder((1584,))
    for label, trace in (("B", original), ("Q", specialize(original))):
        (folder/"trace.cu").write_text(trace)
        run([*host, "trace.cu"], cwd=folder, check=True, timeout=30)
        run(["/usr/bin/clang++", "trace.o", Path(LINK).stem+".o", "-o", "trace"],
            cwd=folder, check=True, timeout=30)
        print("Recording", label)
        run([folder/"trace"], cwd=folder, input=bits, text=True, check=True, timeout=30)


def validate(folder, mode):
    data = sources(mode)
    assert all((folder/name).read_text() == text for name, text in data.items())
    print(mode, "source manifest", manifest(data))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable link checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "verify"))
    parser.add_argument("folder", type=Path)
    parser.add_argument("modes", nargs="+", choices=VARIANTS)
    args = parser.parse_args()
    for mode in args.modes:
        target = args.folder/mode
        if args.action == "stage":
            data = sources(mode)
            with TemporaryDirectory() as tmp:
                write(Path(tmp), data)
                preflight(Path(tmp))
            target.mkdir(parents=True)
            write(target, data)
        validate(target, mode)
