"""Offline joint fourth-power port, staged dense replay and T4 timing sensitivities.

Use the single-threaded offline environment in gfn_discovery_prefix42.md.
No trial submission, candidate scan or pricing change. The dense oracle exercises
the transform. It does not run the cooperative carry or checkpoint on hardware.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_middle_reuse import variant
from gfn_discovery_mont_pair import FUNNEL
from gfn_discovery_parity_check import N
from gfn_discovery_rotated_carry import FIXED, RADICES, VARIABLE
import gfn_discovery_rotated_chain as chain
from gfn_discovery_rotated_joint import sources as rotated
from gfn_discovery_signed_inverse import layout as fused_inverse
import gfn_family_column as column
from gfn_family_column_repeat import typed_copy
from gfn_five_sources import _replace
from gfn_skip_layers import rounded


def signed_middle(header, shared):
    """Use B's signed pairs and fused inverse only on the two middle runs."""
    # The outer columns still use their own joins and the C-dependent wings.
    header = fused_inverse(header, exact=True, middle_only=True)
    first = header.index("struct Joined {")
    last = header.index("template<bool Subtract>", first)
    header = header[:first] + header[last:]
    start = shared.index("struct Joined {")
    stop = shared.index("template<bool Last>", start)
    helper = _replace(shared[start:stop], "void split(", "void signed_split(")
    split = header.index("PAIR_INLINE void split(")
    header = header[:split] + helper + header[split:]
    old = "    else split(a,b,w,q,nq,!direct && reverse,skip_forward);"
    header = _replace(header, old, """    else if constexpr (Base>=512)
        signed_split(a,b,w,q,nq,!direct && reverse,skip_forward);
""" + old)
    start = header.index("PAIR_INLINE ColumnWords reflected_inverse(")
    inverse = _replace(header[start:], "const S nq = w->first[0].quotient;", "const S nq = -q;")
    return header[:start] + inverse


def sources(radix, shared):
    """Produce a standalone sm_75 unit with the 142-epoch two-slot dispatch."""
    if radix is None:
        data = variant(column.sources(), "skipped_both")
    else:
        # k=c would make Jc+(C-J)k=C for c=1. All five planes need
        # k=J/(J-C)c, together with the local -Ch in the output carry.
        assert all(radix % q and pow(radix, N, q) != q-1 for q in VARIABLE)
        data = rotated("negate", radix)
        data[rounded.LAYOUT] = _replace(
            data[rounded.LAYOUT], "middle(U* data, const Bank* roots)",
            "middle(U* data, const Bank* __restrict__ roots)")
    header = signed_middle(data[rounded.LAYOUT], shared)
    header = typed_copy(column.transform_header(header))
    dispatch = column.staged_dispatch(data[column.HEADER])
    if radix is not None:
        # Keep full RootTwin pairs. Each block has two 320-lane preload
        # groups. The first array uses lanes 0..34 and twins use 64..301.
        header = _replace(header, "    RootTwin twins[238];", """    RootTwin twins[238];
    RootTwin wings_front[16], wings_back[8];""")
        header = _replace(header, "sizeof(Compact)==4368", "sizeof(Compact)==4752")
        dispatch = _replace(dispatch, "sizeof(Staged)==54240", "sizeof(Staged)==55008")
        header = _replace(header, "    } else if (lane>=64 && lane<64+238) {", """
    } else if (lane<51) {
        dst.wings_front[lane-35] = src.wings_front[lane-35];
    } else if (lane<59) {
        dst.wings_back[lane-51] = src.wings_back[lane-51];
    } else if (lane>=64 && lane<64+238) {""")
    data[rounded.LAYOUT] = header
    data[column.HEADER] = dispatch
    data[column.TABLE] = column.remap(data[column.TABLE])
    return data


def staged_columns(header):
    """Replay the two exterior passes with the actual staged root banks."""
    host = chain.columns("wings", header)
    host = _replace(host, "void scalar_run(S* row, S q, const Bank* w,",
                    "void scalar_run(S* row, S q, const Compact* w,")
    host = _replace(host, "void columns(U* data, const Bank* w)",
                    "void columns(U* data, const Compact* w)")
    host = _replace(host, "    columns<false>(data,w);", """
    Compact staged{};
    for (int lane=0; lane<320; ++lane) copy_vector(staged,*w,lane);
    assert(!std::memcmp(staged.first,w->first,sizeof(staged.first)));
    assert(!std::memcmp(staged.twins,w->twins,sizeof(staged.twins)));
    assert(!std::memcmp(staged.wings_front,w->wings_front,sizeof(staged.wings_front)));
    assert(!std::memcmp(staged.wings_back,w->wings_back,sizeof(staged.wings_back)));
    columns<false>(data,&staged);""")
    host = _replace(host, "    columns<true>(data,w);", "    columns<true>(data,&staged);")
    return "#include <cstring>\n" + host


def dense(folder, radix, data, *, field_cases=None, rotated_test=None):
    """Use actual staged banks on both exterior passes of the signed CPU oracle."""
    header = data[rounded.LAYOUT]
    for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(data[name])
    if field_cases is None:
        field_cases = chain.cases((radix,))
    (folder/"cases.hpp").write_text(field_cases)
    (folder/"replay.hpp").write_text(staged_columns(header))
    print("Radix, header SHA-256", radix, sha256(header.encode()).hexdigest(), flush=True)
    executable = folder/"dense"
    oracle = chain.source(split_loads=True)
    if rotated_test is not None:
        oracle = _replace(oracle, "S(q)<=last_variable", rotated_test)
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-x", "c++", "-", "-o", executable], input=oracle,
        text=True, check=True, timeout=30)
    run([executable], check=True, timeout=45)
    print("Dense signed coefficients checked, staged bytes, free", 11*N, 55008, 65536-55008)


def middle_histograms(body, ops, trial):
    """Count the sole field-uniform conditional branch using the printed PTX."""
    branches = re.findall(r"@(\%p\d+)\s+bra\s+(\S+);", body)
    assert ops["bar.sync"] == ops["bar.warp.sync"] == 2
    if not trial:
        assert not branches and not ops["bra"] and ops.total() == 1962
        return ops, ops
    assert ops["bra"] == 1 and max(VARIABLE) < min(FIXED)
    (predicate, target), = branches
    assert re.search(rf"setp\.gt\.s32\s+{predicate}, %r\d+, {max(VARIABLE)};", body)
    skipped = body.split(target+";", 1)[1].split(target+":", 1)[0]
    omitted = Counter(re.findall(r"^\s*(?:@!?%p\d+\s+)?([a-z][\w.]+)\b", skipped, re.M))
    assert omitted.total() == 199 and omitted <= ops
    return ops, ops-omitted


def ptx(folder, data, trial):
    """Compare both scalar paths and retain the dynamic S and T histograms."""
    source = data.copy()
    source["square.cu"] = "#include <cuda_runtime.h>\n" + FUNNEL + source["square.cu"]
    kernels = column.profiles(folder, source)
    assert len(kernels) == 7
    (body, ops), = [pair for name, pair in kernels.items() if "middle" in name]
    small, large = middle_histograms(body, ops, trial)
    pipelines = {}
    for scalar in (1, 3):
        (body, ops), = [pair for name, pair in kernels.items()
                        if f"pipelineILi{scalar}E" in name]
        assert body.count("barrier.sync 1, 512;") == 2
        assert body.count("barrier.sync 2, 512;") == 1
        assert ops["bar.sync"] == ops["ld.const.b32"] == 2
        assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
        pipelines[scalar] = ops
    if trial:
        assert pipelines[1] == pipelines[3]
    print("PTX middle S/T, staged 1/3", small.total(), large.total(),
          pipelines[1].total(), pipelines[3].total())
    print("Staged scalar 1-only / 3-only opcodes",
          dict(pipelines[1]-pipelines[3]), dict(pipelines[3]-pipelines[1]))
    return Counter({op: len(VARIABLE)*small[op] + len(FIXED)*large[op]
                    for op in small.keys() | large.keys()})


def stress(change):
    """Stress only mixed time. Assume no added exterior, plain or recovery time."""
    # Rounded nominal plan in gfn_family_fourth.md. No pricing credit.
    margin, mixed, late = 170.409, 73_757.684, 2_322.592628
    host_gain = 1 - 1.056895/1.650221  # gfn_fourth_partial.md, excluding preparation
    for saving in (0, host_gain):
        available = margin + late*saving
        print(f"Screen saving {saving:.6%}, mixed slowdown to tie {available/mixed:.6%}, "
              f"middle share to tie at proportional site cost {available/mixed/change:.6%}")

    # gfn_family_batch.md, isolated K GPU microseconds per synthetic job.
    # gfn_family_column_middle.md, connected GPU milliseconds over 9504 steps.
    # These clocks are from separate allocations. Subtracting K-B assumes
    # identical K middle times and attributes the entire change to the middle.
    isolated = (1112.999, 1106.260, 1106.109, 1105.456, 1105.602)
    connected = ((35844.505372, 35616.147949), (30586.480469, 30063.307617))
    print("Cross-run sensitivity only. No measured connected middle share.")
    for k, b in connected:
        for us in (min(isolated), max(isolated)):
            share = (us*9504/1000 - (k-b))/b
            required = (mixed*share*change - margin)/late
            print(f"K/B {k}/{b} ms, isolated K {us} us, implied B share {share:.6%}, "
                  f"screen cut to tie at proportional mixed-middle cost {required:.6%}")


def main():
    shared = variant(column.sources(), "shared_both")[rounded.LAYOUT]
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        base = ptx(folder, sources(None, shared), False)
        results = []
        for radix in (max(RADICES), min(RADICES)):
            data = sources(radix, shared)
            results.append(ptx(folder, data, True))
            dense(folder, radix, data)
        trial, low = results
        assert trial == low
    change = Fraction(trial.total()-base.total(), base.total())
    print("Middle PTX change across eleven equal fields", f"{float(change):.6%}")
    print("Eleven-field opcode additions", dict(sorted((trial-base).items())))
    print("Eleven-field opcode removals", dict(sorted((base-trial).items())))
    stress(float(change))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and compiler checks")
    main()
