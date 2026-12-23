"""Move the rounding bias into a terminal dot. Reuse the traced B layouts."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
import re

from gfn_discovery_middle_reuse import CASES, IMAGES, variant as original
from gfn_discovery_parity_kernel import rounded
from gfn_discovery_terminal_native import stage_cases
from gfn_five_sources import _replace
from gfn_half_fold_check import K, LIMIT, R, folded_bound

BASE = "shared_both"
MODES = (BASE, "chain", "independent", "explicit_fold", "offset_fold")
BUILDS = {
    **{(case, BASE): IMAGES[case, BASE] for case in CASES},
    ("484", "chain"): "b708ca61d64b2de01fc402083900b8b2344192d174a0702d307e0bd69d1ee54c",
    ("484", "independent"): "a140c5384a86329cb0c0029a203fa3bd504ca6ec8f64fd097e17737da3304d56",
    ("484", "explicit_fold"): "2aafaf59d0439f469d6b01a287ad5c82012f0a38e134e044671e1c76b886f4d0",
    ("484", "offset_fold"): "6bd1c8a7980aa14c494cf64f04f359fbaf4cd2b16567a8c0a9d0041b2150458d",
    ("538", "chain"): "7456846b045109a7d4d0521e4c83baca443f2a864d2159d9d95331fc7c134c96",
    ("538", "independent"): "5330b31f1b79c26f671a6b4a58aea016a82dbd8f78c7bdc21566a79e80e22a27",
}

FINISH = """PAIR_INLINE S dot_finish(oriented::I value, S q) {
    const S correction = S(U(value)*(2u-U(q)));
    const S high = S((value+oriented::I(correction)*(-q))>>32);
#if defined(__CUDA_ARCH__)
    S word;
    asm("mov.b32 %0, %1;" : "=r"(word) : "r"(high));
    return word;
#else
    return high;
#endif
}

"""

OFFSET = """PAIR_INLINE S offset_center(S shifted, S q) {
    constexpr S bias = 1<<29;
    const S quotient = (shifted>>30) + bias;
    return S(U(shifted)-U(quotient)*U(q));
}

"""


def region(header):
    begin = header.index("template<bool Negative>\nPAIR_INLINE void dot8(")
    end = header.index("PAIR_INLINE int column_lane(", begin)
    return header[begin:end]


def transform(part, mode):
    assert mode in MODES[1:]
    if mode != "chain":
        part = _replace(part, """    #pragma unroll
    for (int i=0; i<8; ++i) other[i] = positive[i];
""", "")
        initial = "(Negative ? I(1)<<61 : 0) + " if mode == "offset_fold" else ""
        for i in range(8):
            part = _replace(part, f"(Negative ? raw[{i}] : 0) + ", initial)
    if mode == "independent":
        part = _replace(part, "const I sum = other[i];", "const I sum = positive[i]+other[i];")
        part = _replace(part, "2*positive[i]-sum", "positive[i]-other[i]")
    if mode in ("chain", "independent"):
        assert part.count("oriented::finish(") == 2
        return FINISH + part.replace("oriented::finish(", "dot_finish(")

    helper = OFFSET if mode == "offset_fold" else ""
    fold = "offset_center(dot_finish(other[i],q),q)" if helper else "half_fold(dot_finish(other[i],q),-q)"
    part = part[:part.index("        const I sum =")]
    return FINISH + helper + part + f"""        const S left = dot_finish(positive[i],q);
        const S right = {fold};
        x[i] = fold(left+right,-q);
        x[i+8] = floor_times(left-right,inverse,q);
    }}
}}
"""


def variant(base, mode):
    data = original(base, BASE)
    if mode != BASE:
        header = data[rounded.LAYOUT]
        part = region(header)
        data[rounded.LAYOUT] = _replace(header, part, transform(part, mode))
    return data


def host(root):
    """Extract the exact terminal bodies into a common bank namespace."""
    from gfn_discovery_parity_kernel import sources
    from gfn_discovery_parity_grid import PRIMES
    from gfn_discovery_terminal_bridge import ranges

    ranges()
    peaks = [0]*5
    for q in PRIMES:
        h = q//2
        z = (LIMIT*q+h*h)//R
        dot = h*(h+7*z)
        assert q % (1 << 19) == 1 and q*(2-q) % R == 1 and (q-1)*(K//2) % R == 0
        raw = (dot+LIMIT*q)//R
        join = raw+folded_bound(raw, q)
        caps = [2*dot+LIMIT*q, dot+(1 << 61)+LIMIT*q, raw, raw+K//2, join]
        assert max(caps[:2]) < 1 << 63 and max(caps[2:]) < LIMIT
        peaks = list(map(max, peaks, caps))
    print("Joined and biased wide, raw, shifted, separate joined caps", peaks)
    data = original(sources(), BASE)
    root.mkdir(parents=True, exist_ok=True)
    for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (root/name).write_text(data[name])
    part = region(data[rounded.LAYOUT])
    sections = []
    for mode in MODES[1:]:
        source = transform(part, mode).replace("PAIR_INLINE ", "inline ")
        sections.append("namespace " + mode + " {\nusing namespace pair_transform;\n"
                        "using namespace pair_transform::detail;\n" + source + "}\n")
    (root/"dot_arms.hpp").write_text("".join(sections))
    (root/"fields.txt").write_text("".join(f"{q}\n" for q in PRIMES))


def audit(root):
    from gfn_discovery_parity_native import inspect
    from gfn_discovery_parity_work import trial_costs, slice_work, percent
    from gfn_discovery_torus_native import verify_digest
    from gfn_family_gauge_sass import SYMBOL, summarize
    from gfn_skip_counts import opcode

    with redirect_stdout(None):
        stage_cases(root, False, MODES, variant)
    expected = {root/f"{case}_{mode}"/"parity"/"square.cubin" for case, mode in BUILDS}
    found = set(root.glob("*/parity/square.cubin"))
    if found != expected:
        raise ValueError(f"Incorrect build set, missing {expected-found}, extra {found-expected}")
    middle_hashes = {BASE: "1228fda584c2faa538ebe43cae818e9e212ee3dba8caf509f985a45f7916cb21"}
    for case in CASES:
        reference = None
        for mode in MODES:
            if (case, mode) not in BUILDS:
                continue
            folder = root/f"{case}_{mode}"/"parity"
            ident = BUILDS[case, mode]
            with redirect_stdout(None):
                code, timing = inspect(folder, expected_digest=verify_digest(folder, ident))
                costs, _ = trial_costs(folder, code, timing)
            row = summarize(folder, BASE)
            if middle_hashes.setdefault(mode, row["hash"]) != row["hash"]:
                raise ValueError(f"Different middle image for {case} {mode}")
            assert len(row["exterior"]) == 7 and row["registers"] == 80
            assert row["widths"] == {4: 4, 8: 5, 16: 24}
            assert (row["root_sectors"], row["root_bytes"]) == (42, 440)
            totals = tuple(row[key] for key in ("visits", "spacing", "waits"))
            assert costs["middle"] == totals
            path = code[SYMBOL][:row["visits"]]
            ops = Counter(map(opcode, path))
            fused = sum(bool(re.search(r"IMAD\.HI .*?, R\d+$", line.replace(".reuse", ""))) for line in path)
            print(case, mode, "middle", totals, "regs, sectors, bytes", row["registers"],
                  row["root_sectors"], row["root_bytes"], "high, register-addend, wide, extended",
                  ops["IMAD.HI"], fused, ops["IMAD.WIDE"], ops["IADD3.X"], "canonical", ident)
            if mode == BASE:
                assert totals == (1286, 2746, 55) and row["root_sectors"] == 42
                reference, exterior = costs, row["exterior"]
                continue
            assert reference is not None and row["exterior"] == exterior
            for steps in (1537, 1584):
                for method in ("sum", "peak"):
                    old = slice_work(reference, steps, method)
                    new = slice_work(costs, steps, method)
                    print(case, mode, steps, method, percent(old, new))
    print("Matching middle images across all compiled plans", middle_hashes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("host", "stage", "audit"))
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    if args.action == "host":
        host(args.root)
    elif args.action == "stage":
        stage_cases(args.root, True, MODES, variant)
    else:
        audit(args.root)
