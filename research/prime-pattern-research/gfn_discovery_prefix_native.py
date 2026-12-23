"""Rebuild and inspect native sm_75 boundary kernels with preweighted carry rows."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from itertools import combinations, pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_discovery_parity_native as native


CASES = ("484", "538")
MODES = ("skipped", "fence", "early", "signed", "move", "mad", "exchange", "project")


def signed_product(data, mode):
    from gfn_discovery_parity_kernel import kernel
    from gfn_five_sources import _replace

    original = "const W value = paired<2>(correction,row,cross)+W(I(x.terms[i-5])*row.weight[2]);"
    device = """S term = x.terms[i-5];
        asm("mov.b32 %0, %0;" : "+r"(term));
        const W value = paired<2>(correction,row,cross)+W(I(term)*row.weight[2]);"""
    if mode == "mad":
        device = """const W acc = paired<2>(correction,row,cross);
        W value;
        asm("mad.wide.s32 %0, %1, %2, %3;" : "=l"(value)
            : "r"(x.terms[i-5]), "r"(row.weight[2]), "l"(acc));"""
    part = "#if defined(__CUDA_ARCH__)\n        "+device+"\n#else\n        "+original+"\n#endif"
    carry = data[kernel.CARRY]
    start = carry.index("template<int A, bool Upper=false>")
    end = carry.index("} // namespace direct", start)
    emit = _replace(carry[start:end], "uint8_t emit(", "uint8_t emit_internal(")
    data[kernel.CARRY] = carry[:end]+_replace(emit, original, part)+carry[end:]
    assert data[kernel.RING].count("direct::emit<") == 2
    data[kernel.RING] = data[kernel.RING].replace("direct::emit<", "direct::emit_internal<")


def specialize(data, mode):
    from gfn_discovery_parity_kernel import kernel
    from gfn_five_sources import _replace

    ring = data[kernel.RING]
    if mode in ("exchange", "project"):
        marker = "    const int flip = " if mode == "exchange" else "    auto y = direct::project"
        split = ring.index(marker, ring.index("RING_STEP void advance"))
        end = ring.index("    // All sixteen", split)
        arm = ring[split:end].strip("\n").replace("\n", "\n    ")
        ring = ring[:split]+ring[end:]
        ring = _replace(ring, "    if (first >= rows/2) {",
                        '    if (first >= rows/2) {\n        asm volatile("" ::: "memory");\n    '+arm)
        ring = _replace(ring, "    } else {\n        next[index]", "    } else {\n    "+arm+"\n        next[index]")
        advance = "            advance<A>(work,draws,a.carry,first,t,edge_slope,parity,next);"
    else:
        ring = _replace(ring, "template<int A>\nRING_STEP void advance",
                        "template<int A, bool Upper>\nRING_STEP void advance")
        ring = _replace(ring, "if (first >= rows/2)", "if constexpr (Upper)")
        advance = """            if (id>=24) {
                asm volatile("" ::: "memory");
                advance<A,true>(work,draws,a.carry,first,t,edge_slope,parity,next);
            } else {
                advance<A,false>(work,draws,a.carry,first,t,edge_slope,parity,next);
            }"""
    data[kernel.RING] = ring
    header = data[kernel.dispatch.HEADER]
    start = header.index("            const int t = carry_tile(word);")
    end = header.index("\n        }\n    }", start)
    decode = """            const int t = S(word)>>24;
            if (t<=0) {
                if (t<0) continue;
                initialize<A>(work,draws,a.carry,first,edge_slope,parity);
            }""" if mode != "early" else """            const int t = carry_tile(word);
            if (t>=tiles) continue;
            if (!t) initialize<A>(work,draws,a.carry,first,edge_slope,parity);"""
    data[kernel.dispatch.HEADER] = header[:start]+"""            Storage& a = storage[1];
            const int first = first_row(id);
"""+decode+"\n"+advance+header[end:]


def weighted_data(p, mode):
    from gfn_discovery_prefix_weight import payload

    changed = payload(p, "fence")
    if mode in ("early", "signed", "exchange", "project"):
        specialize(changed, mode)
    if mode in ("move", "mad"):
        signed_product(changed, mode)
    return changed


def replay(mode):
    from gfn_discovery_prefix_weight import compile_staged, plan, stage_chain
    from gfn_five_sources import _replace

    assert mode in ("signed", "project")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        stage_chain(folder, weighted_data(plan(), mode), small=False)
        if mode == "signed":
            host = folder/"cooperative_host.hpp"
            args = "(data.data(),draws.data(),state,g*warps,t,edges[lane],bits.data(),next.data());"
            original = "advance<A>"+args
            split = f"if (g>=16) advance<A,true>{args}\n            else advance<A,false>{args}"
            host.write_text(_replace(host.read_text(), original, split))
        compile_staged(folder)


def stage(root, write, modes):
    from gfn_discovery_prefix_weight import kernel, plan, second, sources, variant
    from gfn_discovery_terminal_native import stage_cases

    inputs = {}
    for p in (plan(), second()):
        headers = sources(p)
        inputs[headers[kernel.PLAN]] = (p, headers)

    def generate(base, mode):
        p, headers = inputs[base[kernel.PLAN]]
        assert all(base[name] == source for name, source in headers.items() if name != "square.cu")
        if mode == "skipped":
            return variant(base, mode)
        changed = weighted_data(p, mode)
        changed.pop("square.cu")
        return {**base, **changed}

    stage_cases(root, write, modes, generate)


IMAGES = {
    "484_early": "3de483a49b14093567fba08ea360b70d3d40554bd5690e5d0dec2310e2a3fe7b",
    "484_exchange": "ed89756703b57b15b6f1ed12e273c5fb7d20d18a77754c9b41fe5e912e94a2e2",
    "484_fence": "60295e30474b5718f0a4a088b9d2fa47f2a2c1559ed3b39cdef4b504c5506940",
    "484_mad": "7724391dc4a9ab7759afc6136f45696b209d34c95e1f6edc34cec03874c44cca",
    "484_move": "b607a099afde4e635484f08bc3439818356333c40dcabbbcc856f4f738c73727",
    "484_project": "bc4145e2f41a9db05319a043d2b51f2a80fd6f00e13ae7bddd9e8a8c5a345490",
    "484_signed": "2e28783c4d707e8bc0c1dfcb35d9e90bfbd2eeb1c579567684fa2637259d9ac3",
    "538_early": "5abc2f5f8068ca6118c2d67f30740f9053792c7a0d67c1938181a54d8562f26c",
    "538_exchange": "3ce6a135622fcf1de37891480f54032d5156d1e8fac58cde4bf7556e82430682",
    "538_fence": "dbab0d48689c99b56fd34604680ecb22cc9de52cafd66897b9e798f9c2328873",
    "538_mad": "ea049a0dc52cb01092fac907cff3bdf0d13579ebe190d16f0f2fe7619772a20b",
    "538_move": "0b582f7442f2fdea163c113c510a8ae0fe0670bfc690ce2ab041023d23fa9d0a",
    "538_project": "da3f0752e81ce833b4f26f41fae81d3507ced5607c43f8e2f54894a784dcf2d0",
    "538_signed": "8a3602771989f7001d745db151bd474e1c4940fab20e572d4a75c6ad467d19cc",
}


def weighted_paths(code, mode):
    """Follow the converged sm_75 paths. The odd seed lanes issue the projection."""
    from gfn_discovery_direct_paths import opcode, target, visit

    signed = mode in ("signed", "exchange", "project")
    regular, idle, skip = (86, 89, 94) if signed else (88, 83, 93)
    arm = {"fence": 580, "early": 349, "signed": 350, "move": 574, "mad": 574,
           "exchange": 468, "project": 483}[mode]
    jumps = {i: target(s) for i, s in enumerate(code) if i >= 74
             and s.startswith("@") and opcode(s) == "BRA"}
    column, end = jumps[81], jumps[idle]
    assert sorted(jumps) == sorted([81, idle, regular, skip, skip+133, arm, column+8, column+10])
    assert jumps[skip] == jumps[skip+133] and code[jumps[skip]] == "BSYNC B2"
    assert code[jumps[regular]] == "BSYNC B1" and code[end] == "BSYNC B0"
    assert code[77] == "ISETP.GE.AND P0, PT, R0, 0x200, PT"
    assert code[81].startswith("@!P0 BRA") and code[idle].startswith("@!P0 BRA")
    assert code[regular].startswith("@P0 BRA") and code[skip].startswith("@P0 BRA")
    assert code[arm].startswith("@P0 BRA") and arm < jumps[arm] < column
    block = code[74].split()[1].rstrip(",")
    assert code[74] == f"S2R {block}, SR_CTAID.X"
    word = code[80].split()[1].rstrip(",")
    assert code[80] == f"LDC {word}, c[0x3][{word}]"
    if signed:
        assert code[82] == f"ISETP.GT.AND P0, PT, {word}, 0xffffff, PT"
        assert code[87] == f"ISETP.GE.AND P0, PT, {word}, RZ, PT"
        assert code[88] == "@!P0 BREAK B1" and code[85].startswith("SHF.R.S32.HI")
    else:
        assert code[82] == f"ISETP.GE.AND P0, PT, {word}, RZ, PT"
        assert code[84].startswith("SHF.R.U32.HI") and code[87].startswith("ISETP.NE.AND")
    if mode in ("early", "signed"):
        assert code[arm-10] == f"ISETP.GT.AND P0, PT, {block}, 0x17, PT"
    else:
        lead, = [s for s in code[334:arm] if f", {block}, 0xffffff80, 0x4" in s]
        first = lead.split()[1].rstrip(",")
        assert lead.startswith("LEA ")
        assert f"ISETP.GT.AND P0, PT, {first}, 0xff, PT" in code[334:arm]
    action = code[column].split()[1].rstrip(",")
    assert code[column] == f"LOP3.LUT {action}, {word}, 0x3, RZ, 0xc0, !PT"
    assert f"ISETP.NE.AND P0, PT, {action}, 0x1, PT" in code[column:column+8]
    assert code[column+9] == f"ISETP.NE.AND P0, PT, {action}, 0x2, PT"
    assert jumps[column+10] == end and code[column+8].startswith("@!P0 BRA")
    assert code[9] == "@!P0 BRA 0x4a0" and code[end+3] == "@P0 EXIT"
    assert code[end+8] == "@!P0 BRA.U 0x80" and "0x8e" in code[end+2]
    branches = {"I": [81], "F": [81, column+8], "idleI": [81, column+10], "idleC": [idle]}
    for label, chosen in (("C", [regular]), ("seed", []), ("skip", [skip])):
        branches[label] = chosen
        branches[label+"U"] = chosen+[arm]
    result = {key: visit(code, 74, end+1, chosen) for key, chosen in branches.items()}
    result["entry"] = list(range(8))+142*([8, 9]+list(range(end+1, end+4)))
    result["entry"] += 141*list(range(end+4, end+9))
    return result


def prices(code, timing, mode):
    from gfn_discovery_direct_paths import opcode, roles, target

    assert not any(opcode(line).startswith(("LDL", "STL")) for line in code)
    if mode == "skipped":
        paths = roles(code, False)
        for key in ("C", "seed", "skip"):
            paths[key+"U"] = paths[key]
    else:
        paths = weighted_paths(code, mode)
    for key in ("I", "F"):
        ops = [opcode(code[i]) for i in paths[key]]
        assert ops.count("SHFL.BFLY") == 8 and ops.count("BAR.SYNC") == 1
        assert "BAR.SYNC 0x1, 0x200" in (code[i] for i in paths[key])
        assert (ops.index("SHFL.BFLY") < ops.index("BAR.SYNC")) == (key == "F")
        assert ops.count("STG.E.SYS") == 16
        widths = {"LDG.E.SYS": 4, "LDG.E.64.SYS": 8, "LDG.E.128.SYS": 16}
        reads = sum(widths[op] for op in ops if op.startswith("LDG."))
        assert reads == (316 if key == "F" and mode != "skipped" else 328)
    for key in ("C", "seed", "skip"):
        for suffix in ("", "U"):
            ops = Counter(opcode(code[i]) for i in paths[key+suffix])
            passes = 1+int(key == "seed")
            assert ops["SHFL.IDX"] == (7 if key == "seed" else 1)
            assert ops["BAR.SYNC"] == int(key != "C") and ops["BRA.CONV"] == 1+int(key != "C")
            if key != "C":
                barrier = next(i for i in paths[key+suffix] if opcode(code[i]) == "BAR.SYNC")
                assert code[barrier] == "BAR.SYNC 0x2, 0x200"
                assert opcode(code[barrier-4]) == "BRA.CONV" and target(code[barrier-4]) == barrier
            # The converged warp takes the branch around the explicit sync helper.
            sync = max(i for i in paths[key+suffix] if opcode(code[i]) == "BRA.CONV")
            stop = target(code[sync])
            assert stop in (sync+3, sync+4) and opcode(code[stop-1]) == "CALL.REL.NOINC"
            helper = target(code[stop-1])
            mask, = [op.split()[1] for op in code[helper:helper+2] if op.startswith("WARPSYNC ")]
            if stop == sync+3:
                assert mask == "0xffffffff"
            else:
                assert code[sync+1] in (f"MOV {mask}, 0xffffffff",
                                        f"IMAD.MOV.U32 {mask}, RZ, RZ, -0x1")
            assert opcode(code[helper+2]) == "RET.REL.NODEC"
            assert ops["STG.E.SYS"] == 11 and ops["STG.E.U8.SYS"] == 1
            assert ops["LDG.E.SYS"] == 11*passes and ops["LDG.E.U16.SYS"] == passes
            assert ops["LDG.E.U8.SYS"] == 2*passes
            if key == "C":
                assert ops["IMAD.WIDE"] == (64 if mode == "fence" else 70)
    def cost(path):
        return len(path), sum(timing[i][0] for i in path), sum(bool(timing[i][1]) for i in path)

    return {key: cost(path) for key, path in paths.items()}


def schedule_price(epochs, costs):
    from gfn_discovery_prefix_weight import work

    result = []
    for i in range(3):
        row = {key: values[i] for key, values in costs.items()}
        # All native wrap negations are predicated, including on the other blocks.
        carry = [tuple(row[role+suffix] for role in ("C", "skip", "seed", "seed"))
                 for suffix in ("", "U")]
        weights = dict(entry=row["entry"], idle=(row["idleC"], row["idleI"]),
                       fwd=row["F"], inv=row["I"], carry=carry)
        total, peak = work(epochs, weights)
        result.append((total, 40*peak))
    return dict(zip(("sum", "peak"), zip(*result, strict=True), strict=True))


def tables():
    from gfn_discovery_prefix_weight import schedules, dispatches

    with redirect_stdout(None):
        plans = schedules()
        result = dispatches({k: plans[k] for k in ("original", "permuted", "small")})
    for epochs in result.values():
        assert len(epochs) == 142
        for row in epochs:
            assert len(row) == 40
            for block, word in enumerate(row):
                tile = word >> 24
                assert tile == 255 or (block >= 8 and 0 <= tile < 128)
                signed_word = word-(1 << 32) if word >= 1 << 31 else word
                assert signed_word >> 24 == (-1 if tile == 255 else tile)
                assert (signed_word > 0xffffff) == (0 < tile < 128)
                assert (signed_word >= 0) == (tile != 255)
                if tile < 128:
                    assert all((block >= 24) == (16*(block-8)+warp >= 256) for warp in range(16))
    return result


def peak_envelope(epochs, costs, peak):
    """Sum the 142 upper envelopes for spacing plus a price per wait site."""
    def block_line(block, word):
        column = ("idleI", "F", "I")[word & 3]
        tile = word >> 24
        suffix = "U" if block >= 24 else ""
        if tile == 255:
            main = last = "idleC"
        elif tile:
            main = last = "C"+suffix
        else:
            main, last = "skip"+suffix, "seed"+suffix
        return tuple(16*costs[column][i]+15*costs[main][i]+costs[last][i] for i in (1, 2))

    groups = Counter(frozenset(block_line(b, word) for b, word in enumerate(row)) for row in epochs)
    starts = {Fraction(0)}
    for lines in groups:
        for (a, b), (c, d) in combinations(lines, 2):
            if b != d and (a-c)*(d-b) > 0:
                starts.add(Fraction(a-c, d-b))

    # At a tie, the steeper line wins immediately to the right.
    pieces = {}
    previous = None
    for w in sorted(starts):
        spacing, waits = (32*v for v in costs["entry"][1:])
        for lines, count in groups.items():
            s, t = max(lines, key=lambda line: (line[0]+w*line[1], line[1]))
            spacing += count*s
            waits += count*t
        current = 40*spacing, 40*waits
        if current != previous:
            if previous is not None:
                assert previous[0]+w*previous[1] == current[0]+w*current[1]
                assert current[1] > previous[1]
            pieces[w] = current
            previous = current
    assert pieces[0][0] == peak[1] and previous[1] == peak[2]
    return pieces


def winning_intervals(before, after):
    """Strictly lower trial price on w>=0, including disconnected intervals."""
    knots = sorted(before.keys() | after.keys())
    base, slope = before[0]
    trial, rate = after[0]
    roots = set()
    for start, stop in pairwise([*knots, None]):
        base, slope = before.get(start, (base, slope))
        trial, rate = after.get(start, (trial, rate))
        assert (base, slope) != (trial, rate)
        if slope != rate:
            root = Fraction(base-trial, rate-slope)
            if start <= root and (stop is None or root <= stop):
                roots.add(root)

    def price(curve, w):
        return max(a+w*b for a, b in curve.values())

    spans = []
    for left, right in pairwise([*sorted(roots | {Fraction(0)}), None]):
        point = left+1 if right is None else (left+right)/2
        if price(before, point) > price(after, point):
            bracket = "[" if left == 0 and left not in roots else "("
            spans.append(f"{bracket}{left}, {right if right is not None else 'inf'})")
    return " or ".join(spans) or "none"


def sensitivity(layouts, profiles):
    modes = ("skipped", "signed", "exchange", "project")
    original = profiles["skipped"]
    curves = {}
    for mode in modes:
        if mode not in profiles:
            continue
        scores = profiles[mode]
        for layout, epochs in layouts.items():
            totals = schedule_price(epochs, scores)
            curves[mode, layout] = peak_envelope(epochs, scores, totals["peak"])
            if mode == "skipped":
                continue
            if layout == "original":
                control = schedule_price(epochs, original)["sum"]
                print(mode, "aggregate range", winning_intervals({0: control[1:]}, {0: totals["sum"][1:]}))
            trial = curves[mode, layout]
            print(mode, layout, "peak range vs matched and original",
                  winning_intervals(curves["skipped", layout], trial),
                  winning_intervals(curves["skipped", "original"], trial))


def check_slices(label, a, layout, control, matched, trial, display, verbose):
    from gfn_discovery_parity_work import percent, slice_work

    if display and (verbose or layout == "original"):
        print(label, a, layout, trial["sum"], trial["peak"])
    for length in (32, 33, 1537, 1584):
        for which in ("sum", "peak"):
            before = slice_work(matched, length, which)
            original = slice_work(control, length, which)
            after = slice_work(trial, length, which)
            if trial != matched:
                assert after[2] > max(before[2], original[2])
            show_long = length == 1584 and (which == "peak" or layout == "original")
            if display and (verbose or show_long):
                print(label, a, layout, length, which, percent(before, after), percent(original, after))


def audit(root, modes, verbose):
    from gfn_discovery_centered_native import BINARIES
    from gfn_discovery_parity_work import trial_costs
    from gfn_discovery_torus_native import verify_digest

    modes = tuple(dict.fromkeys(("skipped", *modes)))
    stage(root, False, modes)
    layouts = tables()
    profiles = {}
    fence = []
    for case in CASES:
        baseline = {}
        for mode in modes:
            label = case+"_"+mode
            folder = root/label/"parity"
            digest = BINARIES[case, mode] if mode == "skipped" else IMAGES[label]
            with redirect_stdout(None):
                functions, timing = native.inspect(folder, expected_digest=verify_digest(folder, digest))
            report = (folder/"resource.txt").read_text()
            others = {name: (code, timing[name]) for name, code in functions.items()
                      if "pipeline" not in name and "compare" not in name}
            assert len(others) == 5
            if mode == "skipped":
                reference = others
                with redirect_stdout(None):
                    control, _ = trial_costs(folder, functions, timing)
            assert others == reference
            multipliers = set()
            for name, code in functions.items():
                if "pipeline" not in name:
                    continue
                assert report.split("Function "+name+":")[1].split()[0] == "REG:64"
                a = int(name.split("ILi")[1][0])
                multipliers.add(a)
                cost = prices(code, timing[name], mode)
                if mode == "fence":
                    fence.append(cost)
                elif mode in profiles:
                    assert profiles[mode] == cost
                else:
                    profiles[mode] = cost
                display = verbose or mode == "fence" or (case == "484" and a == 1)
                if display:
                    print(label, a, "entry F I C lower C upper", *(cost[k] for k in ("entry", "F", "I", "C", "CU")))
                for layout, epochs in layouts.items():
                    totals = schedule_price(epochs, cost)
                    combined = {**control, **totals}
                    if mode == "skipped":
                        if layout == "original":
                            assert combined == control
                        baseline[layout] = combined
                    check_slices(label, a, layout, control, baseline[layout], combined, display, verbose)
            assert multipliers == {1, 3}
    if fence:
        assert len(fence) == 4 and all(a != b for a, b in combinations(fence, 2))
    print("Same role counts for both cases and both multipliers", *profiles)
    sensitivity(layouts, profiles)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "build", "audit", "replay"))
    parser.add_argument("root", type=Path, nargs="?")
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    parser.add_argument("--modes", nargs="+", choices=MODES, default=MODES)
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    if args.action == "replay":
        for mode in ("signed", "project"):
            print("Host replay", mode)
            replay(mode)
        return
    if args.root is None:
        parser.error("A trial directory is required")
    if args.action == "stage":
        stage(args.root, True, args.modes)
    elif args.action == "audit":
        audit(args.root, args.modes, args.verbose)
    elif args.action == "build":
        for case in CASES:
            for mode in args.modes:
                print("Building", case, mode)
                native.build(args.root/(case+"_"+mode), args.toolkit, arms=("parity",))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable native checks")
    main()
