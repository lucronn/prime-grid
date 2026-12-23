"""Prepare and audit paired Montgomery butterflies and their preceding layers."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_parity_native as native

CASES = ("484", "538")
CONTROLS = ("skipped", "shift")
PREPARED = ("separate", "upper", "folded")
INITIAL = ("paired", "parallel", *PREPARED)
FOLLOWUP = ("narrow", "folded_narrow", "folded_mad")
MODES = INITIAL+FOLLOWUP
PINS = {
    "484_folded": "b504be90101b07bb0bbb1cdc3547ea736f46692f4d17e163ea918bb17b0165e7",
    "484_folded_mad": "6d320b42617e4bca2b0d7559517ad59bf9bc08c987b229c9c6a5e6b3faaedf57",
    "484_folded_narrow": "f6b779cd255fda78fba9a6b9169c7c34fb84fd0856337fd5e0b2200ed42e1122",
    "484_narrow": "6cfec22f8b4248f312e6e38694e4ff25c65412d57fdf89c49d015db30792a7ad",
    "484_paired": "cc66023ce64e660ef0d72617d93fd1ada21b5b70998d56c1e46bb09091fb162d",
    "484_parallel": "cc66023ce64e660ef0d72617d93fd1ada21b5b70998d56c1e46bb09091fb162d",
    "484_separate": "4894c4af281ba760ec7250e03a4f5af9c6193e6eae0745e97892fe036874c9c8",
    "484_upper": "a02dac55c51de78f892eb74c6cd610ce7feabdfffbbeff23e390a248cb0bc27b",
    "538_folded": "0c2528648780c8200e6b226354f329572d4c3c59c25b6a915cf85898010cb9b5",
    "538_folded_mad": "7bd52189cca6e4adbe462ac86d65cf236b7b8f7ac7d97cc26b2a78c53e7234dc",
    "538_folded_narrow": "05991409608a58e7e6a10fa8884f954c3840783c93009443ff849a54249544d5",
    "538_narrow": "c36e8df65f87a8d35c526e3d9592dd4c5b77df6452fc34026b4fa2425826e594",
    "538_paired": "2cbbde877de5270a2693bae128f1a196664ffa37d20332aff1da1e9380fd9acf",
    "538_parallel": "2cbbde877de5270a2693bae128f1a196664ffa37d20332aff1da1e9380fd9acf",
    "538_separate": "56b1b887c6c96f22e0e085dc0fea9efc881f4e89ea6e351c8ae3cbcc28f3f4aa",
    "538_upper": "39b5b857820d9702d83b94fc0601f58adc446b51c3ad39c69ae5be997c77b5bd",
}

# Parent U is A*(x+D), V is A*D modulo R, with D the original rounded product.
PLAIN = {
    "separate": """
        const U p = x*(U(q)-2u);
        const U v = by+U(oriented::rounded_high(b,w.quotient));
        a = S(p+v);
        b = S(p-v);""",
    "upper": """
        const U p = x*(U(q)-2u);
        const W bias = (W(p+by)<<32)+(W(1)<<31);
        const U u = U((W(oriented::I(b)*w.quotient)+bias)>>32);
        a = S(u);
        b = S(p+p-u);""",
    "folded": """
        const U v = by+U(oriented::rounded_high(b,w.quotient));
        const U u = x*(U(q)-2u)+v;
        a = S(u);
        b = S(u-v-v);""",
}

PREPARE = """
template<bool Plain>
PAIR_INLINE void prepare_pair(S& a, S& b, Root w, S q) {
    const U x = U(a);
    const U by = U(w.value)*U(b);
    if constexpr (Plain) {PLAIN
    } else {
        const U v = by+U(oriented::rounded_high(b,w.quotient));
        const U y = x-U(q)*v;
        a = S(y);
        b = S(x+x-y);
    }
}

"""


def signed_skip(header, mode):
    from gfn_five_sources import _replace

    if mode.endswith("narrow"):
        end = "    b = reverse ? sum : difference;"
        return _replace(header, end, end+"""
#if defined(__CUDA_ARCH__)
    asm("mov.b32 %0, %0;" : "+r"(a));
    asm("mov.b32 %0, %0;" : "+r"(b));
#endif""")
    assert mode == "folded_mad"
    header = _replace(header, "PAIR_INLINE void split(", "template<bool Signed>\nPAIR_INLINE void split(")
    low = "        const S h = oriented::rounded_high(other,root.quotient);"
    header = _replace(header, low, """
#if defined(__CUDA_ARCH__)
        S h;
        if constexpr (Signed) {
            oriented::I product;
            asm("mad.wide.s32 %0, %1, %2, %3;" : "=l"(product)
                : "r"(other), "r"(root.quotient), "l"(oriented::I(1)<<31));
            h = S(product>>32);
        } else h = oriented::rounded_high(other,root.quotient);
#else
"""+low+"""
#endif""")
    return _replace(header, "else split(a,b,w,q,nq,!direct && reverse,skip_forward);",
                    """else split<(Base==2 && Depth==3) || (Base==32 && Depth==2)>(
        a,b,w,q,nq,!direct && reverse,skip_forward);""")


def layout(header, mode):
    from gfn_five_sources import _replace

    if mode in FOLLOWUP:
        parent = "paired" if mode == "narrow" else "folded"
        return signed_skip(layout(header, parent), mode)
    if mode == "paired":
        return header
    if mode == "parallel":
        return _replace(header, "S(U(positive)-plain-plain)", "S(U(root.quotient)*U(y)-plain)")
    assert mode in PREPARED
    marker = "            if (b==2 || b==32) {"
    header = _replace(header, marker, """            if (b==2) {
                twin[0].a.value = S(U(twin[0].a.value)*(q-2u));
                twin[0].b.value = S(U(twin[0].b.value)*(q-2u));
            }
            if (b==32) {
                Root& parent = bank->first[2+2*prior+i];
                parent.value = S(U(parent.value)*(q-2u));
            }
"""+marker)
    header = _replace(header, "const U plain = U(x)*(U(q)-2u);", "const U plain = U(x);")
    marker = "PAIR_INLINE void mont_pair("
    header = _replace(header, marker, _replace(PREPARE, "PLAIN", PLAIN[mode])+marker)
    header = _replace(header, "int Depth, int Group>\nPAIR_INLINE void column_pair(",
                      "int Depth, int Group, int Offset=0>\nPAIR_INLINE void column_pair(")
    marker = "    else if constexpr (paired) mont_pair(a,b,w,q,!direct && reverse);"
    header = _replace(header, marker, """    else if constexpr (Base==2 && Depth==1) {
        // The two children of group 1 exchange their plain and weighted inputs.
        prepare_pair<(Offset/2==Group)>(a,b,w,q);
    } else if constexpr (Base==32 && Depth==0) {
        prepare_pair<(Offset<4)>(a,b,w,q);
    }
"""+marker)

    def offset(match):
        depth, group, first = map(int, match.groups())
        span = 8 >> depth
        k = first-2*group*span
        assert 0 <= k < span
        return f"column_pair<Inverse,Base,{depth},{group},{k}>(x.r{first},"

    header, count = re.subn(r"column_pair<Inverse,Base,([01]),(\d+)>\(x.r(\d+),", offset, header)
    assert count == 16
    return header


def payload(p, mode):
    import gfn_discovery_mont_pair as pair

    data = pair.payload(p)
    name = pair.rounded.LAYOUT
    data[name] = layout(data[name], mode)
    return data


def stage(root, write, modes):
    import gfn_discovery_mont_pair as pair
    import gfn_discovery_ordinary as ordinary
    from gfn_discovery_ordinary_t4 import CONSTANTS
    from gfn_discovery_parity_kernel import kernel
    from gfn_discovery_parity_schedule import schedule, witness
    from gfn_discovery_terminal_native import stage_cases
    from gfn_dither_device import initializer
    from gfn_five_sources import _replace

    plans = {pair.sources(p)[kernel.PLAN]: p for p in (pair.plan(), pair.second())}

    def generate(base, mode):
        if mode in CONTROLS:
            return pair.variant(base, mode)
        p = plans[base[kernel.PLAN]]
        new = pair.scaled(p)
        changed = payload(p, mode)
        del changed["square.cu"]
        data = {**base, **changed}
        if p.d == 484:
            data["parity_constants.hpp"] = pair.entry_constants(base["parity_constants.hpp"], p, new)
            data["parity_schedule.h"] = schedule(new)
        else:
            assert base[CONSTANTS] == ordinary.constants(p=p)
            data[CONSTANTS] = ordinary.constants(p=new)
            data["parity_schedule.h"] = _replace(
                base["parity_schedule.h"], initializer(witness(p)[0]), initializer(witness(new)[0]))
        assert {key for key in data if data[key] != base[key]} == {
            pair.rounded.LAYOUT, kernel.PLAN, "parity_schedule.h",
            "parity_constants.hpp" if p.d == 484 else CONSTANTS}
        return data

    stage_cases(root, write, modes, generate)


def host(folder):
    import gfn_discovery_mont_pair as pair
    from gfn_pair_connected import COMPILER

    base = pair.payload(pair.plan())
    for mode in INITIAL:
        header = layout(base[pair.rounded.LAYOUT], mode)
        (folder/(mode+".cuh")).write_text(header.replace("namespace pair_transform", "namespace "+mode))
    for name in (pair.rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(base[name])
    binary = folder/"check"
    run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
        check=True, timeout=60)
    run([binary], input=" ".join(map(str, pair.PRIMES)), text=True, check=True, timeout=90)


def obstruction():
    from gfn_discovery_direct_short import nonsquare

    q = 1_103_626_241
    w = pow(nonsquare(q), (q-1)//32, q)-q
    assert w == -258_002_562
    radix = 1 << 32

    def answer(z):
        k = (-pow(q, -1, radix)*z+radix//2) % radix-radix//2
        result, remainder = divmod(z+q*k, radix)
        assert not remainder
        return result

    points = [(x, y) for x in (0, 4) for y in (0, 4, -4, 8)]+[(36, 8)]
    residues = set()
    for x, y in points:
        wide = y*w+radix//2
        assert wide//radix == 0 and wide % 4 == x % 4 == y % 4 == 0
        residues.add((answer(y*w+x) % 4, answer(y*w-x) % 4))
    assert len(residues) == 9
    print("Pairs modulo four for equal low inputs and high addends", sorted(residues))


def shared_products(lines):
    """Count IMAD.WIDE register pairs read by two high extractions before reuse."""
    from gfn_skip_counts import opcode

    live = {}
    uses = Counter()
    for i, line in enumerate(lines):
        op = opcode(line)
        if op == "IMAD.HI":
            reg = line.split()[-1]
            if reg in live:
                uses[live[reg]] += 1
        dest = re.match(r"(?:@\S+ )?\S+ R(\d+),", line)
        if not dest or op.startswith("ST"):
            continue
        first = int(dest[1])
        width = 1
        if op.startswith("IMAD.WIDE") or ".64." in op:
            width = 2
        elif ".128." in op:
            width = 4
        # Wide register pairs are aligned. A write to either half kills the pair.
        for reg in range(first, first+width):
            live.pop(f"R{reg & ~1}", None)
        if op == "IMAD.WIDE":
            assert first % 2 == 0
            live[f"R{first}"] = i
    return sum(n == 2 for n in uses.values())


def inspect(folder, case, mode):
    from gfn_discovery_centered_native import BINARIES, mix
    from gfn_discovery_direct_paths import roles
    from gfn_discovery_parity_work import trial_costs, AXES
    from gfn_discovery_signed_branch import IMAGES
    from gfn_discovery_torus_native import verify_digest

    if mode in CONTROLS:
        digest = (BINARIES if mode == "skipped" else IMAGES)[case, mode]
    else:
        digest = PINS[case+"_"+mode]
    actual = verify_digest(folder, digest)
    with redirect_stdout(None):
        code, timing = native.inspect(folder, expected_digest=actual)
        table, costs = trial_costs(folder, code, timing)

    counts = {}
    for symbol, body in code.items():
        if "pipeline" in symbol:
            paths = roles(body, False)
            for role in ("F", "I"):
                lines = [body[i] for i in paths[role]]
                row = mix(lines), shared_products(lines)
                assert counts.setdefault(role, row) == row
        if "columns" in symbol or "middle" in symbol:
            label = "middle" if "middle" in symbol else ("colI" if "ILb1" in symbol else "colF")
            lines = body[:body.index("EXIT")+1]
            counts[label] = mix(lines), shared_products(lines)
    for role in ("F", "I", "colF", "colI", "middle"):
        if role in ("F", "I"):
            triple = tuple(int(costs[1, axis][role]) for axis in AXES)
        else:
            triple = table[role.removeprefix("col")]
        print(case, mode, role, triple, *counts[role])
    if mode in MODES:
        for role in ("F", "colF"):
            assert counts[role][1] == 16, (case, mode, role, counts[role])
    return table, {role: value[0][-2:] for role, value in counts.items()}


def audit(root, controls, modes):
    from gfn_discovery_parity_work import percent, slice_work

    with redirect_stdout(None):
        stage(controls, False, CONTROLS)
        stage(root, False, modes)
    improving = set(modes)
    for case in CASES:
        tables = {}
        traffic = {}
        for mode in (*CONTROLS, *modes):
            base = controls if mode in CONTROLS else root
            folder = base/(case+"_"+mode)/"parity"
            tables[mode], traffic[mode] = inspect(folder, case, mode)
            if mode in modes:
                assert tables[mode]["middle"] == tables[modes[0]]["middle"]
                assert traffic[mode] == traffic[modes[0]]
        for name in (*CONTROLS, modes[0]):
            print(case, name, "loads, bytes per lane", traffic[name])
        for mode in modes:
            for length in (32, 33, 1537, 1584):
                for which in ("sum", "peak"):
                    after = slice_work(tables[mode], length, which)
                    gains = []
                    for ref in CONTROLS:
                        before = slice_work(tables[ref], length, which)
                        gains.append(percent(before, after))
                        if after[1] >= before[1]:
                            improving.discard(mode)
                        if ref == "skipped" and which == "sum" and after[0] >= before[0]:
                            improving.discard(mode)
                    print(case, mode, length, which, after, "vs K and signed", *gains)
    print("Pass spacing and visit rule", sorted(improving))


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "host", "chain", "audit"))
    cli.add_argument("directory", nargs="?", type=Path)
    cli.add_argument("--modes", nargs="+", choices=MODES, default=MODES)
    cli.add_argument("--controls", type=Path)
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = cli.parse_args()
    if args.action in ("host", "chain"):
        import gfn_discovery_mont_pair as pair

        with TemporaryDirectory() as tmp:
            if args.action == "host":
                obstruction()
                host(Path(tmp))
            else:
                for mode in args.modes:
                    print("Chain", mode)
                    pair.chain(Path(tmp), payload(pair.plan(), mode))
        return
    if args.directory is None:
        cli.error("specify the trial directory")
    if args.action == "stage":
        stage(args.directory, True, args.modes)
    elif args.action == "build":
        for case in CASES:
            for mode in args.modes:
                print("Building", case, mode)
                native.build(args.directory/(case+"_"+mode), args.toolkit, arms=("parity",))
    else:
        if args.controls is None:
            cli.error("supply the archived K and signed builds")
        audit(args.directory, args.controls, args.modes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native checks")
    main()
