"""Precondition the weighted leg in the two four-level T4 middle runs."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import re

from gfn_discovery_match_t4 import isolate
from gfn_discovery_middle_reuse_sass import ROW, SYMBOLS, _profile
from gfn_discovery_parity_grid import PRIMES
from gfn_family_dot_audit import MIDDLE_CONSTANTS
from gfn_family_dot_link import (
    COLUMN, COMPILER, MIDDLE, REFERENCE, archive, dot, named_middle, resources,
    rounded, sections, stage,
)
from gfn_family_gauge_sass import traffic
from gfn_family_quartet_exact import integrated, plan, replay
from gfn_five_sources import _replace
from gfn_skip_counts import instructions, opcode


FORMS = ("positive", "negative", "dual")
SITES = {"forward": 27, "inverse": 36, "joint": 63}
ARMS = {f"{terminal}_{form}_{sites}": (terminal, form, sites)
        for terminal in ("both", "chain") for form in FORMS for sites in SITES}


SUBSETS = {f"mask{mask:02}": ("chain", "positive", mask) for mask in range(1, 64)}


def masks(sites):
    mask = SITES.get(sites, sites)
    assert 0 < mask < 64
    return mask & 7, mask >> 3


def operation(original, form):
    """Use the old high quotients and a new low weight. Keep unsigned low arithmetic."""
    assert form in FORMS
    code = _replace(original, "Joined corrected(", "Joined balanced(")
    if form == "dual":
        code = _replace(code, "1-(q>>1)", "q>>1")
        return code[:code.index("    const U x =")] + """    (void)nq;
    const U x = U(j)*U(q)-U(a);
    const U p = U(b)*U(root.value)-U(h);
    return {p*U(q)+(~x), S(p*U(q)+x)};
}"""
    subtract, modulus = ("-", "q") if form == "positive" else ("+", "nq")
    old = """    const U partial = U(b)*U(root.value)-x;
    const U delta = partial+U(h)*U(nq);"""
    return _replace(code, old, f"""    const U p = U(b)*U(root.value){subtract}U(h);
    const U delta = p*U({modulus})-x;""")


def layout(header, terminal, form, sites):
    """Apply the same expression to archived CUDA and integrated host layouts."""
    assert terminal in ("both", "chain")
    low, high = masks(sites)
    device = "namespace reuse_transform {" in header
    start = header.index("PAIR_INLINE Joined corrected(")
    end = header.index("\n}", start)+2
    header = header[:end] + "\n\n" + operation(header[start:end], form) + header[end:]
    if low & high & 3 == 3:
        header = _replace(header, "corrected(input,other,", "balanced(input,other,")
    elif (low | high) & 3:
        header = _replace(header, "PAIR_INLINE void split(", "template<bool Prepared>\nPAIR_INLINE void split(")
        header = _replace(header, "const auto pair = corrected(input,other,root,q,nq);",
                          "const auto pair = Prepared ? balanced(input,other,root,q,nq)\n"
                          "                               : corrected(input,other,root,q,nq);")
        predicate = f"(((Base==512 ? {low} : {high}) & (Depth==0 ? 1 : 2)) != 0)"
        header = _replace(header, "else split(a,b,w,q,nq,", f"else split<{predicate}>(a,b,w,q,nq,")
    if low & high & 4:
        header = _replace(header, "corrected(Subtract ? left", "balanced(Subtract ? left")
    elif (low | high) & 4:
        header = _replace(header, "template<bool Subtract>\nPAIR_INLINE void last_join(",
                          "template<bool Subtract, int Base>\nPAIR_INLINE void last_join(")
        for flag in ("true", "false"):
            marker = f"last_join<{flag}>"
            assert header.count(marker) == 4
            header = header.replace(marker, f"last_join<{flag},Base>")
        start = header.index("corrected(Subtract ? left")
        call = header[start:header.index(";", start)]
        selected = 512 if low & 4 else 8192
        choice = f"Base=={selected} ? " + call.replace("corrected", "balanced") + "\n        : " + call
        header = _replace(header, call, choice)
    if terminal == "chain":
        raw = dot.region(header)
        body = dot.transform(raw.replace("parity_oriented::", "oriented::"), "chain")
        header = _replace(header, raw, isolate(body) if device else body)
    if device:
        return header

    # These planes are private to the selected consumers. In particular the
    # shared depth-three records retain their ordinary low root.
    anchor = "            twin[6*b] = {f[8*b], f[12*b]};"
    factor = "q-2u" if form == "negative" else "2u-q"
    update = [anchor, "            if (b>=512) {",
              f"                const U factor = {factor};"]
    records = (("bank->first[2+2*prior+i]",), ("twin[2*b].a", "twin[2*b].b"), ("twin[b].a", "twin[b].b"))
    for bit, plane in enumerate(records):
        selection = [base for base, mask in ((512, low), (8192, high)) if mask & (1 << bit)]
        for base in selection:
            update.append(f"                if (b=={base}) {{")
            for record in plane:
                update.append(f"                    {record}.value = S(U({record}.value)*factor);")
            update.append("                }")
    update.append("            }")
    return _replace(header, anchor, "\n".join(update))


def mini(arms):
    data = archive()
    files = {name: data[name] for name in (COLUMN, "gfn_parity_oriented.cuh", "gfn_parity_dither_ntt.h")}
    files[MIDDLE] = named_middle(data[MIDDLE], {key: key for key in REFERENCE})
    includes = ["#define COLUMN_KERNELS", f'#include "{COLUMN}"', f'#include "{MIDDLE}"']
    stripped = named_middle(data[MIDDLE], {"both": "both"})
    for name, spec in arms.items():
        header = layout(stripped, *spec)
        files[name+".cuh"] = header.replace("namespace reuse_transform", "namespace "+name)
        includes.append(f'#include "{name}.cuh"')
    files["mini.cu"] = "\n".join(includes)+"\n"
    return files


def screen(folder, arms):
    stage(folder, mini(arms), write=False)
    listing = (folder/"assembly.txt").read_text()
    count = len(REFERENCE)+len(arms)
    code = instructions(listing, False, kernel_count=count)
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=count)
    compiler = (folder/"compiler.txt").read_text()
    report = (folder/"resource.txt").read_text()
    blocks = {block.split()[0]: block for block in listing.split("Function : ")[1:]}
    raw = sections((folder/"mini.cubin").read_bytes())
    costs, passing = {}, []
    print("Name, visits, spacing, waits, registers, spill bytes, IMAD, high, wide, LEA.HI, image")
    for name in (*REFERENCE, *arms):
        if name in REFERENCE:
            symbol = SYMBOLS["B"].replace("4both", f"{len(name)}{name}")
        else:
            symbol = SYMBOLS["B"].replace("15reuse_transform", f"{len(name)}{name}")
        block = blocks[symbol]
        row = _profile(block)
        image = raw[".text."+symbol]
        assert raw[".nv.constant2."+symbol] == MIDDLE_CONSTANTS
        assert len(image) == 16*len(ROW.findall(block)) == 16*len(code[symbol])
        assert row["hash"] == sha256(image).hexdigest()
        if name in REFERENCE:
            assert row["hash"] == REFERENCE[name]
        path = code[symbol][:row["visits"]]
        ops = Counter(map(opcode, path))
        assert [s for s in path if opcode(s).startswith(("BAR.", "WARPSYNC"))] == ["BAR.SYNC 0x0"]*2
        assert ops["STG.E.SYS"] == 16 and not (ops["BSSY"] or ops["BSYNC"])
        reads = traffic(path, "shared_both")
        assert reads["widths"] == {4: 4, 8: 5, 16: 24}
        assert row["root_sectors"] == reads["root_sectors"] == 42
        assert row["root_bytes"] == reads["root_bytes"] == 440
        record, = re.findall(rf"Function {symbol}:\s+REG:(\d+) STACK:(\d+) SHARED:17408 LOCAL:0", report)
        regs, frame = map(int, record)
        entry, = [s for s in compiler.split("Compiling entry function '") if s.startswith(symbol+"' ")]
        stack, stores, loads = map(int, re.search(
            r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", entry).groups())
        assert stack == frame and regs <= 80
        values = tuple(row[k] for k in ("visits", "spacing", "waits"))
        costs[name] = values
        print(name, *values, regs, stores+loads, ops["IMAD"], ops["IMAD.HI"], ops["IMAD.WIDE"],
              ops["LEA.HI"], row["hash"])
        if frame or stores or loads:
            assert name in arms
            continue
        assert not any(op.startswith(("LDL", "STL")) for op in ops)
        with redirect_stdout(None):
            resources(name+"_M", symbol, compiler, report)
        if name in arms:
            visits, spacing, waits = values
            if all(spacing < s and visits <= v and waits <= w for v, s, w in
                   (costs["both"], costs["chain"])):
                passing.append(name)
    assert costs["both"] == (1286, 2746, 55) and costs["chain"] == (1270, 2735, 54)
    passing.sort(key=lambda name: (costs[name][1], costs[name][0], costs[name][2]))
    print("Qualified for linked investigation", passing)
    return passing


def host(folder, selected):
    data = integrated(plan())
    original = data[rounded.LAYOUT]
    for name in (rounded.LAYOUT, rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(data[name])
    inputs = "".join(f"{q}\n" for q in PRIMES)
    for test in ("balance", "balance_runs"):
        if test == "balance_runs":
            headers = []
            checks = []
            cases = {name: spec for name, spec in ARMS.items() if spec[0] == "both"}
            if selected:
                cases[selected] = SUBSETS[selected]
            for key, spec in cases.items():
                header = layout(original, *spec)
                (folder/(key+".cuh")).write_text(header.replace("namespace pair_transform", "namespace "+key))
                headers.append(f'#include "{key}.cuh"')
                low, high = masks(spec[2])
                checks.append(f"CHECK_RUN({key}, {str(spec[1] == 'negative').lower()}, {low}, {high})")
            (folder/"alternatives.hpp").write_text("\n".join(headers)+"\n")
            (folder/"cases.inc").write_text("\n".join(checks)+"\n")
        source = Path(__file__).with_name("gfn_family_middle_"+test+".cpp")
        staged = folder/source.name
        staged.write_bytes(source.read_bytes())
        binary = folder/test
        run([*COMPILER, "-I", folder, staged, "-o", binary], check=True, timeout=120)
        run([binary], input=inputs, text=True, check=True, timeout=120)


def dense(spec):
    def variant(data):
        return {**data, rounded.LAYOUT: layout(data[rounded.LAYOUT], *spec)}

    with TemporaryDirectory() as directory:
        replay(Path(directory), variant, require_identical=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "screen", "host", "dense"))
    parser.add_argument("folder", type=Path, help="Miniature build directory")
    parser.add_argument("--subsets", action="store_true")
    parser.add_argument("--arm", choices=SUBSETS)
    args = parser.parse_args()
    arms = SUBSETS if args.subsets else ARMS
    if args.action == "stage":
        stage(args.folder, mini(arms), write=True)
    elif args.action == "screen":
        screen(args.folder, arms)
    elif args.action == "host":
        with TemporaryDirectory() as directory:
            host(Path(directory), args.arm)
    else:
        if not args.arm:
            parser.error("choose a subset with --arm")
        dense(SUBSETS[args.arm])
