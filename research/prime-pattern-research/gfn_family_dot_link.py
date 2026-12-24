"""Compare seven terminal schedules and link two to the archived 142-round trial."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_family_dot_offset as dot
from gfn_discovery_byte_compare import full_reference
from gfn_discovery_match_t4 import isolate, manifest
from gfn_discovery_middle_reuse_sass import ROW, SYMBOLS, _profile
from gfn_family_dot_audit import CHAIN, MIDDLE_CONSTANTS, audit
from gfn_family_ordinal_link import COLUMN, MIDDLE, ORIGINAL, UNIT
from gfn_family_ordinal_t4 import EXPECTED, sections
from gfn_family_packet_stream import SOURCE
from gfn_family_quartet import COMPILER, rounded
from gfn_family_quartet_audit import resources
from gfn_family_quartet_exact import replay
from gfn_five_sources import _replace
from gfn_skip_counts import instructions, opcode


MODES = ("both", "chain", "root", "chain_first", "root_first", "chain_all", "root_all")
REFERENCE = {
    "both": EXPECTED[SYMBOLS["B"]],
    "chain": CHAIN,
}
WIDE = """PAIR_INLINE oriented::I accumulate(S a, S b, oriented::I seed) {
#if defined(__CUDA_ARCH__)
    oriented::I out;
    asm("mad.wide.s32 %0, %1, %2, %3;" : "=l"(out) : "r"(a), "r"(b), "l"(seed));
    return out;
#else
    return oriented::I(a)*b + seed;
#endif
}

"""


def archive():
    extensions = (".cu", ".cuh", ".inc", ".h")
    if SOURCE.exists():
        data = {p.name: p.read_text() for p in SOURCE.iterdir() if p.suffix in extensions}
    else:
        # A fresh checkout can regenerate the exact reverse-order trial offline.
        from gfn_family_column_middle_confirm import Trial

        data = {name: body for name, body in Trial.payload().items() if name.endswith(extensions)}
    assert manifest(data) == ORIGINAL
    return data


def explicit_rows(part, policy):
    """Keep all positive rows ordinary. Seed the negative rows with their positive subtotals."""
    assert policy in ("first", "all")
    start = part.index("    raw[0] =")
    stop = part.index("\n}", start)
    positive, negative = [], []
    rows = part[start:stop].splitlines()
    assert len(rows) == 8
    for i, row in enumerate(rows):
        dest = f"raw[{i}]"
        prefix = f"    {dest} = (Negative ? {dest} : 0) + "
        assert row.startswith(prefix) and row.endswith(";")
        original = row[len(prefix):-1]
        positive.append(f"        {dest} = {original};")
        for j, term in enumerate(original.split(" + ")):
            match = re.fullmatch(r"I\(((?:2\*)?x[0-7])\)\*([xz][0-7])", term)
            assert match
            if j == 0 or policy == "all":
                negative.append(f"        {dest} = accumulate({match[1]}, {match[2]}, {dest});")
            else:
                negative.append(f"        {dest} += {term};")
    replacement = ["    if constexpr (Negative) {", *negative, "    } else {", *positive, "    }"]
    return WIDE + part[:start] + "\n".join(replacement) + part[stop:]


def terminal(part, mode):
    assert mode in MODES
    if mode == "both":
        return part
    body = dot.transform(part, "chain")
    sign, _, policy = mode.partition("_")
    if sign == "root":
        marker = "    const S z4 ="
        body = _replace(body, marker, "    const Root effective = Negative ? Root{-w.value,-w.quotient} : w;\n"+marker)
        for i in range(4, 8):
            body = _replace(body, f"times(Negative ? -x{i} : x{i},w,q)", f"times(x{i},effective,q)")
    return explicit_rows(body, policy) if policy else body


def named_middle(header, arms):
    """Add isolated helper functions, leaving B's entire kernel body in place."""
    prefix = "__global__ void __launch_bounds__(256,3) "
    start = header.index(prefix+"negate(")
    b = header.index(prefix+"both(")
    kernel = header[b:header.index("\n}", b)+2]
    original = dot.region(header).replace("parity_oriented::", "oriented::")
    pieces = [header[:start]]
    for name, mode in arms.items():
        if name == "both":
            assert mode == name
            continue
        helpers = isolate(terminal(original, mode))
        pieces.append(f"namespace {name}_ops {{\n"+helpers+"}\n")
        copy = _replace(kernel, " both(", f" {name}(")
        pieces.append(_replace(copy, "    terminal(", f"    {name}_ops::terminal(")+"\n")
    return "".join(pieces)+header[b:]


def mini():
    data = archive()
    result = {name: data[name] for name in (COLUMN, "gfn_parity_oriented.cuh", "gfn_parity_dither_ntt.h")}
    result[MIDDLE] = named_middle(data[MIDDLE], {mode: mode for mode in MODES})
    result["mini.cu"] = f'#define COLUMN_KERNELS\n#include "{COLUMN}"\n#include "{MIDDLE}"\n'
    return result


def linked(winner):
    assert winner in MODES[2:]
    data = archive()
    data[MIDDLE] = named_middle(data[MIDDLE], {"chain": "chain", "alternate": winner})
    body = full_reference(data[UNIT])
    order = '{"NBK","KBN","BNK","KNB","KBN","NBK","NKB","BKN"}'
    body = _replace(body, order, order.translate(str.maketrans("NK", "CA")))
    body = _replace(body, "// K and the two signed variants", "// All three signed variants")
    # The first segment used to bring in the folded bank before the reuse header.
    body = _replace(body, '#include "gfn_skipped_segment.cuh"',
                    '#include "gfn_skipped_ring_kernel.cuh"\n#include "gfn_alternate_segment.cuh"')
    body = _replace(body, '#include "gfn_negate_segment.cuh"', '#include "gfn_chain_segment.cuh"')
    for old, name, letter, new in (("folded", "alternate", "K", "A"), ("negate", "chain", "N", "C")):
        assert body.count(f"'{letter}'") == body.count(old+"_segment::") == 2
        body = body.replace(f"'{letter}'", f"'{new}'").replace(old+"_segment::", name+"_segment::")
        segment = data["gfn_both_segment.cuh"].replace("both_segment", name+"_segment")
        assert segment.count("reuse_transform::detail::both") == 2
        data[f"gfn_{name}_segment.cuh"] = segment.replace("reuse_transform::detail::both", "reuse_transform::detail::"+name)
    del data["gfn_skipped_segment.cuh"], data["gfn_negate_segment.cuh"]
    assert body.count("::Buffers{state.image,work,k,state.draws,") == 3
    data[UNIT] = body
    return data


def stage(folder, data, *, write):
    if write:
        folder.mkdir(parents=True, exist_ok=True)
        for filename, body in data.items():
            path = folder/filename
            if not path.exists():
                path.write_text(body)
    files = {p.name: p.read_text() for p in folder.iterdir() if p.suffix in {".cu", ".cuh", ".inc", ".h"}}
    assert data == files
    print(folder.name, "files and manifest", len(files), manifest(files))


def selector_check(folder):
    """Extend the existing polynomial oracle with the five new implementations."""
    dot.host(folder)
    raw = dot.region((folder/rounded.LAYOUT).read_text())
    assert isolate(raw) == dot.region(archive()[MIDDLE])
    headers = folder/"dot_arms.hpp"
    definitions = [headers.read_text()]
    checks = []
    for mode in MODES[2:]:
        body = terminal(raw, mode).replace("PAIR_INLINE ", "inline ")
        definitions.append(f"namespace {mode} {{\nusing namespace pair_transform;\n"
                           "using namespace pair_transform::detail;\n"+body+"}\n")
        checks.append(f"""    same = input;
    {mode}::terminal(same.data(), q, bank, position);
    assert(same == reference);""")
    headers.write_text("".join(definitions))
    source = (rounded.ROOT/"gfn_family_dot_offset.cpp").read_text()
    marker = "    ++counts.rows;"
    source = _replace(source, marker, "\n".join(checks+[marker]))
    # Construct both signs of an exact rounding tie on an actual root in each field.
    marker = "        const S h = q / 2;"
    source = _replace(source, marker, marker+"""
        bool checked = false;
        for (int j=0; j<pair_transform::deep && !checked; ++j) {
            const int position = pair_transform::deep + j;
            const auto w = base::load<pair_transform::deep>(bank.get(),position+pair_transform::deep,q);
            if (!w.quotient || (w.quotient & 7)) continue;
            const auto flip = oriented::Root{-w.value,-w.quotient};
            const S v = S((1u<<31) >> __builtin_ctz(U(w.quotient)));
            assert(v>0 && v<=h && U(v)*U(w.quotient)==(1u<<31));
            for (S t : {v, -v}) {
                const S target = oriented::times(-t,w,q);
                assert(oriented::times(t,flip,q)==target);
                assert(oriented::times(t,w,q)!=target);
                Words x{};
                x[12] = t;
                Counts tie;
                compare(x,q,bank.get(),position,true,tie);
                assert(tie.direct==1);
            }
            checked = true;
        }
        assert(checked);""")
    (folder/"all.cpp").write_text(source)
    run([*COMPILER, "-I", folder, folder/"all.cpp", "-o", folder/"all"], check=True, timeout=120)
    with (folder/"fields.txt").open() as fields:
        run([folder/"all"], stdin=fields, check=True, timeout=120)
    print("All six variants passed 128 extra signed ties and detected the wrong sign.")


def dense(mode):
    def candidate(data):
        header = data[rounded.LAYOUT]
        raw = dot.region(header)
        assert isolate(raw) == dot.region(archive()[MIDDLE])
        return {**data, rounded.LAYOUT: _replace(header, raw, terminal(raw, mode))}

    print("Connected signed replay", mode)
    with TemporaryDirectory() as folder:
        replay(Path(folder), candidate, require_identical=True)


def screen(folder):
    stage(folder, mini(), write=False)
    listing = (folder/"assembly.txt").read_text()
    code = instructions(listing, False, kernel_count=len(MODES))
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=len(MODES))
    compiler = (folder/"compiler.txt").read_text()
    report = (folder/"resource.txt").read_text()
    blocks = {block.split()[0]: block for block in listing.split("Function : ")[1:]}
    raw = sections((folder/"mini.cubin").read_bytes())
    rows = {}
    eligible, controls = [], []
    for mode in MODES:
        name = SYMBOLS["B"].replace("4both", f"{len(mode)}{mode}")
        block = blocks[name]
        row = _profile(block)
        rows[mode] = row
        image = raw[".text."+name]
        assert raw[".nv.constant2."+name] == MIDDLE_CONSTANTS
        assert len(image) == 16*len(ROW.findall(block)) == 16*len(code[name])
        assert row["hash"] == sha256(image).hexdigest()
        if mode in REFERENCE:
            assert row["hash"] == REFERENCE[mode]
        body = code[name][:row["visits"]]
        barriers = [line for line in body if opcode(line).startswith(("BAR.", "WARPSYNC"))]
        assert barriers == ["BAR.SYNC 0x0"]*2
        assert sum(opcode(line) == "STG.E.SYS" for line in body) == 16
        assert not any(opcode(line).startswith(("BSSY", "BSYNC")) for line in body)
        print(mode, row)
        local = [opcode(line) for line in body if opcode(line).startswith(("LDL", "STL"))]
        if local:
            entry, = [s for s in compiler.split("Compiling entry function '") if s.startswith(name+"' ")]
            assert local == ["STL", "LDL.LU"]
            assert "8 bytes stack frame, 4 bytes spill stores, 4 bytes spill loads" in entry
            assert re.search(rf"Function {name}:\s+REG:80 STACK:8 SHARED:17408 LOCAL:0", report)
            print("Rejected", mode, "spilled one 32-bit word")
            continue
        resources(mode+"_M", name, compiler, report)
        base = rows["both"]
        if row["root_sectors"] > base["root_sectors"] or row["root_bytes"] > base["root_bytes"]:
            continue
        if mode in MODES[2:]:
            controls.append(mode)
        if row["visits"] < base["visits"] and row["spacing"] < base["spacing"]:
            eligible.append(mode)

    def rank(mode):
        trial = rows[mode]
        return (trial["waits"] > base["waits"], trial["spacing"], trial["visits"], trial["waits"])

    assert "chain" in eligible
    alternatives = [mode for mode in eligible if mode != "chain"]
    alternate = min(alternatives or controls, key=rank)
    print("Eligible", eligible, "third arm", alternate, "overall", min(eligible, key=rank))
    return alternate, {mode: row["hash"] for mode, row in rows.items()}


def main():
    if not __debug__:
        raise RuntimeError("Enable all replay checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("mini", "link", "audit"))
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    small = args.root.resolve()/"mini"
    full = args.root.resolve()/"combined"
    if args.action == "mini":
        with TemporaryDirectory() as folder:
            selector_check(Path(folder))
        stage(small, mini(), write=True)
        return

    alternate, hashes = screen(small)
    stage(full, linked(alternate), write=args.action == "link")
    if args.action == "link":
        from gfn_family_dot_preflight import preflight
        preflight(full)
        for mode in ("chain", alternate):
            dense(mode)
    else:
        linked_hashes = audit(full)
        assert linked_hashes == {"both": hashes["both"], "chain": hashes["chain"], "alternate": hashes[alternate]}
        print("All three linked middles reproduce the standalone images.")


if __name__ == "__main__":
    main()

