"""Trace the low and high correction products into the standalone sm_75 sums."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
import re
from struct import unpack_from

from gfn_carry_mid_edge_bound import REGISTER, external
from gfn_skip_counts import instructions, opcode
from gfn_skip_root_stalls import controls


def rounding_constants(folder):
    """Check the 64-bit IMAD.HI addend at c[0x2][0x0] in each ELF section."""
    image = (folder/"square.cubin").read_bytes()
    assert image[:6] == b"\x7fELF\x02\x01"
    table, = unpack_from("<Q", image, 40)
    stride, count, names = unpack_from("<HHH", image, 58)
    sections = [unpack_from("<IIQQQQ", image, table+i*stride) for i in range(count)]
    strings = sections[names][4]
    for index, _, _, _, offset, size in sections:
        start = strings+index
        name = image[start:image.index(b"\0", start)].decode()
        if name.startswith(".nv.constant2."):
            assert size >= 8 and unpack_from("<Q", image, offset)[0] == 1 << 31
            yield name.removeprefix(".nv.constant2.")


def flow(code):
    """Name each scalar result by instruction and output word, before register reuse."""
    live = {}
    sources = {}
    uses = defaultdict(list)
    for pc, line in enumerate(code):
        op = opcode(line)
        if op in ("NOP", "PLOP3.LUT"):
            continue
        if op.startswith(("U", "S2UR")):
            # Retain the generation of uniform address pairs in the middle.
            assert not REGISTER.search(line)
            reg = line.split()[1].rstrip(",")
            if re.fullmatch(r"UR\d+", reg):
                live[reg] = (pc, 0)
                if op in ("UIMAD.WIDE", "ULDC.64"):
                    live[f"UR{int(reg[2:])+1}"] = (pc, 1)
            continue
        if op in ("S2R", "PRMT"):
            dest, src = line.split(", ", 1)
            writes, reads = {dest.split()[-1]}, set(REGISTER.findall(src))
        else:
            writes, reads = external(line)
            if op.startswith("LDG") and "[UR" in line:
                low = int(re.search(r"\[UR(\d+)", line)[1])
                reads.update((f"UR{low}", f"UR{low+1}"))
        sources[pc] = {r: live[r] for r in reads}
        for value in sources[pc].values():
            uses[value].append(pc)
        for word, r in enumerate(sorted(writes, key=lambda r: int(r[1:]))):
            live[r] = (pc, word)
    return sources, uses


def constants(code, sources):
    """Recognize q and the unit high limb by their offsets from the same bank."""
    moduli = {}
    units = {}
    unit_offset = 8*(2+2*(2+32+512+8192))
    for pc, line in enumerate(code):
        load = re.fullmatch(r"LDG\.E(?:\.64|\.128)?\.SYS R\d+, \[U?R\d+(?:\+(0x[a-f0-9]+))?\]", line)
        if load:
            address = frozenset(sources[pc].values())
            offset = int(load[1] or "0", 16)
            if offset == 0:
                moduli[address] = pc, 0
            if offset == unit_offset:
                units[pc, 0] = address
    return {unit: moduli[address] for unit, address in units.items()}


def terms(line, operands):
    """Signed operands of a standalone addition, including multiply by one."""
    if not line.startswith(("IADD3 ", "IMAD.IADD ")):
        return {}
    fields = line.split(", ")[1:]
    if line.startswith("IMAD.IADD "):
        assert fields[1] == "0x1"
        fields.pop(1)
    return {operands[r.lstrip("-")]: -1 if r.startswith("-") else 1
            for r in fields if r != "RZ"}


def fusion(code, sources, uses, high, x):
    """Check that both sums read the same plain, correction and partner words."""
    correction = high, 0
    sinks = uses[correction]
    if len(sinks) not in (1, 2):
        return "other"
    # Reversed branches may multiply an explicitly negated source but
    # read its original register with a negative sign at each addition.
    sign = 1
    if x not in sources[sinks[0]].values() and re.fullmatch(r"IADD3 R\d+, -R\d+, RZ, RZ", code[x[0]]):
        x, = sources[x[0]].values()
        sign = -1
    kind = "fused"
    if len(sinks) == 1:
        add, = sinks
        row = terms(code[add], sources[add])
        if row != {x: sign, correction: 1}:
            return "other"
        kind = "separate"
        x = add, 0
        sinks = uses[x]
    if len(sinks) != 2:
        return "other"
    a, b = (terms(code[pc], sources[pc]) for pc in sinks)
    if a.keys() != b.keys() or x not in a or len(a) != 2+(kind == "fused"):
        return "other"
    if kind == "fused" and (a[x] != sign*a[correction] or b[x] != sign*b[correction]):
        return "other"
    partner, = a.keys()-{x, correction}
    return kind if a[partner]*a[x] != b[partner]*b[x] else "other"


def unsigned_support(code, sources, uses, roots):
    """Verify high_unsigned(y,t) + (y>>31)*t + (t>>31)*y, with y a decode."""
    support = set()
    for pc, line in enumerate(code):
        if not line.startswith("IMAD.HI.U32 "):
            continue
        assert line.endswith(", c[0x2][0x0]")
        factors = set(sources[pc].values())
        y, = [v for v in factors if opcode(code[v[0]]) == "IMAD.HI"]
        t, = factors-{y}
        assert code[y[0]].endswith(", c[0x2][0x0]")
        modulus, = set(roots.values())
        assert modulus in sources[y[0]].values()

        add, = uses[pc, 0]
        row = terms(code[add], sources[add])
        assert row[pc, 0] == 1
        correction, = row.keys()-{(pc, 0)}
        last = correction[0]
        assert row[correction] == 1
        assert re.fullmatch(r"IMAD R\d+, R\d+, R\d+, R\d+", code[last])
        partial = sources[last][code[last].split(", ")[-1]]
        first = partial[0]
        assert re.fullmatch(r"IMAD R\d+, R\d+, R\d+, RZ", code[first])
        sign_t, = set(sources[last].values())-{partial, y}
        sign_y, = set(sources[first].values())-{t}
        for (shift, _), operand in ((sign_t, t), (sign_y, y)):
            assert re.fullmatch(r"SHF.R.S32.HI R\d+, RZ, 0x1f, R\d+", code[shift])
            assert set(sources[shift].values()) == {operand}
            support.add(shift)
        support.update((add, first, last))
    return support


def census(code):
    sources, uses = flow(code)
    stems = Counter()
    roots = constants(code, sources)
    for pc, line in enumerate(code):
        if not line.startswith("IMAD.HI ") or not line.endswith(", c[0x2][0x0]"):
            continue
        for low, word in sources[pc].values():
            if not code[low].startswith("IMAD ") or not code[low].endswith(", RZ"):
                continue
            assert word == 0
            (negate, limb), = set(sources[pc].values())-{(low, 0)}
            if limb == 1 and (negate, 0) in roots:
                # Deep root expansion multiplies by the low limb directly.
                continue
            assert re.fullmatch(r"IADD3 R\d+, -R\d+, RZ, RZ", code[negate])
            unit, = sources[negate].values()
            q = roots[unit]
            assert q in sources[low].values()
            x, = set(sources[low].values())-{q}
            stems[fusion(code, sources, uses, pc, x)] += 1
    return stems, unsigned_support(code, sources, uses, roots)


def audit(folder):
    first = instructions((folder/"assembly.txt").read_text(), False, kernel_count=8)
    assert first == instructions((folder/"second.txt").read_text(), True, kernel_count=8)
    timing = controls(folder, first)
    rounded = set(rounding_constants(folder))
    wrapping = "unit_slot" in (folder/"gfn_pair_transform.cuh").read_text()
    print(folder)
    for role, expected in (("columnsILb0", 32), ("columnsILb1", 32), ("6middle", 64)):
        symbol, = [name for name in first if role in name]
        assert symbol in rounded
        body = first[symbol]
        code = body[:body.index("EXIT")]
        ops = list(map(opcode, code))
        adjacent = Counter(timing[symbol][i][0] for i, op in enumerate(ops[:-1])
                           if op.startswith("IMAD.HI") and ops[i+1] in ("IMAD", "IMAD.HI", "IMAD.HI.U32"))
        negations = sum(bool(re.fullmatch(r"IADD3 R\d+, -R\d+, RZ, RZ", line)) for line in code)
        corrections, support = census(code)
        print(role, "sites to exit, explicit negations", len(code)+1, negations,
              "signed and unsigned high", ops.count("IMAD.HI"), ops.count("IMAD.HI.U32"),
              "unsigned support sites", len(support),
              "next multiply gap histogram", dict(adjacent), "corrections", dict(corrections))
        assert corrections.total() == (expected if wrapping else 0)
        assert not corrections["other"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assembly checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folders", nargs="+", type=Path)
    for directory in parser.parse_args().folders:
        audit(directory)
