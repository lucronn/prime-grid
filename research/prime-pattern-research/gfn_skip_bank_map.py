"""Compare emitted column addresses to wing tags and native sm_75 scratch operands."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import gfn_skip_wings_address as wings
from gfn_skip_weave_map import row_map


LANES = 512
WORDS = 8192
REGS = 16
PORTS = ("input", "store", "load", "output")


def extract(layout):
    """Compile the emitted lane helpers and lvalues with offset recording in place of data."""
    start = layout.index("PAIR_INLINE void ring_columns(")
    body = layout[start:layout.index("__global__ void __launch_bounds__(256,3) middle", start)]
    # Compare relative lane addresses. The separate global replay checks
    # the full narrow and wide origins for every tile and field.
    body = body.replace("const U outside = narrow+", "const int outside = ")
    body = body.replace("const U inside = wide+", "const int inside = ")
    vector = "TileWord* scratch" in body
    if vector:
        assert "struct alignas(16) TileWord {\n    S v[4];" in layout
        assert "static_assert(sizeof(TileWord)==16 && alignof(TileWord)==16);" in layout
    helper = "inner_lane" if vector else "inner_word"
    start = layout.index("PAIR_INLINE int "+helper+"(")
    end = layout.index("template<bool Inverse>\n__global__", start)
    helpers = ""
    for name in ("column_lane", "forward_mask", "second_mask", "inverse_mask"):
        part = layout[layout.index("PAIR_INLINE int "+name+"("):]
        helpers += part[:part.index("}")+1]+"\n"
    helpers += layout[start:end]
    declarations = []
    transfers = {}
    saved = {}
    inverse = False

    def component(index, cell):
        if not cell:
            return index
        selector = re.fullmatch(r"\.v\[(.*)\]", cell)
        assert selector
        return f"4*({index})+({selector[1]})"

    def put(port, reg, expr):
        key = (inverse and port in ("store", "load"), port, int(reg))
        assert key not in transfers
        transfers[key] = expr

    for line in map(str.strip, body.splitlines()):
        if line.startswith(("constexpr int ", "const int ", "const U* in", "U* out")):
            declarations.append(line.replace("threadIdx.x", "tid"))
        if line == "} else {":
            inverse = True
        if match := re.fullmatch(r"x\.r(\d+) = S\((in\d+\[.*\])\);", line):
            put("input", match[1], "&"+match[2]+"-src")
        elif match := re.fullmatch(r"(out\d+\[.*\]) = U\(x\.r(\d+)\);", line):
            put("output", match[2], "&"+match[1]+"-dst")
        elif match := re.fullmatch(r"scratch\[(.*?)\](.*?) = (.*);", line):
            index, cell, value = match.groups()
            src = "x" if inverse else "y"
            regs = re.findall(src+r"\.r(\d+)", value)
            if value.startswith("TileWord{{"):
                assert len(regs) == 4 and not cell
                for k, reg in enumerate(regs):
                    put("store", reg, f"4*({index})+{k}")
            else:
                reg, = regs
                put("store", reg, component(index, cell))
        elif match := re.fullmatch(r"const TileWord (v\d+) = scratch\[(.*)\];", line):
            saved[match[1]] = match[2]
        elif match := re.fullmatch(r"([xy])\.r(\d+) = scratch\[(.*?)\](.*);", line):
            assert match[1] == ("y" if inverse else "x")
            put("load", match[2], component(match[3], match[4]))
        elif match := re.fullmatch(r"y\.r(\d+) = (v\d+)\.v\[(\d)\];", line):
            put("load", match[1], f"4*({saved[match[2]]})+{match[3]}")
    assert body.count("__syncthreads();") == 2
    assert set(transfers) == {(inv, port, reg) for inv in (False, True) for reg in range(REGS)
                              for port in (("store", "load") if inv else PORTS)}
    code = [helpers, "template<bool Inverse> void replay(int tid) {",
            "constexpr bool Held=false; const U* src=image; U* dst=image;",
            *declarations, "int addr[4][16];"]
    for (inv, port, reg), expr in transfers.items():
        guard = f"if constexpr ({str(inv).lower()}==Inverse) " if port in ("store", "load") else ""
        code.append(f"{guard}addr[{PORTS.index(port)}][{reg}] = {expr};")
    code.extend(["std::fwrite(addr,sizeof(addr),1,stdout);", "}"])
    return vector, "\n".join(code)


def host(programs):
    lines = ["#include <cstdio>", "#define PAIR_INLINE inline",
             "using U = unsigned; static U image[1<<21];"]
    for i, program in enumerate(programs):
        lines.extend([f"namespace layout{i} {{", program, "}"])
    lines.append("int main() {")
    for i in range(len(programs)):
        for inverse in ("false", "true"):
            lines.append(f"for (int l=0; l<512; ++l) layout{i}::replay<{inverse}>(l);")
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"lanes.cpp"
        path.write_text("\n".join(lines+["}"]))
        exe = path.with_suffix("")
        subprocess.run(["clang++", "-std=c++20", "-O1", "-fsanitize=undefined",
                        "-fno-sanitize-recover=undefined", str(path), "-o", str(exe)], check=True)
        result = subprocess.check_output([str(exe)])
    return np.frombuffer(result, dtype=np.int32).reshape(len(programs), 2, LANES, 4, REGS)


def inner(lane, vector):
    if vector:
        flip = ((lane >> 3) ^ (lane >> 5)) & 1
        return lane ^ (40*flip)
    return lane


def requests(port, width):
    """Each instruction is one row of per-lane word starts."""
    arr = port.reshape(16, 32, REGS//width, width)
    assert np.all(arr[..., 0] % width == 0)
    assert np.array_equal(arr, arr[..., :1]+np.arange(width))
    return port[:, ::width].T


def banks(port, width):
    assert np.array_equal(np.sort(port.ravel()), np.arange(WORDS))
    starts = requests(port, width)
    waves = (starts[:, :, None]+np.arange(width)).reshape(-1, 32)
    assert len(waves) == 256 and np.all(np.sort(waves % 32) == np.arange(32))


def old_tags(inverse):
    outer, _ = wings.shared_pass(256)
    inside, _ = wings.shared_pass(16, forward=not inverse)
    return {outer[k]: inside[k] for k in outer}


def validate(data, vector):
    counts = Counter()
    for inverse, ports in enumerate(data):
        source, store, load, dest = ports.transpose(1, 0, 2)
        outside, inside = (load, store) if inverse else (store, load)
        banks(outside, 4 if vector else 1)
        banks(inside, 1)
        narrow, wide = (dest, source) if inverse else (source, dest)
        old = old_tags(inverse)
        moved = 0
        for (lane, reg), (logical, digit) in old.items():
            physical = inner(logical, vector)
            address = outside[lane, reg]
            assert address == inside[physical, digit]
            moved += physical//32 != lane//32
            if vector:
                counts["missed lane swap"] += address != inside[logical, digit]
                counts["vector component"] += outside[lane, reg^1] != address
            else:
                counts["parity bit"] += (address^16) != inside[physical, digit]
            other = data[1-inverse]
            wrong = other[physical, 1+inverse, digit] if vector else other[lane, 2-inverse, reg]
            counts["opposite mask"] += address != wrong
            h = (lane>>4)&1
            row = wings.outer(lane)//16+32*(reg^((5 if inverse else 2)*h))
            assert narrow[lane, reg] == row_map(row, 5)*32+lane%16
            assert wide[physical, digit] == (logical//16+32*digit)*4096+logical%16
        for half in (0, 16):
            for port, pitch in ((narrow, 32), (wide, 4096)):
                cells = requests(port, 1).reshape(-1, 32)+half
                assert len(np.unique(cells)) == WORDS
                assert np.all((cells%pitch)//16 == half//16)
                for div, total in ((8, 4), (32, 4 if vector and pitch == 4096 else 2)):
                    regions = np.sort(cells//div, axis=1)
                    assert np.all(np.count_nonzero(np.diff(regions), axis=1)+1 == total)
        assert moved == 7680
        print("Vector, inverse, cross-warp words", vector, inverse, moved)
    expected = {"missed lane swap": 8192, "vector component": 16384} if vector else {"parity bit": 16384}
    assert counts == {**expected, "opposite mask": 12288}
    print("Detected differences", {k: int(n) for k, n in counts.items()})


def evaluate(op, args):
    """Evaluate the unsigned instructions in the native lane-address dependency graph."""
    a, b, c = args[:3]
    if op == "LOP3.LUT":
        value = np.uint32(0)
        for i in range(8):
            if int(args[3]) & (1<<i):
                value = value | ((a if i&4 else ~a) & (b if i&2 else ~b) & (c if i&1 else ~c))
        return value
    if op in ("IMAD", "IMAD.IADD", "IMAD.SHL.U32"):
        return a*b+c
    if op == "IADD3":
        return a+b+c
    if op == "SHF.L.U32":
        assert c == 0
        return a << b
    if op == "SHF.R.U32.HI":
        assert a == 0
        return c >> b
    if op == "LEA":
        return (a << c)+b
    if op == "LEA.HI":
        assert c == 0
        return (a >> np.uint32(32-int(args[3])))+b
    if op == "PRMT":
        assert b == 0x2104
        return (a << np.uint32(8)) | (c & np.uint32(255))
    raise ValueError(f"unrecognized address operation {op}")


def producers(sequence):
    """Slice each shared address back to the thread index, using the pre-load base."""
    live = set()
    result = []
    for line, active in reversed(sequence):
        write = re.match(r"(?:@\S+ )?(\S+) (R\d+),", line)
        if write and write[1].startswith(("LD", "IMAD.WIDE")):
            first = int(write[2][1:])
            width = 4 if ".128" in write[1] else 2 if ".64" in write[1] or "WIDE" in write[1] else 1
            assert all(f"R{i}" not in live for i in range(first, first+width))
        if write and write[2] in live:
            assert not line.startswith(("@", "LD"))
            live.remove(write[2])
            live.update(re.findall(r"\bR\d+", line[write.end():]))
            result.append(line)
        if active and line.startswith(("LDS.", "STS")):
            live.add(re.search(r"\[(R\d+)", line)[1])
            result.append(line)
    assert not live
    return reversed(result)


def addresses(sequence):
    regs = {"RZ": np.uint32(0)}
    stores, loads = Counter(), Counter()
    for line in producers(sequence):
        op, rest = line.split(" ", 1)
        if op.startswith(("LDS.", "STS")):
            base, scale, offset = re.search(r"\[(R\d+)(?:\.X(\d+))?(?:\+(0x\w+))?\]", line).groups()
            byte = regs[base]*int(scale or 1)+int(offset or "0", 16)
            width = 4 if op.endswith(".128") else 1
            assert np.all(byte % (4*width) == 0) and np.max(byte) < 32768
            visits = stores if op.startswith("STS") else loads
            visits[width, (byte//4).astype(np.int32).tobytes()] += 1
            continue
        dst, *operands = rest.split(", ")
        if op == "S2R":
            assert operands == ["SR_TID.X"]
            regs[dst] = np.arange(LANES, dtype=np.uint32)
        else:
            args = [regs[x] if x.startswith("R") else np.uint32(int(x, 0))
                    for x in operands if x != "!PT"]
            regs[dst] = evaluate(op, args)
    return stores, loads


def native(code, data, vector):
    """Match reordered instructions by their full 512-lane byte address vectors."""
    from gfn_skip_counts import opcode
    from gfn_skip_slope_counts import target

    exits = [i for i, line in enumerate(code) if opcode(line) == "EXIT"]
    backs = [next(i for i in range(pc+1,pc+5) if opcode(code[i]) == "BRA") for pc in exits]
    _, forward, inverse = [target(code[i]) for i in backs]
    columns = backs[0]+1
    split, = [i for i in range(columns,columns+16) if opcode(code[i]) == "BRA"]
    assert target(code[split]) == backs[1]+1 and target(code[68]) == columns
    common = code[:8]+code[67:69]+code[columns:split+1]
    for inv, begin, end in ((True, split+1, forward), (False, forward, backs[1]),
                            (True, inverse, backs[2])):
        body = code[begin:end]
        first = next(i for i, line in enumerate(body) if line.startswith("STS"))
        last = max(i for i, line in enumerate(body) if line.startswith("LDS."))
        assert body[first:last].count("BAR.SYNC 0x0") == 1
        barrier = body.index("BAR.SYNC 0x0", first)
        assert all(i < barrier for i, line in enumerate(body) if line.startswith("STS"))
        assert all(i > barrier for i, line in enumerate(body) if line.startswith("LDS."))
        setup = common+code[backs[1]+1 if begin == inverse else split+1:begin]
        for _ in range(1 if begin == split+1 else 2):
            sequence = [(line, False) for line in setup]+[(line, True) for line in body]
            for port, found in enumerate(addresses(sequence), 1):
                width = 4 if vector and port == 1+inv else 1
                starts = requests(data[int(inv), :, port, :], width)
                assert found == Counter((width, row.tobytes()) for row in starts), (begin, port)
            setup += body


def audit(folders):
    from gfn_skip_counts import verified

    programs = {}
    layouts = {}
    for folder in folders:
        vector, program = extract((folder/"gfn_pair_transform.cuh").read_text())
        column = "TileWord column[2048]" if vector else "S column[8192]"
        assert column in (folder/"gfn_ring_kernel.cuh").read_text()
        assert programs.setdefault(vector, program) == program
        layouts[folder] = vector
    results = dict(zip(programs, host(programs.values()), strict=True))
    for vector, data in results.items():
        validate(data, vector)
    for folder, vector in layouts.items():
        pair = [code for name, code in verified(folder).items() if "pipeline" in name]
        assert len(pair) == 2
        for code in pair:
            native(code, results[vector], vector)
        print(folder.name, "matched compiled scratch addresses, held I, F and I, both multipliers")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable map assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folders", nargs="+", type=Path, help="compiled scalar or vector directories")
    audit(parser.parse_args().folders)
