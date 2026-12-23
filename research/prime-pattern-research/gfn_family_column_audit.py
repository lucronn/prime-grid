"""Compact sm_75 diagnostics for the K/D/S column kernels, also usable by the worker."""

from collections import Counter
from hashlib import sha256
from itertools import zip_longest
import re
from struct import unpack_from

from gfn_discovery_middle_reuse_sass import ROW


KEYS = {arm + multiplier for arm in "KDS" for multiplier in "13"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def opcode(line):
    return line.split()[int(line.startswith("@"))]


def difference(left, right):
    """PC in bytes. Each side contains SASS, both raw words and the issue and wait fields."""
    def side(row):
        if row is None:
            return None
        line, low, high = row
        word = int(high, 16)
        return [line, low, high, (word >> 41) & 15, (word >> 52) & 63]

    changes = []
    counts = Counter()
    for i, (a, b) in enumerate(zip_longest(left, right)):
        if a == b:
            continue
        changes.append([hex(i * 16), side(a), side(b)])
        if a is None or b is None:
            counts["unpaired"] += 1
        else:
            counts["text"] += a[0] != b[0]
            counts["low"] += a[1] != b[1]
            counts["high"] += a[2] != b[2]
            delta = int(a[2], 16) ^ int(b[2], 16)
            counts["stall"] += bool((delta >> 41) & 15)
            counts["wait"] += bool((delta >> 52) & 63)
    return dict(counts=dict(counts), changes=changes)


def successors(code, state):
    """Conservative direct control flow. Track the return PC of each leaf helper."""
    pc, link = state
    line = code[pc]
    op = opcode(line)
    predicated = line.startswith("@")
    if op in ("BRA", "BRA.U", "BRA.CONV", "BRA.DIV", "CALL.REL.NOINC"):
        address = int(line.split()[-1], 16)
        require(address % 16 == 0 and 0 <= address < 16 * len(code), "bad branch target")
        if op == "CALL.REL.NOINC":
            require(link is None, "nested call")
            yield address // 16, pc + 1
        else:
            yield address // 16, link
        if not predicated and op not in ("BRA.CONV", "BRA.DIV"):
            return
    elif op == "RET.REL.NODEC":
        require(link is not None and line.endswith(" 0x0"), "bad helper return")
        yield link, None
        if not predicated:
            return
    elif op in ("EXIT", "BPT.TRAP"):
        if not predicated:
            return
    elif op.startswith(("BRA", "BRX", "JMP", "CALL", "RET", "JMX", "BREAK")):
        raise ValueError("unhandled control flow " + line)
    # BSSY declares a reconvergence point. BSYNC resumes at its successor.
    require(pc + 1 < len(code), "fallthrough past end")
    yield pc + 1, link


def staged(rows):
    """Separate static addresses from paths, including out-of-line preload blocks."""
    code = [row[0] for row in rows]
    barriers = [i for i, line in enumerate(code) if line == "BAR.SYNC 0x0"]
    require(barriers, "missing block barrier")
    loads = {i for i, line in enumerate(code) if opcode(line) == "LDG.E.U8.SYS"}
    before, after = set(), set()
    paths = []
    pending = [((0, None), ())]
    resume = []
    while pending:
        state, path = pending.pop()
        pc, link = state
        require(pc not in path and len(path) < 512 and len(paths) < 128, "unexpected preload flow")
        if pc in barriers:
            resume.append((pc + 1, link))
            paths.append(dict(barrier=hex(16*pc), bytes=[hex(16*i) for i in path if i in loads]))
            continue
        require(opcode(code[pc]) not in ("EXIT", "BPT.TRAP", "BAR.SYNC"), "escaped preload")
        before.add(pc)
        pending.extend((target, path + (pc,)) for target in successors(code, state))
    seen = set()
    while resume:
        state = resume.pop()
        if state in seen:
            continue
        seen.add(state)
        after.add(state[0])
        resume.extend(successors(code, state))
    require(paths and any(opcode(code[i]) == "EXIT" for i in after), "missing pipeline exit")
    require(not (before & after & loads), "byte load crosses phases")
    require(loads <= before | after, "unreachable byte load")

    def region(sites):
        ops = Counter(opcode(code[i]) for i in sites)
        return dict(memory={op: n for op, n in sorted(ops.items())
                            if op.startswith(("LDG", "STG", "LDS", "STS", "LDC", "ULDC"))},
                    bytes=[[hex(16*i), code[i]] for i in sorted(sites & loads)])

    return dict(first_barrier=hex(16*barriers[0]),
                before_pc=sum(i < barriers[0] for i in loads),
                after_pc=sum(i > barriers[0] for i in loads),
                prologue=region(before), after=region(after), paths=paths,
                preload=[[hex(16*i), code[i]] for i in sorted(before)])


def audit(listing):
    """Return JSON data for six complete cuobjdump --dump-sass pipelines."""
    from gfn_family_column_t4 import identify, native

    profiles = native(listing)  # Checks sm_75 flags, row count, uniqueness and contiguous PCs.
    require(set(profiles) == KEYS, "missing pipelines")
    kernels = {}
    for block in listing.split("Function : ")[1:]:
        symbol = block.partition("\n")[0].strip()
        if "pipeline" in symbol:
            kernels[identify(symbol)] = [(text.strip(), low, high) for _, text, low, high in ROW.findall(block)]
    references = {}
    for key, rows in kernels.items():
        refs = Counter(re.findall(r"c\[0x2\]\[([^]]+)\]", "\n".join(r[0] for r in rows)))
        dispatch = [[hex(16*i), row[0]] for i, row in enumerate(rows) if "c[0x3]" in row[0]]
        references[key] = dict(constant2=dict(refs), dispatch=dispatch)
    return dict(digest={k: p["digest"] for k, p in profiles.items()}, references=references,
                diff={a: difference(kernels["K"+a], kernels["D"+a]) for a in "13"},
                staged={k: staged(kernels[k]) for k in ("S1", "S3")})


def _sections(image, keys, profiles, dispatch=None):
    """Read linked little-endian CUDA ELF64 constant2 and its associated .text."""
    from gfn_family_column_t4 import identify

    require(len(image) >= 64 and image[:7] == b"\x7fELF\x02\x01\x01" and
            unpack_from("<H", image, 18)[0] == 190, "not a CUDA cubin")
    table, = unpack_from("<Q", image, 40)
    stride, count, names = unpack_from("<HHH", image, 58)
    require(stride == 64 and 0 < names < count and table + stride * count <= len(image),
            "invalid section table")
    sections = [unpack_from("<IIQQQQIIQQ", image, table + i*stride) for i in range(count)]

    def content(section, kind):
        _, actual, _, _, offset, size = section[:6]
        require(actual == kind and size and offset + size <= len(image), "invalid ELF section")
        return image[offset:offset+size]

    strings = content(sections[names], 3)
    labels = []
    for section in sections:
        start = section[0]
        end = strings.find(b"\0", start)
        require(end >= start, "invalid section name")
        labels.append(strings[start:end].decode("ascii"))
    if dispatch is not None:
        require(labels.count(".nv.constant3") == 1, "missing dispatch table")
        require(content(sections[labels.index(".nv.constant3")], 1) == dispatch,
                "wrong dispatch image")
    result = {}
    for name, section in zip(labels, sections):
        if not name.startswith(".nv.constant2.") or "pipeline" not in name:
            continue
        symbol = name.removeprefix(".nv.constant2.")
        key = identify(symbol)
        index = section[7]
        require(key not in result and index < count and labels[index] == ".text." + symbol,
                "wrong constant2 owner")
        code = content(sections[index], 1)
        if profiles is not None:
            require(sha256(code).hexdigest() == profiles[key]["digest"], "cubin/listing mismatch")
        data = content(section, 1)
        require(len(data) % 4 == 0, "malformed constant2")
        result[key] = data.hex()
    require(set(result) == keys, "missing constant2 sections")
    return result


def constants(cubin_bytes, profiles=None, *, dispatch=None):
    """Return exact section bytes in file order. Pass native(listing) to bind all six code images."""
    return _sections(cubin_bytes, KEYS, profiles, dispatch)


def _synthetic(listing):
    """Parser fixtures only. Modified mnemonics and encoding words are independent."""
    from gfn_family_column_t4 import identify

    result = []
    for block in listing.split("Function : ")[1:]:
        name = block.partition("\n")[0].strip()
        if "pipeline" not in name:
            continue
        mult = identify(name)[1]
        original = [(asm.strip(), lo, hi) for _, asm, lo, hi in ROW.findall(block)]
        for arm, prefix in (("D", "8remapped"), ("K", ""), ("S", "8resident")):
            symbol = name.replace("8pipeline", prefix + "8pipeline")
            result.append('Function : ' + symbol + '\n.headerflags @"EF_CUDA_SM75 fixture"\n')
            rows = original.copy()
            if arm == "K":
                text, low, high = original[0x50]
                assert text == "LDC R6, c[0x3][R6]"
                rows[0x50] = ("LDC R6, c[0x3][R6+0x5f00]", f"{int(low, 16) ^ 1:016x}", high)
                text, low, high = original[1]
                rows[1] = (text, low, f"{int(high, 16) ^ (1 << 41) ^ (1 << 52):016x}")
            if arm == "S":
                # Both fixtures have a skip path and 16 preload byte loads. Put
                # one copy out of line after the entire original epoch body.
                def fake(text):
                    return (text, "0"*16, "0"*16)

                preload = [fake(f"LDG.E.U8.SYS R{i}, [R32+{hex(i)}]") for i in range(16)]
                gate = fake("BAR.SYNC 0x0")
                if mult == "1":
                    rows[0] = fake("@P0 BRA " + hex(16*len(rows)))
                    rows[1] = gate
                    rows.extend(preload + [fake("BRA 0x10")])
                else:
                    tail = [r for r in original if opcode(r[0]) == "LDG.E.U8.SYS"]
                    rows = [fake("@P0 BRA 0x110")] + preload + [gate] + tail + [fake("EXIT")]
            for i, (text, low, high) in enumerate(rows):
                result.append(f"/*{16*i:04x}*/ {text} ; /* 0x{low} */\n/* 0x{high} */\n")
    return "".join(result)


def selftest(folder):
    import json
    from gfn_family_column_t4 import ARCHIVED, native

    listing = (folder / "assembly.txt").read_text()
    cubin = (folder / "square.cubin").read_bytes()
    profiles = native(listing)
    assert {k: p["digest"] for k, p in profiles.items()} == ARCHIVED
    original = _sections(cubin, set(ARCHIVED), profiles)
    assert original == {"K1": "0000008000000000", "K3": "0000008000000000"}
    print("Archived K digests matched, constant2", original)

    sample = _synthetic(listing)
    result = audit(sample)
    for a in "13":
        assert result["digest"]["D"+a] == ARCHIVED["K"+a]
        comparison = result["diff"][a]
        assert [row[0] for row in comparison["changes"]] == ["0x10", "0x500"]
        assert comparison["counts"] == dict(text=1, low=1, high=1, stall=1, wait=1)
        phase = result["staged"]["S"+a]
        assert (phase["before_pc"], phase["after_pc"]) == ((0, 20) if a == "1" else (16, 4))
        assert len(phase["prologue"]["bytes"]) == 16 and len(phase["after"]["bytes"]) == 4
        assert sorted(len(p["bytes"]) for p in phase["paths"]) == [0, 16]
    print("Synthetic diffs, inline and outlined byte sites passed, JSON bytes",
          len(json.dumps(result, separators=(",", ":"))))

    def reject(check, message):
        try:
            check()
        except ValueError as error:
            assert message in str(error), str(error)
            return
        raise AssertionError("accepted " + message)

    reject(lambda: audit(listing), "missing pipelines")
    reject(lambda: audit(sample + sample), "invalid function listing")
    reject(lambda: audit(sample.replace("/*0010*/", "/*0020*/", 1)), "noncontiguous")
    reject(lambda: audit(sample.replace("SM75", "SM80", 1)), "invalid function listing")
    reject(lambda: audit(sample.replace("@P0 BRA 0x110 ;", "@P0 BRA 0x111 ;")), "bad branch")
    reject(lambda: audit(sample.replace("@P0 BRA 0x110 ;", "@P0 BRA 0x0 ;")), "preload flow")
    reject(lambda: audit(sample.replace("@P0 BRA 0x110 ;", "BRA 0x110 ;")), "unreachable byte")
    reject(lambda: audit(sample.replace("@P0 BRA 0x110 ;", "@P0 EXIT ;")), "escaped preload")
    reject(lambda: constants(cubin), "missing constant2")
    reject(lambda: constants(cubin[:80]), "invalid section table")
    wrong = dict(profiles, K3={"digest": "0"*64})
    reject(lambda: _sections(cubin, set(ARCHIVED), wrong), "cubin/listing mismatch")
    print("Rejected eight malformed listings and three cubin controls")


if __name__ == "__main__":
    from argparse import ArgumentParser
    from pathlib import Path

    if not __debug__:
        raise RuntimeError("Enable the offline checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="K parity folder with square.cubin and assembly.txt")
    selftest(parser.parse_args().archive)
