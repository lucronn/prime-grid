"""Reconstruct the active T4 paths and scratch addresses for each column variant."""

from collections import Counter
from hashlib import sha256
import re
from struct import pack
from unittest.mock import patch

import numpy as np

from gfn_discovery_direct_paths import target, visit
from gfn_family_column_audit import _sections
from gfn_family_column_connected import EXPECTED
from gfn_family_column_pairs import CASES, MODES, address
import gfn_family_column_t4 as pilot
from gfn_skip_bank_map import evaluate, producers
from gfn_skip_counts import instructions, opcode
from gfn_skip_root_stalls import controls


def identify(symbol):
    stem, tail = symbol.split("8pipelineILi")
    assert tail[0] in "13" and tail[1:] == "EEEvPjPKN16folded_transform4BankEPKtPKhPh"
    return {"_ZN11folded_ring": "K", "_ZN8resident": "S"}[stem] + tail[0]


def verify(folder, *, resident_constant="38610000000000000000008000000000",
           control_constant="0000008000000000"):
    image = (folder/"square.cubin").read_bytes()
    text = (folder/"assembly.txt").read_text()
    code = instructions(text, False, kernel_count=4)
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=4)
    timings = controls(folder, code)
    dispatch = bytearray()
    for name in ("gfn_aligned_octet_dispatch.inc", "gfn_family_column.inc"):
        rows = re.findall(r"\{([\d, ]+)\}", (folder/name).read_text())
        assert len(rows) == 40
        for row in rows:
            words = list(map(int, row.split(",")))
            assert len(words) in (142, 143, 152)
            dispatch.extend(pack("<152I", *words, *([0]*(152-len(words)))))
    with patch.object(pilot, "identify", identify):
        profiles = pilot.native(text)
        constants = _sections(image, set(EXPECTED), profiles, dispatch=bytes(dispatch))
    assert set(profiles) == set(EXPECTED)
    resources = (folder/"resource.txt").read_text()
    log = (folder/"compiler.txt").read_text()
    assert "48640 bytes cmem[3]" in log
    registers = {}
    for symbol in code:
        role = identify(symbol)
        match = re.search(rf"Function {symbol}:\s+REG:(\d+) STACK:0 SHARED:0 LOCAL:0\b", resources)
        assert match, (folder, symbol)
        registers[role] = int(match[1])
        entry, = [s for s in log.split("Compiling entry function '") if s.startswith(symbol+"' for 'sm_75'")]
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in entry
        assert f"Used {registers[role]} registers" in entry and registers[role] <= 64
        assert constants[role] == (control_constant if role[0] == "K" else resident_constant)
    return profiles, registers, code, timings


def paths(code):
    # Find the selector load in the second constant table. Follow converged warp paths.
    ldc, = [i for i, line in enumerate(code) if line.startswith("LDC ") and "+0x5f00]" in line]
    d = ldc+1
    entry, = [i for i in range(d-12, d) if code[i].startswith("BSSY B0,")]
    branches = [i for i in range(d) if code[i].startswith("BAR.SYNC 0x0")]
    start = branches[-1]+1
    assert start <= entry and code[d].startswith("@!P0 BRA ")
    end = target(code[d+2])
    assert code[end] == "BSYNC B0" and opcode(code[end+3]) == "EXIT"
    assert "0x8e" in code[end+2] and opcode(code[end+8]) == "BRA.U"
    column = target(code[d])
    tests = [i for i in range(column, column+16) if opcode(code[i]) == "BRA"]
    first, second = tests
    assert code[first].startswith("@!P0 ") and code[second].startswith("@P0 ")
    assert "0x1, PT" in "\n".join(code[column:first]) and "0x2, PT" in code[second-1]
    assert target(code[second]) == end
    seed, skip = d+7, d+12
    assert code[target(code[seed])] == "BSYNC B1" and code[target(code[skip])] == "BSYNC B2"
    route = {"I": [d], "F": [d, first], "C": [seed], "seed": [], "skip": [skip],
             "idleI": [d, second], "idleC": [d+2]}
    result = {key: visit(code, start, end+1, jumps) for key, jumps in route.items()}
    for key in ("I", "F"):
        seq = [code[i] for i in result[key]]
        counts = Counter(opcode(s) for s in seq)
        assert counts["LDG.E.SYS"] == counts["STG.E.SYS"] == 16
        assert counts["SHFL.BFLY"] == 8 and counts["BAR.SYNC"] == 1
        barrier = seq.index("BAR.SYNC 0x1, 0x200")
        assert (next(i for i, s in enumerate(seq) if s.startswith("SHFL.")) < barrier) == (key == "F")
    return result, start


def scratch(code, start, body, mode, inverse):
    # Twin roots use 128-bit loads. Smaller roots have high literal offsets.
    # Trace the low shared accesses all the way back to the hardware thread ID.
    barrier = next(i for i in body if code[i] == "BAR.SYNC 0x1, 0x200")
    header = next(i for i, line in enumerate(code) if line == "BAR.SYNC 0x0")
    setup = [code[0], code[1], *code[header+1:target(code[body[-1]+8])]]
    assert setup[1].endswith("SR_TID.X") and start == min(body)
    sequence = [(s, False) for s in setup]
    for i in body:
        s = code[i]
        shared = s.startswith(("STS", "LDS."))
        offset = re.search(r"\+(0x[0-9a-f]+)\]", s)
        active = shared and not s.startswith("LDS.U.128") and (not offset or int(offset[1], 16) < 32768)
        if active:
            assert s.startswith("STS") == (i < barrier)
        sequence.append((s, active))

    actual = scratch_addresses(sequence, 0, 512, 0, 32768)
    expected = Counter()
    for outer in (True, False):
        width = 2 if outer and mode in ("P", "L") else 1
        for i in range(0, 16, width):
            words = [address(mode, outer, inverse, lane, i) for lane in range(512)]
            expected[outer != inverse, width, pack("<512I", *words)] += 1
    assert actual == expected, (mode, inverse, len(actual), len(expected), len(actual-expected))
    return actual.total()


def scratch_addresses(sequence, first_lane, end_lane, start_byte, end_byte):
    """Evaluate the address-producing instructions for each physical lane."""
    regs = {"RZ": np.uint32(0)}
    actual = Counter()
    for line in producers(sequence):
        op, rest = line.split(" ", 1)
        if op.startswith(("LDS.", "STS")):
            base, scale, offset = re.search(r"\[(R\d+)(?:\.X(\d+))?(?:\+(0x\w+))?\]", line).groups()
            byte = regs[base]*int(scale or 1)+int(offset or "0", 16)
            width = 2 if op.endswith(".64") else 1
            assert not op.endswith(".128")
            assert np.all(byte % (4*width) == 0)
            assert np.min(byte) >= start_byte and int(np.max(byte)) + 4*width <= end_byte
            actual[op.startswith("STS"), width, (byte//4).astype(np.uint32).tobytes()] += 1
        else:
            dst, *operands = rest.split(", ")
            if op == "S2R":
                assert operands == ["SR_TID.X"]
                regs[dst] = np.arange(first_lane, end_lane, dtype=np.uint32)
                continue
            def value(s):
                if s.startswith("-R"):
                    return np.uint32(0)-regs[s[1:]]
                if s.startswith("R"):
                    return regs[s]
                return np.uint32(int(s, 0) % (1 << 32))
            args = [value(s) for s in operands if s != "!PT"]
            if op == "SHF.R.S32.HI":
                assert args[0] == 0
                regs[dst] = (args[2].view(np.int32) >> int(args[1])).view(np.uint32)
            elif op == "PRMT" and args[1] == 0x0004:
                # Byte 4 is the low byte of the high operand. Bytes 0 come from RZ.
                assert args[0] == 0
                regs[dst] = args[2] & np.uint32(255)
            else:
                regs[dst] = evaluate(op, args)
    return actual


def audit(root):
    checked = 0
    rows = {}
    digests = sha256()
    for case in CASES:
        for mode in MODES:
            folder = root/f"{case}_{mode}"
            profiles, regs, code, timing = verify(folder)
            for name in sorted(profiles):
                digests.update(bytes.fromhex(profiles[name]["digest"]))
            if mode == "S":
                baseline = profiles
                if case == "484":
                    assert all(baseline[name]["digest"] == digest for name, digest in EXPECTED.items())
            assert all(profiles[key] == baseline[key] for key in ("K1", "K3"))
            for symbol, lines in code.items():
                key = identify(symbol)
                if not key.startswith("S"):
                    continue
                times = timing[symbol]
                routes, start = paths(lines)
                metrics = {}
                for label, path in routes.items():
                    metrics[label] = (len(path), sum(times[i][0] for i in path),
                                      sum(bool(times[i][1]) for i in path))
                    if label in ("I", "F"):
                        checked += scratch(lines, start, path, mode, label == "I")
                total = tuple(x+y for x, y in zip(metrics["I"], metrics["F"], strict=True))
                rows[case, mode, key] = metrics
                if key == "S1":
                    print(folder.name, regs[key], metrics["I"], metrics["F"], total, "carry", metrics["C"])
    print("Text digest", digests.hexdigest())
    assert digests.hexdigest() == "8f62a2b4d08266920627978d4ffa75426ac7bcd6652274dcbfcbaad834c1373e"
    print("Native address vectors", checked, "lane starts", 512*checked)
    assert checked == 1344
    for case in CASES:
        reference = rows[case, "S", "S1"]
        eligible = {}
        for mode in MODES:
            metrics = rows[case, mode, "S1"]
            assert metrics == rows[case, mode, "S3"] == rows["484", mode, "S1"]
            delta = [sum(metrics[k][i]-reference[k][i] for k in "IF") for i in range(3)]
            if delta[0] < 0 and delta[2] <= 0 and all(metrics[k][1] <= reference[k][1] for k in "IF"):
                eligible[mode] = tuple(45056*x for x in delta)
        assert eligible == {"P": (-1802240, -4190208, -360448)}
        print(case, "eligible and per-square column deltas", eligible)

