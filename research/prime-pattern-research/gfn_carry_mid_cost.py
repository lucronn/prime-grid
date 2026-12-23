"""Independent Turing word and successful-poll trace for the centered middle."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from pathlib import Path
import re


WORD = re.compile(r"/\*([0-9a-f]+)\*/\s+([^;]+);\s+"
                  r"/\* 0x([0-9a-f]{16}) \*/\s+/\* 0x([0-9a-f]{16}) \*/")
MULTIPLY = ("IMAD", "IMAD.HI")
ROLES = ("carry", "forward", "inverse", "middle")


def kernels(folder):
    image = (folder/"square.cubin").read_bytes()
    assembly = (folder/"assembly.txt").read_text()
    assert re.search(r"\.target\s+sm_75\b", assembly)
    for block in assembly.split("Function : ")[1:]:
        name = block.split()[0]
        if "8pipeline" not in name and "6middle" not in name:
            continue
        rows = WORD.findall(block)
        assert all(int(row[0], 16) == i*16 for i, row in enumerate(rows))
        raw = b"".join(int(w, 16).to_bytes(8, "little") for row in rows for w in row[-2:])
        assert image.count(raw) == 1
        code = [" ".join(row[1].replace(".reuse", "").split()) for row in rows]
        controls = [int(row[3], 16) for row in rows]
        yield name, code, controls


def opcode(line):
    return line.split()[int(line.startswith("@"))]


def target(line):
    return int(line.split()[-1], 16)//16


def guarded(code, start, stop):
    return [i for i in range(start, stop) if code[i].startswith("@") and opcode(code[i]) == "BRA"]


def span(a, b, count):
    return Counter(dict.fromkeys(range(a, b), count))


def omit(code, pc, count):
    end = target(code[pc])
    assert pc < end
    return span(pc+1, end, count)


def middle(code):
    """Six fields take the high branch, five take its shorter alternative."""
    stop = code.index("EXIT")
    branch, = guarded(code, 0, stop)
    test, = [s for s in code[:branch] if "4108000" in s]
    assert test.startswith("ISETP.GT.AND P0, PT,") and test.endswith(", 0x41080000, PT")
    assert code[branch].startswith("@P0 BRA ")
    jump = target(code[branch])-1
    assert code[jump].startswith("BRA ") and jump < target(code[jump]) < stop
    counts = span(0, stop+1, 11)
    counts.subtract(omit(code, branch, 6))
    counts.subtract(omit(code, jump, 5))
    return counts, 4096


def pipeline(code):
    """Subtract actual skipped spans from full loop and setup multiplicities."""
    exits = [i for i, line in enumerate(code) if opcode(line) == "EXIT"]
    assert len(exits) == 3
    columns = target(code[68])
    split, = guarded(code, columns, columns+16)
    for role, end, blocks, length in zip(ROLES[:3], exits, (32, 22, 22), (128, 128, 127)):
        back = next(i for i in range(end+1, end+5) if opcode(code[i]) == "BRA")
        start = target(code[back])
        # Omit the common grid barrier. The last iteration exits before the back edge.
        counts = span(0, 8, 16) + span(67, 69, 16) + span(start, back+1, length*16)
        counts.subtract(span(end+1, back+1, 16))
        if role == "carry":
            counts.update(span(69, start, 16))
            boot, _, boot_pass, first, _, first_pass, initialize, *_ = guarded(code, 69, start)
            for gate in (boot, first, initialize):
                counts.subtract(omit(code, gate, 15))
            for gate in (boot_pass, first_pass):
                counts.subtract(omit(code, gate, 1))
            for i in range(69, start):
                if opcode(code[i]) == "BRA.CONV":
                    counts.subtract(omit(code, i, 1))
            edge, other, _, passed = guarded(code, start, end)
            counts.subtract(omit(code, edge, 32))
            counts.subtract(omit(code, other, 126*15))
            counts.subtract(omit(code, passed, 126))
        else:
            counts.update(span(columns, start, 16))
            if role == "inverse":
                counts.subtract(omit(code, split, 16))
            guard, passed = guarded(code, start, end)
            leaders = 128 if role == "forward" else 124
            counts.subtract(omit(code, guard, length*16-leaders))
            counts.subtract(omit(code, passed, leaders))
        yield role, counts, blocks


def measure(code, controls, counts, repeats):
    h = Counter()
    for pc, copies in counts.items():
        assert copies >= 0
        if not copies:
            continue
        weight = copies*repeats
        word = controls[pc]
        distance, mask = (word >> 41) & 15, (word >> 52) & 63
        op = opcode(code[pc])
        h["visits"] += weight
        h["distance"] += distance*weight
        h["wait"] += bool(mask)*weight
        h["bits"] += mask.bit_count()*weight
        h["zero"] += (distance == 0)*weight
        h["count", op] += weight
        h["sum", op] += distance*weight
        if op not in MULTIPLY or opcode(code[pc+1]) not in MULTIPLY:
            continue
        # A multiply falls through. Every such neighbor must execute on that path.
        assert counts[pc+1] >= copies and not code[pc].startswith("@")
        if op == "IMAD":
            assert distance >= 2
            h["low"] += weight
        else:
            assert distance == 4
            h["high"] += weight
            if opcode(code[pc+1]) == "IMAD.HI":
                h["high_high"] += weight
                dest = code[pc].split()[1].rstrip(",")
                assert dest not in code[pc+1].replace(",", "").split()[2:]
    h["adjacent"] = h["low"] + 3*h["high"]
    h["rest"] = h["distance"] - h["visits"] - h["adjacent"]
    return h


def audit(folder):
    profiles = []
    centers = []
    for name, code, controls in kernels(folder):
        if "6middle" in name:
            centers.append(measure(code, controls, *middle(code)))
        else:
            profiles.append({role: measure(code, controls, hist, n)
                             for role, hist, n in pipeline(code)})
    assert len(profiles) == 2 and profiles[0] == profiles[1] and len(centers) == 1
    return dict(profiles[0], middle=centers[0])


def mix_effect(a, b):
    """Reprice both counts at either arm's per-role mean distance by exact opcode."""
    old_mean = new_mean = Fraction(0)
    for key in a.keys() | b.keys():
        if not isinstance(key, tuple) or key[0] != "count":
            continue
        _, op = key
        n, m = a[key], b[key]
        first = Fraction(a["sum", op], n) if n else Fraction(b["sum", op], m)
        second = Fraction(b["sum", op], m) if m else first
        old_mean += (m-n)*first
        new_mean += (m-n)*second
    return old_mean, new_mean


def compare(one, four):
    base, trial = audit(one/"control_one"), audit(one/"both_one")
    assert audit(four/"control_four") == base and audit(four/"both_four") == trial
    scores = [sum(arm.values(), Counter()) for arm in (base, trial)]
    assert [h["visits"] for h in scores] == [134_402_568, 130_031_784]
    assert [h["distance"] for h in scores] == [307_902_952, 321_721_512]
    print("Changes in visits, distance, waits, bits, low-first, high-first, adjacency, rest")
    keys = ("visits", "distance", "wait", "bits", "low", "high", "adjacent", "rest")
    for role in ROLES:
        a, b = base[role], trial[role]
        assert a["zero"] == b["zero"]
        print(role, *(b[k]-a[k] for k in keys))
    for h in scores:
        print("Totals", *(h[k] for k in keys), "high-high", h["high_high"])
    mixes = [mix_effect(base[r], trial[r]) for r in ROLES]
    print("Count effects at either arm's means", *(round(sum(x)) for x in zip(*mixes)))
    for op in MULTIPLY + ("LEA", "IADD3", "SHF.R.S32.HI"):
        print("Middle", op, *(trial["middle"][key, op]-base["middle"][key, op]
                              for key in ("count", "sum")))
    saved = scores[0]["visits"]-scores[1]["visits"]
    penalty = scores[1]["distance"]-scores[0]["distance"]
    threshold = Fraction(saved, saved+penalty)
    print("Crossover", threshold, float(threshold))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all binary checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("one", type=Path)
    parser.add_argument("four", type=Path)
    args = parser.parse_args()
    compare(args.one, args.four)
