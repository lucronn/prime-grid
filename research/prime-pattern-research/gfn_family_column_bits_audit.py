"""Check signed ties, compiled addresses and ordinary paths for the two bit choices."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import gcd
from pathlib import Path
import re

from gfn_family_column_bits import CASES, MODES, mapping, stage
from gfn_family_column_connected import EXPECTED
from gfn_family_column_pairs_audit import identify, paths, scratch, verify
from gfn_family_wide_native import column_paths
from gfn_skip_counts import opcode


def ties(folder, expected=12):
    """Recreate the first square root of -1 independently from each field."""
    source = (folder / "gfn_parity_oriented.cuh").read_text()
    primes = re.search(r"primes\[\] = \{([0-9, ]+)\}", source)[1]
    fields = [int(word) for word in primes.split(",")]
    assert len(set(fields)) == len(fields) == 11
    base = 1 << 32
    count = 0
    for q in fields:
        a = next(a for a in range(2, q) if pow(a, (q-1)//2, q) == q-1)
        value = pow(a, (q-1)//4, q)
        if value > q//2:
            value -= q
        quotient = (value*base + q//2)//q
        step = base // gcd(quotient, base)
        if step//2 >= q:
            continue
        for x in (step//2, -step//2):
            assert x*quotient % base == base//2
            high = (x*quotient + base//2)//base
            term = x*value - high*q
            flipped = -x*value - ((-x*quotient + base//2)//base)*q
            assert flipped == -term-q
            for sign in (-1, 1):
                folded = x*(sign*value) + high*(-sign*q)
                assert folded == sign*term
                # The inverse also reverses the input difference.
                assert (sign*x)*(sign*quotient) == x*quotient
                assert (sign*x)*(sign*value) - high*q == term
            count += 1
    assert count == expected
    print("Signed ties and detected wrong signs", count)


def addresses(lines, start, path, mode, inverse):
    seq = [lines[i] for i in path]
    ops = Counter(map(opcode, seq))
    assert ops["SEL"] == (24 if mode == "S" else 0)
    expected = 2 if mode == "S" else 17
    assert ops["LEA.HI.X"] == ops["LEA.HI.X.SX32"] == expected
    for op in ("LDG.E.SYS", "STG.E.SYS"):
        access = [s for s in seq if s.startswith(op)]
        outer = (op == "STG.E.SYS") == inverse
        if outer and mode != "S":
            assert all(re.search(r"\[R\d+\]", s) for s in access)
        else:
            locations = [re.search(r"\[(R\d+)(?:\+(0x\w+))?\]", s) for s in access]
            assert len({m[1] for m in locations}) == 1
            assert sorted(int(m[2] or "0", 16) for m in locations) == [4096*i for i in range(16)]

    return check_scratch(lines, start, path, mode, inverse, "S")


def check_scratch(lines, start, path, mode, inverse, layout):
    if mode == "R" and not inverse:
        # A scalar reload aliases the fourth word of the subsequent root vector.
        # Exclude this root only from the scratch slice, keeping it in the timing.
        scalar, = [i for i in path if re.fullmatch(r"LDS.U R\d+, \[R0\+0x4ec\]", lines[i])]
        vector, = [i for i in path if re.fullmatch(r"LDS.U.128 R\d+, \[R0\+0x4e0\]", lines[i])]
        assert path.index(scalar) < path.index(vector)
        between = path[path.index(scalar)+1:path.index(vector)]
        assert all(not re.search(r"\bR0\b", lines[i]) for i in between)
        path = [i for i in path if i != scalar]
    return scratch(lines, start, path, layout, inverse)


def audit(root):
    digest = sha256()
    checked = 0
    results = {}
    for case in CASES:
        for mode in MODES:
            profiles, registers, code, timings = verify(root / f"{case}_{mode}")
            for name in sorted(profiles):
                digest.update(bytes.fromhex(profiles[name]["digest"]))
            if mode == "S":
                control = profiles
                if case == "484":
                    assert all(control[key]["digest"] == value for key, value in EXPECTED.items())
            assert all(profiles[key] == control[key] for key in ("K1", "K3"))
            for symbol, lines in code.items():
                key = identify(symbol)
                if key.startswith("K"):
                    continue
                routes, start = paths(lines)
                assert list(column_paths(lines)) == [routes["I"], routes["F"]]
                times = timings[symbol]
                metrics = {}
                for label, path in routes.items():
                    metrics[label] = (len(path), sum(times[i][0] for i in path),
                                      sum(bool(times[i][1]) for i in path))
                    if label in ("I", "F"):
                        checked += addresses(lines, start, path, mode, label == "I")
                row = registers[key], metrics
                assert results.setdefault(mode, row) == row
    print("Native text digest", digest.hexdigest())
    assert digest.hexdigest() == "c639048eab236b3f0f4b0e0c664f9340f74e4609cff7239fdbfef98c99b45487"
    assert checked == 3*3*2*2*32
    print("Matched scratch word addresses", 512*checked)
    reference = results["S"][1]
    for mode, (registers, metrics) in results.items():
        assert all(metrics[k] == reference[k] for k in ("C", "seed", "skip", "idleI", "idleC"))
        delta = [sum(metrics[k][i]-reference[k][i] for k in "IF") for i in range(3)]
        print(mode, registers, metrics["I"], metrics["F"], "change per square",
              tuple(45056*x for x in delta))
        if mode != "S":
            assert delta[0] > 0 and all(metrics[k][1] > reference[k][1] for k in "IF")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    directory = parser.parse_args().root
    stage(directory, False)
    mapping()
    ties(directory / "484_S")
    audit(directory)
