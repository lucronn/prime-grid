"""Price linked SM75 compact carries on the 142-epoch B schedule.

Run with assertions enabled. ROOT holds 484/base, 484/short, etc. The
triples are warp instruction visits, encoded spacing and reached wait
masks per 1,584 steps. Grid waits include one successful poll. Scale
conversion is a separate charge. No static price measures device time.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import re

from gfn_discovery_compact_lift import ARMS, implementation, parity
from gfn_discovery_continuous_t4 import exponent as second_exponent
from gfn_discovery_joint_reference import exponent as first_exponent
from gfn_discovery_ordinary import plan as second_plan
from gfn_discovery_pivot_native import wait_range
from gfn_discovery_rotated_sass import exit_cost
from gfn_family_square_plain_cost import peaks
from gfn_fourth_link_cost import (
    BASE, EXPECTED, LENGTH, MAPPED_TABLE, MIDDLE_DIGEST, TABLE, base_resident,
    exterior, interval, native, opcode, paths, rows, standalone, tally, total,
)


CONTROLS = ("base", "short", "straight")
CORNERS = tuple(product((0, LENGTH-1), (1, 3)))
# Pin both dispatch slots and the three non-carry kernels to the archived B image.
TABLES = {
    TABLE: "9b2c052ade5245f82c7948b9485e07e95c068c08c0f0f58030a423b7fbe1fecc",
    MAPPED_TABLE: "02cb287f7e5040398be7777960796cd57fef19d6a520d50f3df33a1ba38465e2",
}
COLUMNS = {
    "I": "54aab221cfa576782a01cd4fa8dae00baddb0e8ea4afdbc608a6b085829c6769",
    "F": "fed2211b4274101bf432a489620b8a8f8a087236d3292d55997f744a2d63ce17",
}


@cache
def fixture(d):
    return {484: parity.plan, 538: second_plan}[d]()


def resident(folder, body, timing, counts, epochs):
    """Price the actual block assignment, replacing only the job sum for peaks."""
    charges, regular = base_resident(folder, body, timing, False)
    routes, _ = paths(body)
    for role in ("C", "skip", "seed"):
        ops = Counter(opcode(body[i]) for i in routes[role])
        assert ops["LDG.E.U8.SYS"] == (4 if role == "seed" else 2)
        assert ops["STG.E.U8.SYS"] == 1 and ops["STG.E.SYS"] == 11
        assert ops["BAR.SYNC"] == (role != "C")
        assert ops["SHFL.IDX"] == (7 if role == "seed" else 1)
    costs = {role: tally(route, timing) for role, route in routes.items()}
    assert regular == costs["C"] and costs.keys() == counts.keys()
    # A seed warp executes its special projection and then a regular carry.
    # The other 15 warps on this block skip the seed calculation.
    assert (counts["C"], counts["seed"], counts["skip"]) == (65024, 32, 480)
    weighted = total(*((n, costs[role]) for role, n in counts.items()))
    peak = []
    for metric in range(3):
        work, largest, _, _ = peaks(epochs, costs, costs, metric)
        assert work == weighted[metric] and work <= charges[metric]
        peak.append(charges[metric] - work + 40*largest)
    return charges, tuple(peak), regular


def profile(folder, d, generate=implementation):
    """Check the two disassemblies, ELF words, resources and both dispatch slots."""
    original = fixture(d)
    _, header, params = generate(original, folder.name)
    arithmetic = parity.arithmetic([q for q, *_ in original.fields])
    for name, source in ((parity.kernel.CARRY, header), (parity.kernel.PLAN, params),
                         ("gfn_oriented.cuh", arithmetic)):
        assert (folder/name).read_bytes() == source.encode(), (folder, name)
    for name, digest in TABLES.items():
        assert sha256((folder/name).read_bytes()).hexdigest() == digest
    code, times, hashes, (counts, active) = native(folder)
    blocks = rows((folder/MAPPED_TABLE).read_text())
    epochs = list(zip(*(r[:142] for r in blocks), strict=True))
    assert active == 78 and len(epochs) == 142
    data, peak = {}, {}
    for name, body in code.items():
        timing = times[name]
        if "middle" in name:
            assert hashes[name] == MIDDLE_DIGEST
            data["middle"] = standalone(body, timing, "middle", "reference")[:3]
        elif "columns" in name:
            direction = "I" if "ILb1" in name else "F"
            assert hashes[name] == COLUMNS[direction]
            data[direction] = exterior(body, timing)
        else:
            factor = re.search(r"ILi([13])E", name)[1]
            if "pipeline" in name:
                if d == 484 and folder.name == "base":
                    assert hashes[name] == EXPECTED["S"+factor]
                key = "resident"+factor
                data[key], peak[key], regular = resident(folder, body, timing, counts, epochs)
                print(d, folder.name, factor, "C", regular, "resident", data[key], "peak", peak[key])
            else:
                assert "direct_exit" in name
                # 8257 blocks, each with eight projection warps. Three
                # padded warps in the last block stop before emission.
                data["exit"+factor] = exit_cost(body, timing)[:3]
    assert set(data) == {"middle", "I", "F", "resident1", "resident3", "exit1", "exit3"}
    print(d, folder.name, "exits 1 and 3", data["exit1"], data["exit3"])
    return {"sum": data, "peak": data | peak}


def actual(d):
    """Return the interior tripling count and exit factor after the 28-step warmup."""
    prefix = first_exponent(fixture(d)) if d == 484 else second_exponent()
    bits = prefix[29:29+LENGTH]
    assert len(bits) == LENGTH and bits.count("1") == {484: 800, 538: 799}[d]
    return bits[:-1].count("1"), 1+2*int(bits[-1])


def scores(folder, d, word, generate=implementation):
    result = {}
    for mode, data in profile(folder, d, generate).items():
        corners = [interval(data, n, last) for n, last in CORNERS]
        mixed = interval(data, *word)
        # At fixed exit the cost is affine in the number of interior triplings.
        n, last = word
        lo, hi = (corners[CORNERS.index((k, last))] for k in (0, LENGTH-1))
        assert total((LENGTH-1-n, lo), (n, hi)) == total((LENGTH-1, mixed))
        if folder.name == "base" and d == 484 and mode == "sum":
            assert all(row == BASE for row in corners)
        if len(set(corners)) == 1:
            print(d, folder.name, mode, "mixed and all corners", mixed)
        else:
            print(d, folder.name, mode, "mixed", mixed, "corner totals", *corners)
        result[mode] = corners
    return result


def savings(old, new):
    """The ratio of two positive affine costs has its extrema at the endpoints."""
    ranges = []
    for metric in range(3):
        values = [Fraction(a[metric]-b[metric], a[metric]) for a, b in zip(old, new, strict=True)]
        lo, hi = min(values), max(values)
        text = f"{float(lo):+.6%}"
        if hi != lo:
            text += f"..{float(hi):+.6%}"
        ranges.append(text)
    return " ".join(ranges)


def compare(d, results):
    for name, trial in results.items():
        differences = []
        references = []
        for ref in CONTROLS:
            if ref == name:
                break
            if ref not in results:
                continue
            references.append(ref)
            old = results[ref]
            for mode in ("sum", "peak"):
                print(d, name, "vs", ref, mode, "saving", savings(old[mode], trial[mode]))
            for base, new in zip(old["sum"], trial["sum"], strict=True):
                differences.append(tuple(x-y for x, y in zip(base, new, strict=True)))
        if differences:
            # Intersect the strict inequalities on all words and controls.
            # The peak for a combined price would need fresh block maxima.
            wins = all(v > 0 and s > 0 for v, s, _ in differences)
            limits = wait_range((0, 0, 0), differences)
            print(d, name, "vs", *references, "lower summed visits and spacing", wins,
                  "strict spacing+wait crossover bounds", limits,
                  "wins at zero wait", all(s > 0 for _, s, _ in differences))


def main():
    if not __debug__:
        raise RuntimeError("Enable native checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--d", type=int, choices=(484, 538), nargs="+")
    cli.add_argument("--arms", choices=ARMS, default=ARMS, nargs="+",
                     help="Subset of builds, always including base")
    args = cli.parse_args()
    cases = args.d or [d for d in (484, 538) if (args.root/str(d)).is_dir()]
    if not cases:
        cli.error("Select --d for a single directory containing base and its alternatives")
    print("Visits, spacing, wait sites. One poll per handoff. Scale conversion charged separately.")
    print("Corners (interior triplings, exit)", CORNERS)
    for d in cases:
        root = args.root/str(d)
        if not root.is_dir() and len(cases) == 1:
            root = args.root
        word = actual(d)
        print(d, "first mixed word", word)
        results = {arm: scores(root/arm, d, word) for arm in dict.fromkeys(["base", *args.arms])}
        compare(d, results)


if __name__ == "__main__":
    main()
