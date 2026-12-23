"""Compare the scaled raw worker directly with the original timed ring's source."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

import gfn_skip_held_replay as replay
import gfn_skip_held_sass as held
import gfn_skip_scale_edge_sass as edge
import gfn_skip_wings_interval as original
from gfn_skip_counts import CARRIES, MIDDLE, TILES, opcode
from gfn_skip_placement import savings
from gfn_skip_root_stalls import LOAD_BYTES, walk
from gfn_skip_slope_counts import target


def original_ring(code):
    """Walk the original ring including the loop, role and bootstrap decisions."""
    start = target(code[21])
    end = target(code[88])
    assert start == 84 and target(code[end+7]) == 20
    assert not any(opcode(s).startswith(("BRA", "CALL", "EXIT")) for s in code[:20])
    assert code[20] == "ISETP.NE.AND P0, PT, R3, RZ, PT"
    assert [opcode(s) for s in code[end:end+8]] == [
        "IADD3", "ISETP.GE.U32.AND", "EXIT", "VOTE.ANY", "YIELD", "VOTEU.ANY", "LOP3.LUT", "BRA.U"]
    assert code[end+1].endswith("0x82, PT")
    gates = tuple(i for i in range(start, end) if opcode(code[i]) == "BRA" and code[i].startswith("@"))
    assert gates == (85, 88, 90, 92, 245, 1279, 1282, 1284)
    assert target(code[92]) == target(code[245]) and target(code[1284]) == end

    # One converged startup warp per carry block performs the odd-lane work.
    # The other 15 warps jump directly to the two common barriers.
    def visit(role, epoch):
        inverse = role == "I"
        forward = role == "F"
        idle = epoch >= 127 if inverse else epoch == 1
        flags = (inverse or forward, epoch in (0, 129), epoch != 1, role != "B", False,
                 inverse and not idle, forward and epoch == 0, idle)
        route = code.copy()
        for pc, take in zip(gates, flags, strict=True):
            route[pc] = "BRA "+code[pc].split()[-1] if take else "NOP"
        pcs = walk(route, start, end, False)
        ops = Counter(opcode(code[i]) for i in pcs)
        column = (inverse or forward) and not idle
        carry = role in ("B", "C") and 1 <= epoch <= TILES
        assert ops["STG.E.SYS"] == 16*column+11*carry
        assert ops["BAR.SYNC"] == column+2*carry+(carry and epoch == 1)
        assert ops["SHFL.BFLY"] == 8*column
        return len(pcs), 0, 0

    # Initial instructions, two tests before grid.sync(), three at exit,
    # and the five-instruction back edge except after the final epoch.
    initial = 20+5*130+5*129
    return edge.wings_cost((initial, 0, 0), visit)


def control(text, revised_mix, arm="raw"):
    counts, edges = original.arithmetic(text, original.ORIGINAL)
    common = held.front.WARPS*(20+5*130+5*129+2*130)+CARRIES*(6+7+127*5)
    profiles = {}
    for name, code in original.group(text, original.ORIGINAL[:2]).items():
        if "pipeline" not in name:
            continue
        multiplier = int(name.split("ILi")[1][0])
        total, low, high, steady = original_ring(code)
        assert steady == (816, 823, 686)
        middle = MIDDLE*2582
        assert total+middle == counts[multiplier].total()+common
        profiles[multiplier, False] = total+middle, (low+middle, high+middle)
        # Both counters exclude the startup warp, dispatch, exit and grid work.
        ops = counts[multiplier]
        widths = {"LDS.U": 4, "LDS.U.64": 8, "LDS.U.128": 16}
        assert all(k in widths or k in LOAD_BYTES for k in ops if k.startswith("LD"))
        revised = revised_mix[multiplier]
        for key, sizes in (("bytes", LOAD_BYTES), ("shared read", widths)):
            old = 32*sum(ops[k]*n for k, n in sizes.items())
            print(multiplier, key, "MiB original,", arm, old/2**20, revised[key]/2**20)
        print(multiplier, "wide multiply-add visits original,", arm,
              ops["IMAD.WIDE"]+ops["IMAD.WIDE.U32"], revised["wide"])
    assert profiles[1, False] == profiles[3, False]
    return profiles, edges


def compare(workers, native, flat=False):
    arm = "flat" if flat else "raw"
    if flat:
        import gfn_skip_rotor_replay as rotor

        replay.audit(workers, native, reader=rotor.reader, kernels=rotor.KERNELS,
                     arm=arm, verifier=rotor.standalone)
    else:
        replay.audit(workers, native)
    for point in ("one", "four"):
        folder = native/(arm+"_"+point)
        revised, _ = held.audit(folder, arm)
        # Both layouts share the raw dispatch entry, middle and carry widths.
        revised_mix = held.both.regular_mix(folder, "raw")
        original_arm = control((workers/point/"assembly.txt").read_text(), revised_mix, arm)
        mixed = bin(held.front.top_bits(point))[2:][29:1613]
        assert (len(mixed), mixed.count("1"), mixed[-1]) == {
            "one": (1584, 784, "1"), "four": (1584, 796, "0")}[point]
        print(point, "original internal, extrema, exits", original_arm[0][1, False], original_arm[1])
        for phase, bits in (("mixed", mixed), ("plain", "0"*1537)):
            before, peaks = held.front.interval(original_arm, bits, False)
            direct, busy = held.front.interval(revised, bits, False)
            helpers, worst = held.front.interval(revised, bits, True)
            # Stress only the original middle, with 384 disabled moves and
            # four untaken loop branches priced at zero per warp per step.
            discount = 388*MIDDLE*len(bits)
            assert direct < helpers < before-discount
            assert max(worst) < min(peaks)-discount
            print(point, phase, "original, direct, helper visits", before, direct, helpers)
            print("direct and stressed aggregate %, direct and stressed adverse peak %",
                  *(round(x, 7) for x in (savings(before, direct), savings(before-discount, helpers),
                                          savings(min(peaks), max(busy)),
                                          savings(min(peaks)-discount, max(worst)))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native control checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("workers", type=Path)
    cli.add_argument("native", type=Path)
    cli.add_argument("--flat", action="store_true", help="audit the fixed-pitch four-slot worker")
    args = cli.parse_args()
    compare(args.workers, args.native, args.flat)
