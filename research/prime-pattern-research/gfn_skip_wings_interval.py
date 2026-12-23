"""Compare arithmetic warp visits on the two pinned T4 interval schedules.

Include the boundary columns, the final carry, idle column dispatch and the
extra role controls. Exclude common grid work, polling and launch overhead.
"""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

from gfn_direct_sass import path
import gfn_ring_sustained_replay as sustained
from gfn_skip_counts import CARRIES, COLUMNS, MIDDLE, TILES, instructions, opcode
from gfn_skip_interval_check import BODY_DIGESTS, compiled_groups
from gfn_skip_root_stalls import walk
from gfn_skip_slope_counts import target
from gfn_skip_wings_replay import KERNELS, parser
from gfn_t4 import sources
from gfn_warp_replay import source_manifest


ORIGINAL = ("_ZN4ring8pipeline", "_ZN14pair_transform10oct_detail", "_ZN9oct_carry5carry")
WINGS = ("_ZN9skip_ring8pipeline", "_ZN14skip_transform6detail", "_ZN10skip_carry5carry")


# Integrated builds also contain two ordinary exit carries outside the ring.
BOUNDARIES = {
    "one": ("ef70d038cf4ec1234e0d900292dec7613f61e5f83699227d280e20bdd44b575c",
            "d2c77a2df7ad1726892c33bb8801d2008e26e7ea3a340492f32532fdf61ea0e6"),
    "four": ("c06a22502875db6fdcd00b338cf75b4ee09c6c568e541af5bc79bb9190698eb5",
             "4446952652a8a902394884ea1652e8cc58ba6cf24684d1da3b7b874c71b61eb4"),
}


def group(text, prefixes):
    header, *blocks = text.split("Function : ")
    return instructions("Function : ".join([header, *(s for s in blocks if s.startswith(prefixes))]), False)


def pipeline(code, revised, alternate):
    """Walk one internal step, following the converged or helper arithmetic path."""
    entry = 88 if revised else 85
    assert all(opcode(code[entry+i]) == "BRA" for i in (0, 3, 5, 7))
    dispatch, end, carry, join = (target(code[entry+i]) for i in (0, 3, 5, 7))
    branches = [i for i in range(dispatch, dispatch+32) if opcode(code[i]) == "BRA"]
    inverse, held, leave = (target(code[i]) for i in branches)
    forward = branches[-1]+1
    assert entry+8 < join < carry < dispatch < forward < held < inverse < end == leave
    costs = Counter()
    for start, count in ((carry, CARRIES*TILES), (forward, COLUMNS*TILES),
                         (held, COLUMNS), (inverse, COLUMNS*(TILES-1))):
        pcs = walk(code, start, end, alternate)
        for pc in pcs:
            costs[opcode(code[pc])] += count

    # Four idle column epochs take the full forward dispatch.
    fees = [i-dispatch+1 for i in reversed(branches)]
    assert fees == [15, 13, 10]
    costs["dispatch"] = COLUMNS*((TILES+4)*fees[0]+fees[1]+(TILES-1)*fees[2])
    if revised:
        assert code[3] == "MOV R20, RZ"
        assert [opcode(code[i]) for i in (entry-2, entry-1, end)] == ["BMOV.32.CLEAR", "BSSY", "BSYNC"]
        costs["extra controls"] = (2*COLUMNS+CARRIES)*(1+3*(TILES+2))
    # The first warp in each carry block computes two lifts per row and
    # takes both sides of the odd-lane split. All carry warps join it.
    bootstrap = code[entry+8:join]
    fork, = [i for i, op in enumerate(bootstrap) if opcode(op) == "BRA.CONV"]
    stop = target(bootstrap[fork])-entry-8
    branch, = [s for s in bootstrap if opcode(s) == "BRA"]
    assert branch.startswith("@") and target(branch) == join
    assert sum(opcode(s) == "CALL.REL.NOINC" for s in bootstrap) == 1
    costs["bootstrap"] = (CARRIES//16)*(len(bootstrap)-(stop-fork-1)) + CARRIES*(carry-join)
    return costs


def arithmetic(text, names, alternate=False):
    revised = names == WINGS
    counts, edges = {}, {}
    singles = 0
    for key, code in group(text, names[:2]).items():
        if "pipeline" in key:
            multiplier = int(key.split("ILi")[1][0])
            counts[multiplier] = pipeline(code, revised, alternate)
        else:
            ops, loops, predicated = path(code[:code.index("EXIT")+1])
            if "6middle" in key:
                assert (ops.total(), len(loops), predicated) == ((1452, 0, 0) if revised else (2582, 4, 520))
                middle = ops
            else:
                assert not loops and not predicated
                singles += ops.total()
    for cost in counts.values():
        cost.update({op: MIDDLE*n for op, n in middle.items()})

    # In each 256-thread block two lanes read the preceding digits.
    # The final partial block has three warps with no output.
    full, tail = divmod(1 << 21, 254)
    launched = 8*(full+1)
    emitting = 8*full+(tail+2+31)//32
    assert launched-emitting == 3
    for key, code in group(text, names[1:]).items():
        if not key.startswith(names[2]):
            continue
        multiplier = int(key.split("ILb1ELi")[1][0])
        prefix, size = code.index("@P0 EXIT")+1, code.index("EXIT")+1
        assert not any(opcode(line).startswith(("BRA", "CALL", "JMP", "RET")) for line in code[:size])
        edges[multiplier] = MIDDLE*(singles+middle.total()) + launched*prefix + emitting*(size-prefix)
    assert counts.keys() == edges.keys() == {1, 3}
    return counts, edges


def interval(profile, bits):
    counts, edges = profile
    triples = bits[:-1].count("1")
    ones = len(bits)-1-triples
    return ones*counts[1].total()+triples*counts[3].total()+edges[1+2*int(bits[-1])]


def audit(folder):
    point = folder.name
    old = sustained.configuration(point)
    hashes, digest = source_manifest(old)
    assert digest in sustained.MANIFESTS[point]
    trial = parser.configuration(point)
    files = sources(folder, trial.files)
    bits = parser.check_sources(point, folder, files)
    for name in ("gfn_pair_transform.cuh", "gfn_oct_carry.cuh", "gfn_oct_plan.h", "gfn_ring_kernel.cuh"):
        assert hashes[name] == files[name]
    assert old.payload()["gfn_ring_segment.cuh"].strip() in (folder/"gfn_ring_segment.cuh").read_text()
    text = (folder/"assembly.txt").read_text()
    assert compiled_groups(text, ORIGINAL[:2]) == (BODY_DIGESTS[point][0], 11568)
    assert compiled_groups(text, WINGS[:2]) == KERNELS[point]
    original_edges, revised_edges = BOUNDARIES[point]
    assert compiled_groups(text, ORIGINAL[1:]) == (original_edges, 5136)
    assert compiled_groups(text, WINGS[1:]) == (revised_edges, 3992)
    control = arithmetic(text, ORIGINAL)
    direct = arithmetic(text, WINGS)
    fallback = arithmetic(text, WINGS, True)
    for name, (counts, edges) in (("original", control), ("revised", direct), ("helpers", fallback)):
        print(point, name, "internal, boundary, regular products and loads for x1 and x3")
        for multiplier in (1, 3):
            ops = counts[multiplier]
            products = sum(ops[op]+ops[op+".U32"] for op in ("IMAD", "IMAD.HI", "IMAD.WIDE"))
            loads = sum(n for op, n in ops.items() if op.startswith("LDG."))
            print(multiplier, ops.total(), edges[multiplier], products, loads)
    mixed = bits[29:1613]
    assert (mixed.count("1"), mixed[-1]) == {"one": (784, "1"), "four": (796, "0")}[point]
    for phase, sequence in (("mixed", mixed), ("plain", "0"*1537)):
        before, after, helpers = [interval(p, sequence) for p in (control, direct, fallback)]
        discounted = before-388*MIDDLE*len(sequence)
        assert after < helpers < discounted < before
        print(point, phase, "one interval", before, after, helpers,
              "savings %", *(round(100*(1-y/x), 6) for x, y in
                            ((before, after), (discounted, after), (discounted, helpers))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all native checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("workers", type=Path)
    args = cli.parse_args()
    for name in ("one", "four"):
        audit(args.workers/name)
