"""Reconcile scaled cooperative and boundary sm_75 work at both radices."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import re

from gfn_direct_sass import build, command


PIN = "cb1dccb2e52becf287f98db84336758e2be6aec70d9eea2273562a7a7eb3f1bd"
EXIT = """#include <gfn_dither_carry.cuh>
using namespace dither_carry;
template void dither_carry::launch<true>(const U*,const uint8_t*,const uint16_t*,U*,uint8_t*,U);
"""


def compile_all(root, toolkit, *, expected=("scaled_four", "scaled_one", "wings_four", "wings_one")):
    """Only gfn_direct_sass and the staged sources are needed in the compiler guest."""
    arms = sorted(folder.name for folder in root.iterdir())
    assert arms == sorted(expected)
    build(root, toolkit, arms)
    for arm in arms:
        folder = root/arm
        (folder/"exit.cu").write_text(EXIT)
        result = command(folder, [str(toolkit/"bin/nvcc"), "-ccbin", "g++-13", "-std=c++17", "-I.",
                                  "-O3", "-arch=sm_75", "-Xptxas=-v", "--cubin", "exit.cu",
                                  "-o", "exit.cubin"])
        (folder/"exit_compiler.txt").write_text(result.stderr)
        for name, tool, flag in (("assembly", "cuobjdump", "--dump-sass"),
                                 ("second", "nvdisasm", "--print-code"),
                                 ("resource", "cuobjdump", "--dump-resource-usage")):
            result = command(folder, [str(toolkit/"bin"/tool), flag, "exit.cubin"])
            (folder/f"exit_{name}.txt").write_text(result.stdout)


def check_files(root):
    from gfn_skip_scale_native import fingerprint, sources, wings

    pin = sha256()
    for folder in sorted(root.iterdir()):
        arm, point = folder.name.split("_")
        data = sources(point) if arm == "scaled" else wings.sources("wings", point)
        assert all((folder/name).read_bytes() == body.encode() for name, body in data.items())
        assert (folder/"exit.cu").read_text() == EXIT
        values = [folder.name, fingerprint(data)]
        for name in ("square.cubin", "exit.cubin"):
            values.append(sha256((folder/name).read_bytes()).hexdigest())
        for value in values:
            pin.update((value+"\n").encode())
    assert pin.hexdigest() == PIN


def exits(folder, scaled):
    from gfn_skip_counts import instructions, opcode
    from gfn_skip_root_stalls import controls

    text = (folder/"exit_assembly.txt").read_text()
    kernels = instructions(text, False, kernel_count=2)
    assert kernels == instructions((folder/"exit_second.txt").read_text(), True, kernel_count=2)
    controls(folder, kernels, binary="exit.cubin", listing="exit_assembly.txt")
    log = (folder/"exit_compiler.txt").read_text()
    report = (folder/"exit_resource.txt").read_text()
    assert log.count("0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads") == 2
    full, partial = divmod(1 << 21, 254)
    launched = (full+1)*8
    emitting = full*8+(partial+2+31)//32
    assert launched-emitting == 3
    counts = {}
    for name, code in kernels.items():
        row = re.search(rf"Function {name}:\s+REG:(\d+) STACK:0 SHARED:(\d+) LOCAL:0", report)
        assert tuple(map(int, row.groups())) == ((61, 7168) if scaled else (60, 13312))
        a = int(name.split("ILb1ELi")[1][0])
        prefix, end = code.index("@P0 EXIT")+1, code.index("EXIT")+1
        assert not any(opcode(s).startswith(("BRA", "CALL", "RET", "JMP")) for s in code[:end])
        assert sum(opcode(s) == "BAR.SYNC" for s in code[:prefix]) == 2
        counts[a] = launched*prefix+emitting*(end-prefix)
    return counts


def ring_counts(code, scaled, fallback):
    """Return warp visits, role lengths, dispatch fees and first-warp work."""
    from gfn_skip_counts import CARRIES, COLUMNS, TILES, opcode
    from gfn_skip_divide8_sass import pipeline_columns
    from gfn_skip_root_stalls import walk
    from gfn_skip_slope_counts import target

    dispatch, end, carry, join = [target(code[i]) for i in (88, 91, 93, 95)]
    branches = [i for i in range(dispatch, dispatch+24) if opcode(code[i]) == "BRA"]
    inverse, held, leave = [target(code[i]) for i in branches]
    forward = branches[-1]+1
    assert 96 < join < carry < dispatch < forward < held < inverse < end == leave
    assert code[3] == ("MOV R41, RZ" if scaled else "MOV R20, RZ")
    assert [opcode(code[i]) for i in (86, 87, end)] == ["BMOV.32.CLEAR", "BSSY", "BSYNC"]
    fx, hx, ix = fees = tuple(i+1-dispatch for i in reversed(branches))
    assert fees == ((13, 11, 8) if scaled else (15, 13, 10))

    # Replace only the branch decision in the path walker. Each branch
    # still contributes its program counter, even when predicated off.
    route = code.copy()
    if scaled:
        assert pipeline_columns(code) == (688, 662, 650, 665)
        for i in (934, 2095, 2761):
            route[i] = "NOP"
    paths = [walk(route, pc, end, fallback) for pc in (carry, forward, held, inverse)]
    for i, path in enumerate(paths):
        ops = [opcode(code[pc]) for pc in path]
        assert ops.count("BAR.SYNC") == int(i != 0)
        assert ops.count("SHFL.IDX") == int(i == 0)
        assert ops.count("SHFL.BFLY") == (8 if i else 0)
        assert ops.count("STG.E.SYS") == (16 if i else 11)
    c, f, h, inv = map(len, paths)
    other = f
    if scaled:
        route[934] = "BRA 0x3c10"
        reduced = walk(route, forward, end, fallback)
        assert reduced == [i for i in paths[1] if not 935 <= i < 961]
        other = len(reduced)

    # Keep bootstrap converged in both cases, matching the earlier interval
    # comparison. Only regular-loop helpers vary. The 32 first warps take
    # both odd/even paths, then all 512 carry warps join at the barrier.
    boot = code[96:join]
    sync, = [i for i, op in enumerate(boot) if opcode(op) == "BRA.CONV"]
    fork, = [op for op in boot if opcode(op) == "BRA"]
    assert target(fork) == join and fork.startswith("@!")
    assert target(boot[sync]) == 96+sync+4 and opcode(boot[sync+3]) == "CALL.REL.NOINC"
    first = len(boot)-3
    shared = carry-join
    assert code[join:carry].count("BAR.SYNC 0x0") == 1
    total = CARRIES*(TILES*c+shared)+(CARRIES//16)*first
    total += 32*(6*f+5*other)*TILES+COLUMNS*(h+(TILES-1)*inv)
    total += COLUMNS*((TILES+4)*fx+hx+(TILES-1)*ix)
    total += (2*COLUMNS+CARRIES)*(1+3*(TILES+2))
    return total, (c, f, other, h, inv), fees, first, shared


@cache
def forward_caps():
    """All attainable maxima of S blocks per pair type, grouped by placement support."""
    from gfn_floor_placement import ROLES, assignments
    from gfn_skip_root_stalls import supports

    # To realize maxima, fill one instance of each type to its cap, then
    # distribute the remaining S blocks among the other instances. The
    # number of T blocks follows since every histogram has 22 F slots.
    choices = defaultdict(set)
    for row in assignments():
        types = tuple(pair for pair, n in zip(ROLES, row, strict=True) if n)
        counts = tuple(n for n in row if n)
        for caps in product(*(range(pair.count("F")+1) for pair in types)):
            capacity = sum(n*cap for n, cap in zip(counts, caps, strict=True))
            if sum(caps) <= 12 <= capacity:
                choices[types].add(caps)
    assert tuple(sorted(choices)) == supports()
    assert sum(map(len, choices.values())) == 1981
    return choices


@cache
def peaks(profile, *, forward_cut=0, free_carry=False):
    """Extremes of the sum of epoch peaks, retaining a fixed placement for all epochs."""
    from gfn_skip_placement import SMS, WARPS

    middle, (_, roles, fees, first, shared) = profile
    carry, large, small, held, inverse = roles
    fx, hx, ix = fees
    assert large >= small >= forward_cut >= 0
    if free_carry:
        carry = first = shared = 0
    i, f = inverse+ix, small+fx-forward_cut
    phases = [(1, i, held+hx, 0), (1, i, fx, carry+shared), (125, i, f, carry),
              (2, fx, f, carry), (1, fx, f, 0)]
    low, high = [], []
    for pairs, choices in forward_caps().items():
        totals = [middle]*len(choices)
        for epoch, (repeat, inv, front, body) in enumerate(phases):
            work = {key: WARPS*(v+3+int(epoch == 0))
                    for key, v in zip("IFC", (inv, front, body), strict=True)}
            if epoch == 1:
                work["C"] += first
            loads = [sum(work[r] for r in pair) for pair in pairs]
            extra = WARPS*(large-small) if epoch >= 2 else 0
            for k, caps in enumerate(choices):
                peak = max(base+n*extra for base, n in zip(loads, caps, strict=True))
                totals[k] += repeat*SMS*peak
        low.append(min(totals))
        high.append(max(totals))
    return low, high


def sensitivity(control, profile):
    """Test free carry, then reduce both forward paths equally with the real carry."""
    from gfn_skip_placement import savings

    free, _ = peaks(profile, free_carry=True)
    assert min(free) > max(control)
    print("Free carry, best fixed and reassigned %",
          round(max(map(savings, control, free)), 6), round(savings(max(control), min(free)), 6))

    # A cut only decreases work. Find the first strict win on any fixed
    # support, allowing the most favorable assignment of the 12 S blocks.
    def best(cut):
        low, _ = peaks(profile, forward_cut=cut)
        return max(map(savings, control, low))

    left, right = 0, 64
    assert best(left) < 0 < best(right)
    while right-left > 1:
        mid = (left+right)//2
        if best(mid) > 0:
            right = mid
        else:
            left = mid
    print("First uniform forward cut, best % before and after", right,
          round(best(left), 6), round(best(right), 6))


def audit(folder, scaled):
    from gfn_skip_counts import verified
    from gfn_skip_divide8_sass import GROUPS, PER_FIELD, trace
    from gfn_skip_root_stalls import controls
    from gfn_skip_wings_interval import pipeline

    kernels = verified(folder)
    controls(folder, kernels)
    transform = {}
    for name, code in kernels.items():
        if "pipeline" in name:
            continue
        phase = "middle" if "6middle" in name else ("inverse" if "ILb1E" in name else "forward")
        transform[phase] = sum(PER_FIELD*n*len(trace(code, phase, scaled, group=="S"))
                               for group, n in GROUPS.items())
    boundaries = {a: cost+sum(transform.values()) for a, cost in exits(folder, scaled).items()}
    profiles = {}
    for name, code in kernels.items():
        if "pipeline" not in name:
            continue
        a = int(name.split("ILi")[1][0])
        for fallback in (False, True):
            counts = ring_counts(code, scaled, fallback)
            if not scaled:
                assert counts[0] == pipeline(code, True, fallback).total()
            profiles[a, fallback] = transform["middle"], counts
            print(folder.name, a, "helpers" if fallback else "direct",
                  counts[1], "internal, boundary", transform["middle"]+counts[0], boundaries[a])
    assert boundaries.keys() == {1, 3}
    assert profiles.keys() == {(1, False), (1, True), (3, False), (3, True)}
    return profiles, boundaries


def compare(root):
    from gfn_grid_t4 import top_bits
    from gfn_skip_placement import savings

    check_files(root)
    for point in ("one", "four"):
        before, after = [audit(root/f"{arm}_{point}", arm == "scaled") for arm in ("wings", "scaled")]
        mixed = bin(top_bits(point))[2:][29:1613]
        assert (mixed.count("1"), mixed[-1]) == {"one": (784, "1"), "four": (796, "0")}[point]
        for fallback in (False, True):
            for a in (1, 3):
                control, upper = peaks(before[0][a, fallback])
                assert control == upper
                low, high = peaks(after[0][a, fallback])
                credible = sum(b < old for old, b in zip(control, high, strict=True))
                possible = sum(b < old for old, b in zip(control, low, strict=True))
                worst = min(map(savings, control, high))
                best = max(map(savings, control, low))
                reassigned = savings(max(control), min(low))
                print(point, a, "helpers", fallback, "fixed peak bounds %, wins guaranteed/possible",
                      round(worst, 6), round(best, 6), credible, possible,
                      "best reassigned %", round(reassigned, 6))
                if not fallback:
                    sensitivity(control, after[0][a, fallback])

        def price(arm, alternate, bits, extreme=None):
            profiles, boundaries = arm
            total = boundaries[1+2*int(bits[-1])]
            for a in (1, 3):
                profile = profiles[a, alternate]
                middle, counts = profile
                cost = middle+counts[0] if extreme is None else extreme(peaks(profile)[0])
                total += bits[:-1].count(str(a//2))*cost
            return total

        for phase, bits in (("mixed", mixed), ("plain", "0"*1537)):
            old, new, old_alt, new_alt = [price(arm, alt, bits)
                                         for alt in (False, True) for arm in (before, after)]
            assert new < old and new_alt < old_alt
            print(point, phase, "visits", old, new, "savings % direct, helpers and adverse",
                  *(round(savings(x, y), 7) for x, y in ((old,new),(old_alt,new_alt),(old,new_alt))))
            # The control has identical S and T paths. Allow each internal
            # launch its own worst control and best revised placement.
            limit = savings(price(before, False, bits, max), price(after, False, bits, min))
            assert limit < 0
            print(point, phase, "best direct interval peak % including boundary", round(limit, 7))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable compiled arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--build", type=Path, metavar="TOOLKIT")
    args = cli.parse_args()
    if args.build:
        compile_all(args.root, args.build)
    else:
        compare(args.root)
