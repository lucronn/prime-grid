"""Compile the packed transforms and carry probes for sm_75 without a GPU."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
from resource import RUSAGE_CHILDREN, getrusage
from time import monotonic

from gfn_direct_sass import command

HEADERS = ("gfn_discovery_float_pack.h", "gfn_discovery_float_ops.h",
           "gfn_discovery_float_transform.cuh")
PROBES = ("transform", "control484", "packed484", "control538", "packed538")


def transform():
    source = '#include <cuda_runtime.h>\n#include "gfn_discovery_float_transform.cuh"\n'
    source += "namespace float_ntt {\n"
    for small in ("false", "true"):
        for inverse in ("false", "true"):
            source += f"template __global__ void columns<{inverse},{small}>(Split,const Bank*);\n"
        for threads in (512, 768, 1024):
            source += f"template __global__ void middle<{small},{threads}>(Split,const Bank*);\n"
    return source+"}\n"


def stage(root):
    from gfn_discovery_float_carry_work import probe_source

    for probe in PROBES:
        folder = root/probe
        folder.mkdir(parents=True)
        if probe == "transform":
            source = transform()
            files = HEADERS
        else:
            packed = probe.startswith("packed")
            source = probe_source(folder, int(probe[-3:]), packed)
            files = HEADERS[:1] if packed else ()
        for header in files:
            (folder/header).write_bytes(Path(__file__).with_name(header).read_bytes())
        (folder/"square.cu").write_text(source)
    print("Input map", fingerprint(root))


def fingerprint(root, probes=PROBES):
    digest = sha256()
    for probe in probes:
        for f in sorted((root/probe).iterdir()):
            if f.suffix in (".cu", ".cuh", ".h"):
                digest.update(f"{probe}/{f.name} {sha256(f.read_bytes()).hexdigest()}\n".encode())
    return digest.hexdigest()


def build(root, toolkit, probes=PROBES):
    start = monotonic()
    tools = toolkit/"bin"
    assert "V13.0.88" in command(root, [tools/"nvcc", "--version"]).stdout
    assert command(root, ["g++-13", "-dumpfullversion"]).stdout.strip() == "13.3.0"
    print("Input map", fingerprint(root, probes))
    for probe in probes:
        folder = root/probe
        # Keep the explicit fused operations. Prevent all other contraction.
        flags = ["--fmad=false"] if probe == "transform" else []
        result = command(folder, [tools/"nvcc", "-ccbin", "g++-13", "-I.", "-std=c++17",
                                  "-O3", "-arch=sm_75", "-Xptxas=-v", *flags,
                                  "--cubin", "square.cu", "-o", "square.cubin"])
        (folder/"compiler.txt").write_text(result.stderr)
        for name, tool, flag in (("resource", "cuobjdump", "--dump-resource-usage"),
                                 ("assembly", "cuobjdump", "--dump-sass"),
                                 ("second", "nvdisasm", "--print-code")):
            output = command(folder, [tools/tool, flag, "square.cubin"])
            (folder/(name+".txt")).write_text(output.stdout)
        print(probe, sha256((folder/"square.cubin").read_bytes()).hexdigest())
    usage = getrusage(RUSAGE_CHILDREN)
    print("Guest build CPU s, elapsed s, peak KiB", usage.ru_utime+usage.ru_stime,
          monotonic()-start, usage.ru_maxrss)


def listing(folder, count):
    from gfn_skip_counts import instructions
    from gfn_skip_root_stalls import controls

    first = instructions((folder/"assembly.txt").read_text(), False, kernel_count=count)
    assert first == instructions((folder/"second.txt").read_text(), True, kernel_count=count)
    return first, controls(folder, first)


def work(lines):
    """Issued sites, FP32 arithmetic, integer ALU and its wide/high subset."""
    import numpy as np
    from gfn_skip_counts import opcode

    ops = Counter(map(opcode, lines))
    fp = sum(ops[op] for op in ("FADD", "FMUL", "FFMA"))
    integer = sum(n for op, n in ops.items()
                  if op.startswith(("IMAD", "IADD", "ISETP", "LOP3", "SHF.", "LEA", "PRMT", "SEL")))
    wide = sum(n for op, n in ops.items() if op.startswith(("IMAD.WIDE", "IMAD.HI")))
    return np.array([ops.total(), fp, integer, wide])


def resources(folder, name):
    data = (folder/"resource.txt").read_text()
    row = re.search(rf"Function {name}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:0", data)
    regs, stack, shared = map(int, row.groups())
    log = (folder/"compiler.txt").read_text()
    record, = [s for s in log.split("Compiling entry function '") if s.startswith(name+"'")]
    assert f"Used {regs} registers" in record and f"{stack} bytes stack frame" in record
    if stack == 0:
        assert "0 bytes spill stores, 0 bytes spill loads" in record
    return regs, stack, shared


def transforms(folder):
    from gfn_skip_counts import opcode

    bodies, schedules = listing(folder, 10)
    out = {}
    sectors = 0
    for name, code in bodies.items():
        regs, stack, shared = resources(folder, name)
        assert shared == 32768
        end = code.index("EXIT")+1
        assert code[end] == "BRA "+hex(16*end)
        ops = Counter(map(opcode, code[:end]))
        assert not any(op.startswith(("BRA", "CALL", "RET", "JMP", "BRX")) for op in ops)
        assert ops["LDG.E.U16.SYS"] == ops["LDG.E.S8.SYS"] == 16
        assert ops["STG.E.U16.SYS"] == ops["STG.E.U8.SYS"] == 16
        assert bool(stack) == any(op.startswith(("LDL", "STL")) for op in ops)
        # Two adjacent packet starts share a sector. The two scalar
        # terminal ratio loads each address four full sectors.
        reads = sum(n for op, n in ops.items() if op.startswith("LDG.")) - 32
        bits = re.findall(r"Lb([01])E", name)
        size = "S" if bits[-1] == "1" else "L"
        if "columns" in name:
            role = size+("I" if bits[0] == "1" else "F")
            assert regs <= 64 and not stack and ops["SHFL.BFLY"] == 8
            assert ops["BAR.SYNC"] == 1 and ops["LDG.E.128.CONSTANT.SYS"] == 15
            assert reads in (17, 18)
            sectors += 2*reads
        else:
            threads = int(re.search(r"Li(\d+)E", name)[1])
            role = size+str(threads)
            assert ops["STS.64"] == ops["LDS.U.64"] == 8
            assert ops["BAR.SYNC"] == 2 and reads == 35
            assert ops["LDG.E.CONSTANT.SYS"] == 2
            if threads == 768:
                assert regs <= 80 and not stack
                sectors += 2*(reads+6)
        out[role] = work(code[:end])
        spacing = sum(dist for dist, _ in schedules[name][:end])
        print(role, out[role], "registers, stack, static distance", regs, stack, spacing)
    assert len(out) == 10
    print("Packed root MiB including eight K fields", (sectors+8*(21+19+49))/8)
    return out


def carry_probe(folder, packed):
    """Trace converged active iterations. Include the last short iteration separately."""
    from gfn_discovery_direct_paths import target, visit
    from gfn_skip_counts import opcode

    bodies, _ = listing(folder, 2)
    result = []
    for name, code in bodies.items():
        regs, stack, shared = resources(folder, name)
        assert regs <= 64 and stack == 0 and shared == (13312 if packed else 12736)
        back, = [i for i, line in enumerate(code) if opcode(line) == "BRA.U"]
        start = target(code[back])
        last, = [i for i, line in enumerate(code[:back]) if opcode(line) == "EXIT"]
        assert code[last] == "@!P0 EXIT" and code[back].startswith("@!P0 BRA.U")
        forward = visit(code, start, last, [])+[last]
        tail = list(range(last+1, back+1))
        assert sum(opcode(code[i]) == "SHFL.IDX" for i in forward) == 1+packed
        skip, odd = [i for i, line in enumerate(code[:start])
                     if line.startswith("@") and opcode(line) == "BRA"]
        assert target(code[skip]) == target(code[odd]) and code[target(code[odd])] == "BSYNC B0"
        # Only the seed warps execute the odd-lane projection.
        cold = visit(code, 0, start, [skip])
        seed = visit(code, 0, start, [])
        assert sum(opcode(code[i]) == "SHFL.IDX" for i in seed) == 6+packed

        def tally(indices):
            return work(code[i] for i in indices)

        loop = tally(forward+tail)
        bootstrap = tally(cold)+(tally(seed)-tally(cold))*(1+packed)/16
        total = 65536*loop+512*(bootstrap-tally(tail))
        result.append((loop, bootstrap))
        print(folder.name, name.split("ILi")[1][0], "registers", regs, "loop", loop,
              "setup", bootstrap, "total", int(total[0]))
    assert all((a == b).all() for a, b in zip(*result, strict=True))
    return result[0]


def baseline(folder):
    from gfn_discovery_direct_paths import roles
    from gfn_discovery_middle_reuse_native import verify_module
    from gfn_discovery_middle_reuse_sass import SYMBOLS
    from gfn_discovery_shift_order import words, schedule

    print("K image", verify_module(folder))
    bodies, _ = listing(folder, 27)
    middle = bodies[SYMBOLS["K"]]
    table = {"M": work(middle[:middle.index("EXIT")+1])}
    for name, code in bodies.items():
        if "folded_ring8pipeline" not in name:
            continue
        for key, path in roles(code, False).items():
            value = work(code[i] for i in path)
            assert (table.setdefault(key, value) == value).all()
    table["B"] = (table["seed"]+15*table["skip"])/16
    epochs = words((folder/"gfn_aligned_octet_dispatch.inc").read_text())
    # Check the separately stored schedule against the linked constant data.
    from struct import pack
    data = b"".join(pack("<152I", *row, *([0]*10)) for row in zip(*epochs, strict=True))
    assert (folder/"square.cubin").read_bytes().count(data) == 2
    schedule(epochs)
    assert table["entry"][0] == 1423
    pairs = []
    for row in epochs:
        jobs = set()
        for word in row:
            tile = word >> 24
            upper = "idleC" if tile == 255 else "B" if tile == 0 else "C"
            jobs.add((("idleI", "F", "I")[word & 3], upper))
        pairs.append(jobs)
    print("K", {key: v.tolist() for key, v in table.items()})
    return table, pairs


def packed_epochs(plan):
    from gfn_discovery_float_pack import EPOCHS, verify

    start, inverse, forward, peak = plan()
    verify(start, inverse, forward)
    cols = [[] for _ in range(EPOCHS)]
    carries = [[] for _ in range(EPOCHS)]
    for direction, jobs in (("I", inverse), ("F", forward)):
        for (_, field), epoch in jobs.items():
            family = ("I", "I", "I", "I", "S", "L")[field//2]
            cols[epoch].append(direction if family == "I" else family+direction)
    for tile, epoch in start.items():
        carries[epoch].extend(["B" if tile%128 == 0 else "C"]*16)
    print(plan.__name__, "peak live half-fields", peak)
    return [(lower+["idleI"]*(40-len(lower)), upper+["idleC"]*(40-len(upper)))
            for lower, upper in zip(cols, carries, strict=True)]


def pressure(row, overlap):
    # Turing has four schedulers per SM, each issuing one instruction per
    # cycle, with 16 lanes per arithmetic pipe. Units are two issue slots.
    visits, fp, integer = row
    return max(visits/2, fp+integer-overlap*min(fp, integer))


def boundary(epochs, table, overlap):
    # A carry's physical slot is fixed. Assign columns to the occupied
    # slots first, from cheapest to most expensive under the current load.
    prices = {(x, y): pressure(table[x]+table[y], overlap)
              for x in ("I", "F", "SI", "SF", "LI", "LF", "idleI")
              for y in ("B", "C", "idleC")}
    total = 0
    for lower, upper in epochs:
        pending = list(lower)
        peak = 0
        for y in ("B", "C", "idleC"):
            if y in upper:
                pending.sort(key=lambda x: prices[x, y])
                n = upper.count(y)
                peak = max(peak, prices[pending[n-1], y])
                pending = pending[n:]
        assert not pending
        total += peak
    return total


def common_work(k, epochs):
    # At one successful poll the grid protocol executes 16 instructions
    # on all 32 warps and another 36 on the block leader. Both the common
    # prologue and these polls are issue-limited under this proxy.
    return k["entry"][0]+10*(epochs-142)+(epochs-1)*(32*16+36)/32


def control_boundary(k, pairs, overlap):
    return common_work(k, len(pairs))+sum(
        max(pressure(k[x]+k[y], overlap) for x, y in jobs) for jobs in pairs)


def estimate(k, pairs, packed, schedules, overlap):
    base = control_boundary(k, pairs, overlap)
    # One field is 4096 warps divided by 40 SMs and 16 warps per half-block.
    per_field = 4096/(40*16)
    one = pressure(k["M"], overlap)
    control = base+11*one*per_field
    costs = {}
    for small in range(9):
        for large in range(9-small):
            # Each group of 512 FP threads handles two rows. A 256-thread
            # subgroup reuses its scratch for successive integer rows.
            middle = (8-small-large)*one
            middle += pressure(2*packed["S768"]+small*k["M"], overlap)
            middle += pressure(2*packed["L768"]+large*k["M"], overlap)
            costs[small, large] = per_field*middle
    best = min(costs, key=costs.get)
    print("Overlap, K boundary, K total", overlap, base, control)
    print("Middle for 0..4 rows per pair", [round(float(costs[i, i]), 3) for i in range(5)])
    for label, epochs in schedules.items():
        front = common_work(k, len(epochs))+boundary(epochs, packed, overlap)
        total = front+costs[best]
        print(label, "boundary, rows, total, saving %", front, best, total,
              round(100*(1-total/control), 6))
        if label == "grouped" and best == (4, 4):
            # At least one of the 40 SMs must process 26 whole mixed
            # blocks. Favor the mixed layout by using its cheaper type.
            cheapest = min(pressure(2*packed[size]+4*k["M"], overlap)
                           for size in ("S768", "L768"))
            rounded = front+26*cheapest/2
            rounded_k = base+141*one/2  # ceil(11*512/40) integer blocks
            print("Whole-block K and optimistic mixed, saving %", rounded_k, rounded,
                  round(100*(1-rounded/rounded_k), 6))


def prices(table, wide_cost):
    """Try one and two integer units for wide and high products."""
    import numpy as np

    return {key: np.array([v, f, i+(wide_cost-1)*w]) for key, (v, f, i, w) in table.items()}


def audit(root, reference):
    from gfn_discovery_float_group import grouped
    from gfn_discovery_float_pack import dispatch

    assert fingerprint(root) == "bd98e979128a403f54dce476980b71f3fcb935eabda3c74caf819b785aacbbbb"
    k, pairs = baseline(reference)
    packed = k | transforms(root/"transform")
    for d in (484, 538):
        old, old_setup = carry_probe(root/f"control{d}", False)
        new, new_setup = carry_probe(root/f"packed{d}", True)
        # Transfer only the matched difference to the linked K paths.
        trial = k["C"]+new-old
        bootstrap = k["B"]+new-old+new_setup-old_setup
        if d == 484:
            packed.update(C=trial, B=bootstrap)
        assert (packed["C"] == trial).all() and (packed["B"] == bootstrap).all()
    print("Estimated C and B", packed["C"], packed["B"])
    schedules = {fn.__name__: packed_epochs(fn) for fn in (dispatch, grouped)}
    for wide_cost in (1, 2):
        print("Wide/high weight", wide_cost)
        control = prices(k, wide_cost)
        trial = prices(packed, wide_cost)
        for overlap in (1, .98, .9, 0):
            estimate(control, pairs, trial, schedules, overlap)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable native and disassembly checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "audit"))
    cli.add_argument("folder", type=Path)
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    cli.add_argument("--reference", type=Path)
    args = cli.parse_args()
    if args.action == "stage":
        stage(args.folder)
    elif args.action == "build":
        build(args.folder.resolve(), args.toolkit.resolve())
    else:
        if args.reference is None:
            cli.error("supply the archived K/N/B directory with --reference")
        audit(args.folder, args.reference)
