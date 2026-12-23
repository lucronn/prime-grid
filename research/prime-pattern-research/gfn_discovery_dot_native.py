"""Stage and compare the unpaired and paired shifted carry in native sm_75 code."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re

from gfn_discovery_direct_native import compile_guest


PANELS = {"linear": ("linear_low", "linear_high"),
          "mixed": ("fixed_low", "outputs_low", "recovery_low"),
          "pairs": ("first_low", "last_low", "both_low")}
BINARIES = {
    "linear_low": "8f09dbed6eb45a680225da617db70af952a932a24ae2af32bec11c09a5094ec0",
    "linear_high": "e9a087224dd20ed03ccb4ed374bf6b2e19179dd7381efe00c991b10378665a91",
    "fixed_low": "f18eea9e58c93bb6aa3887ea3b45d1b256872536a2cf6683be7792df4ad833c1",
    "outputs_low": "6f19ebff2e720ebe26d9274958f97f94841bce5fa98aec9a29d65ab9306885dd",
    "recovery_low": "d912e6412478a2f214047ecfc35ea8148defeb5fa6f505b17c942be3689e441a",
    "first_low": "f3b8e0ed727b3dd2ae23c64c13fdba5a53e84453d815d2359432013d142b08cb",
    "last_low": "62afbca2660347fc51046dffd0ce4f944255d3f8a925c2a2f3869ae69ad372de",
    "both_low": "cd92325b669108ba5d7b51a30df8f5fc84326b8a2f9cb12dc43f6d1fc78a6a8f",
}


def sources(name):
    from gfn_discovery_direct_native import sources as original
    from gfn_discovery_dot import kernel, source

    arm, point = name.split("_")
    files = original("shift_"+point)
    files[kernel.CARRY] = source(files[kernel.CARRY], arm)
    return files


def stage(root, names):
    for name in names:
        folder = root/name
        folder.mkdir(parents=True)
        for filename, body in sources(name).items():
            (folder/filename).write_text(body)


def verify(folder):
    from gfn_skip_counts import instructions, opcode
    from gfn_skip_root_stalls import controls

    for filename, body in sources(folder.name).items():
        assert (folder/filename).read_bytes() == body.encode()
    asm = (folder/"assembly.txt").read_text()
    count = asm.count("Function : ")
    first = instructions(asm, False, kernel_count=count)
    assert first == instructions((folder/"second.txt").read_text(), True, kernel_count=count)
    timing = controls(folder, first)
    binary = (folder/"square.cubin").read_bytes()
    assert sha256(binary).hexdigest() == BINARIES[folder.name]
    print(folder.name, "SHA256", sha256(binary).hexdigest(), "instructions", sum(map(len, first.values())))
    report = (folder/"resource.txt").read_text()
    build = (folder/"compiler.txt").read_text()
    checked = []
    for symbol, code in first.items():
        if not symbol.startswith(("_ZN4ring8pipeline", "_ZN11direct_exit5carry")):
            continue
        record, = [s for s in build.split("Compiling entry function '") if s.startswith(symbol+"'")]
        row = re.search(rf"Function {symbol}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", report)
        reg, stack, shared, local = map(int, row.groups())
        spill = re.search(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads",
                          record)
        usage = tuple(map(int, spill.groups()))
        sync = [s for s in code if opcode(s).startswith("BAR.SYNC")]
        exit_kernel = symbol.startswith("_ZN11direct_exit")
        a = int(symbol.split("ILi")[1][0])
        checked.append((exit_kernel, a))
        print("Exit, multiplier, registers, shared, local, frame, spills",
              exit_kernel, a, reg, shared, local, stack, usage)
        assert reg <= 64 and stack == local == 0 and usage == (0, 0, 0)
        if exit_kernel:
            assert shared == 7168 and sync == ["BAR.SYNC 0x0"]*2
        else:
            assert shared == 0
            assert sync.count("BAR.SYNC 0x1, 0x200") == sync.count("BAR.SYNC 0x2, 0x200") == 2
            if folder.name.startswith("linear_"):
                assert code[2166] == "BSYNC B0" and opcode(code[2174]) == "BRA.U"
                loop = [timing[symbol][i] for i in (10, 11, *range(2167, 2175))]
                assert sum(s for s, _ in loop) == 59 and sum(bool(m) for _, m in loop) == 1
    assert sorted(checked) == [(False, 1), (False, 3), (True, 1), (True, 3)]


def crossing(plan, control, trial, a, metric):
    """Every competing role sum is affine between successive price crossings."""
    from gfn_discovery_direct_price import retimed

    knots = {Fraction(0), Fraction(1)}
    tables = []
    for receipt in (control, trial):
        # Work in sixteenths of a visit, including the divergent bootstrap.
        table = {role: (int(16*v), int(16*receipt[a, metric][role]))
                 for role, v in receipt[a, "visits"].items()}
        tables.append(table)
        lines = set()
        for lower, upper in product(("I", "F", "idleI"), ("C", "B", "idleC")):
            lines.add(tuple(x+y for x, y in zip(table[lower], table[upper], strict=True)))
        for (x, y), (z, w) in combinations(lines, 2):
            if (x-z)*(y-w) < 0:
                knots.add(Fraction(x-z, x-z+w-y))

    def gap(q):
        t, s = q.numerator, q.denominator
        prices = [{role: (s-t)*v+t*c for role, (v, c) in table.items()} for table in tables]
        return Fraction(retimed(plan, prices[0])-retimed(plan, prices[1]), s)

    values = [(q, gap(q)) for q in sorted(knots)]
    ties = {q for q, d in values if d == 0}
    for (q, d), (r, e) in zip(values, values[1:]):
        assert d or e
        if d*e < 0:
            ties.add(q+(r-q)*d/(d-e))
    assert all(gap(x) == 0 for x in ties)
    if not ties:
        return "wins throughout" if values[0][1] > 0 else "loses throughout"
    assert len(ties) == 1
    x, = ties
    assert values[0][1] > 0 > values[-1][1]
    return x/(1-x)


def compare(root, paired, names):
    from gfn_discovery_direct_paths import metrics
    from gfn_discovery_direct_price import retimed, seam
    from gfn_discovery_dot_schedule import KEYS, LINEAR

    plan = seam.move(seam.work.make_plan(10, True)[0])
    controls = {}
    for name in names:
        verify(root/name)
        trial = metrics(root/name)
        point = name.split("_")[1]
        if point not in controls:
            controls[point] = metrics(paired/("shift_"+point))
        control = controls[point]
        for key, new in trial.items():
            old = control[key]
            if key[1] == "visits":
                assert all(new[role] == old[role] for role in ("I", "F", "idleI", "idleC"))
                assert new["entry"] in (old["entry"], old["entry"]-1)
                print("Reference, trial", old, new)
            elif name.startswith("linear_"):
                label = point+" waits" if key[1] == "waits" else point
                if label == "high":
                    label += f" ×{key[0]}"
                assert tuple(new[k] for k in KEYS) == LINEAR[label]
            before, after = retimed(plan, old), retimed(plan, new)
            print(name, key, "peaks, % saved", before, after, round(100*(1-after/before), 7))
            if key[1] != "visits":
                print(name, *key, "tie", crossing(plan, control, trial, *key))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "build", "audit"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--paired", type=Path)
    parser.add_argument("--panel", choices=(*PANELS, "all"), default="linear")
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    names = tuple(BINARIES) if args.panel == "all" else PANELS[args.panel]
    if args.action == "stage":
        stage(args.root, names)
    elif args.action == "build":
        compile_guest(args.root, args.toolkit.resolve(), names)
    elif args.paired:
        compare(args.root, args.paired, names)
    else:
        parser.error("audit requires --paired")
