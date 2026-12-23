"""Compare Clang PTX warp visits for the complete old and double-even K schedules."""

from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_discovery import MIXED, PLAIN
import gfn_discovery_parity_kernel as parity
from gfn_discovery_centered_pair import variant
from gfn_discovery_even_chain import payload
from gfn_discovery_even_pair import even_plan
from gfn_discovery_float_carry_work import branch, parse
from gfn_discovery_ordinary import plan as other_plan
from gfn_discovery_parity_extremes import role, setup
from gfn_discovery_parity_work import EXIT_BLOCKS, MIDDLE, schedule


def pipeline(body, ops, counts, even):
    """Count each reached instruction once per warp, including partial masks."""
    code, labels = parse(body, ops)
    jumps = list(map(branch, code))
    if even:
        expected = [1, 18, 3, 8, 7, 17, 17, 17, 16, 15, 15, 14, 14, 17]
        back, advance, skip, sign = 17, 16, 15, 14
    else:
        expected = [1, 22, 3, 8, 7, 21, 21, 21, 18, 17, 13, 17, 16, 20, 20, 21]
        back, advance, skip, sign = 21, 18, 17, 16
    assert [j for j in jumps if j is not None] == expected
    assert code[labels[skip]].startswith("barrier.sync 2, 512")
    assert code[labels[1]+3].startswith("bar.sync") and code[-1] == "ret"
    assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
    assert ops["ld.const.b32"] == ops["bar.warp.sync"] == 1

    def trace(*taken):
        # Every divergent conditional here skips a contiguous range. The
        # fall-through path visits its entire union, including both parities.
        pc = labels[1]
        path = []
        while not path or pc != labels[1]:
            assert len(path) < len(code) and code[pc] != "ret"
            path.append(pc)
            dest = jumps[pc]
            if dest is not None and (code[pc].startswith("bra.uni") or dest in taken):
                pc = labels[dest]
            else:
                pc += 1
        return path

    # The first epoch skips the grid stub, exactly cancelling the final ret.
    paths = {"I": trace(7), "F": trace(), "idleI": trace(back),
             "idleC": trace(8, back), "C": trace(8, advance),
             "skip": trace(8, skip), "seed": trace(8, sign), "wrap": trace(8)}
    assert set().union(*paths.values()) == set(range(jumps.index(1)+1, len(code)-1))
    assert len(paths["wrap"])-len(paths["seed"]) == 7+even
    weights = {key: len(path) for key, path in paths.items()}
    weights["entry"] = jumps.index(1)+1
    for key, path in paths.items():
        stores = sum(code[pc].startswith("st.global.b32") for pc in path)
        expected_stores = 0 if key.startswith("idle") else 16 if key in ("I", "F") else 11
        assert stores == expected_stores
    visits = counts.copy()
    assert visits.pop("B") == 512
    visits.update(skip=480, seed=31, wrap=1)
    assert weights.keys() == visits.keys()
    return sum(weights[k]*count for k, count in visits.items()), weights


def standalone(body, ops, even):
    code, labels = parse(body, ops)
    jumps = list(map(branch, code))
    assert [j for j in jumps if j is not None] == ([4, 3, 6] if even else [2, 6, 5, 8])
    sign, stop = (3, 6) if even else (5, 8)
    negative = code[jumps.index(sign)+1:labels[sign]]
    assert len(negative) == 6 and all(line.startswith("neg.s32") for line in negative)
    assert code[labels[stop]:] == ["ret"] and EXIT_BLOCKS == 8257
    # The first block and the last block's padded tail each project i=0.
    # Only three warps are completely inactive for the final stores.
    warps = 8*EXIT_BLOCKS
    unused = labels[stop]-jumps.index(stop)-1
    return warps*len(code)-(warps-2)*len(negative)-3*unused


def profile(folder, data, even):
    setup(folder, data)
    counts = schedule(folder)
    table = {}
    for name, body, ops in parity.kernel_bodies(folder, "#include <square.cu>\n"):
        key = role(name)
        assert key not in table and not any(op.startswith(("ld.local", "st.local", "call")) for op in ops)
        if key.startswith("pipeline"):
            table[key] = pipeline(body, ops, counts, even)
        elif key.startswith("exit"):
            table[key] = standalone(body, ops, even)
        else:
            assert not ops["bra"] and not ops["bra.uni"] and ops["ret"] == 1
            table[key] = MIDDLE*sum(ops.values())
    assert table["pipeline1"] == table["pipeline3"]
    total, weights = table["pipeline1"]
    print("Even, pipeline, regular path, transform", even, total, weights["C"], table["middle"])
    internal = total+table["middle"]
    edge = table["middle"]+table["forward"]+table["inverse"]
    return internal, {a: edge+table[f"exit{a}"] for a in (1, 3)}


def study(folder):
    for p in (parity.plan(), other_plan()):
        control = variant(parity.sources(p), "skipped")
        trial = payload(even_plan(p))
        assert {k for k in control if control[k] != trial[k]} == {parity.kernel.CARRY, parity.kernel.PLAN}
        old, old_exit = profile(folder, control, False)
        new, new_exit = profile(folder, trial, True)
        print(p.d, "K and even internal visits", old, new, "exit visits", old_exit, new_exit)
        for length, last in ((PLAIN, 1), (MIXED, 1), (MIXED, 3)):
            base = (length-1)*old+old_exit[last]
            changed = (length-1)*new+new_exit[last]
            print(length, last, "interval warp visits and reduction %",
                  base, changed, round(100*(base-changed)/base, 7))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable code generation and path checks")
    with TemporaryDirectory() as tmp:
        study(Path(tmp))
