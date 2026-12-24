"""Test the rescheduled three-pair conversion on the previously excluded composite."""

from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_discovery_rotated_checkpoint as checkpoint
import gfn_family_four_carry_gaps as gaps
import gfn_family_four_carry_gaps_work as work
from gfn_discovery_even_work import standalone
from gfn_discovery_five_exchange_work import expand, histogram, wide_count
from gfn_discovery_float_carry_work import branch, parse, pressure
from gfn_discovery_parity_extremes import role, signatures
from gfn_discovery_parity_kernel import EXIT
from gfn_five_sources import _replace
from gfn_discovery_parity_work import EXIT_BLOCKS, MIDDLE, role_counts
from gfn_fourth_link import port_data
from gfn_fourth_port import column, FUNNEL


RADIX = 4*work.join.BALANCED**4


def winner(radix):
    with redirect_stdout(None):
        scales, _, _ = gaps.optimize(False, gaps.CORRELATED)
    assert scales == ((11, 10, 16, 33, 25), (1, 3, 1, 3, 1, 1))
    return gaps.rescale(radix, *scales)


def build(data, order="late", position="first", *, plain_exit=False, radix=RADIX):
    files = work.variant(data, "plus_both")
    assert files[work.PLAN] == work.parameters(work.reference.plan(radix))
    p = winner(radix)
    original = files[work.CARRY]
    header = work.group_first(original, p, order, position) if order else original
    if plain_exit:
        # Reuse all constants and the standard direct dot in the standalone exit.
        start = original.index("template<int A>\nDIRECT_STEP First recover(")
        end = original.index("template<int A>\nDIRECT_STEP Projection project(", start)
        plain = _replace(original[start:end], "First recover(", "First exit_recover(")
        header = header[:start]+plain+header[start:]
        files[EXIT] = _replace(files[EXIT], "direct::recover<A>", "direct::exit_recover<A>")
    return files | {work.CARRY: header, work.PLAN: work.parameters(p)}


def connected():
    # Build both checkpoint tables from the same changed scales as the carry.
    with patch.object(checkpoint, "plan", winner):
        work.join.connected({"three pairs": build,
                             "plain exit": lambda data: build(data, plain_exit=True)})


def compile_all(data):
    files = data.copy()
    files["square.cu"] = "#include <cuda_runtime.h>\n"+FUNNEL+files["square.cu"]
    with TemporaryDirectory() as tmp:
        kernels = column.profiles(Path(tmp), files)
    assert len(kernels) == 7
    return {role(k): pair for k, pair in kernels.items()}


def dispatch(data):
    blocks = [list(map(int, re.findall(r"\d+", row)))
              for row in re.findall(r"\{([^{}]+)\}", data[column.TABLE])]
    assert len(blocks) == 40 and all(len(row) == 143 for row in blocks)
    for row, slots in zip(blocks, column.SLOTS, strict=True):
        assert row[-1] == slots[0] | ((slots[1] if len(slots) == 2 else 15) << 4)
    counts = role_counts([row[:-1] for row in blocks])
    assert counts.pop("B") == 512 and counts.pop("entry") == 1280
    counts.update(skip=480, seed=31, wrap=1)
    assert counts.total() == 142*1280
    return counts


def pipeline(kernel, counts):
    """One visit per instruction reached by a warp, including divergent arms."""
    code, labels = parse(*kernel)
    jumps = list(map(branch, code))
    assert [v for v in jumps if v is not None] == [
        10, 10, 4, 10, 6, 10, 8, 10, 10, 11, 28, 13, 18, 17, 27, 27, 27, 26, 25, 25, 24, 24, 27]
    assert [labels[i] for i in (4, 6, 8, 10, 24)] == [41, 52, 63, 75, 352]
    assert [int(code[i].split()[-1]) for i in (32, 41, 52, 64)] == [34, 50, 58, 237]
    assert labels[28] == len(code)-1 and code[-1] == "ret"
    # Ten warps per slot. Lanes 32..63 reach three copy arms,
    # lanes 288..319 reach the final arm with only fourteen active lanes.
    slots = sum(map(len, column.SLOTS))
    assert slots == 78
    operations = expand(histogram(code[:17]+code[75:352]), 1280)
    operations.update(expand(histogram(code[17:25]), 800))
    for first, stop, warps in ((25, 34, 10), (34, 41, 2), (41, 43, 9), (43, 52, 1),
                               (52, 54, 9), (54, 63, 1), (63, 66, 9), (66, 75, 8)):
        operations.update(expand(histogram(code[first:stop]), slots*warps))

    def trace(*taken):
        pc = labels[11]
        path = []
        while not path or pc != labels[11]:
            assert len(path) < len(code) and code[pc] != "ret"
            path.append(code[pc])
            target = jumps[pc]
            if code[pc].startswith("bra.uni") or target in taken:
                pc = labels[target]
            else:
                pc += 1
        return histogram(path)

    paths = dict(F=trace(), I=trace(17), idleI=trace(27), idleC=trace(18, 27),
                 C=trace(18, 26), skip=trace(18, 25), seed=trace(18, 24), wrap=trace(18))
    assert paths.keys() == counts.keys()
    assert paths["wrap"].total() == paths["seed"].total()+8
    for name, path in paths.items():
        assert path["st.global.b32"] == (16 if name in ("F", "I") else
                                         0 if name.startswith("idle") else 11)
        operations.update(expand(path, counts[name]))
    # The first epoch skips the grid stub. All warps eventually return.
    assert code[labels[13]-1].startswith("bar.sync")
    operations["bar.sync"] -= 1280
    operations["ret"] += 1280
    return operations, pressure(code, labels)


def exit_cost(kernel):
    code, labels = parse(*kernel)
    jumps = list(map(branch, code))
    assert [v for v in jumps if v is not None] == [4, 3, 6]
    warps = 8*EXIT_BLOCKS
    operations = expand(histogram(code), warps)
    operations.subtract(expand(histogram(code[jumps.index(3)+1:labels[3]]), warps-2))
    operations.subtract(expand(histogram(code[jumps.index(6)+1:labels[6]]), 3))
    assert operations.total() == standalone(*kernel, True)
    # Lane zero skips the projection and also skips its consumers. The
    # warp always reaches the projection, so use that edge for liveness.
    assert code[jumps.index(4)-4].startswith("setp.eq.b32")
    return operations, pressure(code, labels | {4: jumps.index(4)+1})


def interval(kernels, counts):
    middle, ops = kernels["middle"]
    code, labels = parse(middle, ops)
    pc, = [i for i, line in enumerate(code) if branch(line) is not None]
    assert branch(code[pc]) == 2 and code[pc-2].endswith(", "+str(max(gaps.VARIABLE)))
    assert labels[2]-pc-1 == 199 and MIDDLE == 11*4096
    weighted = expand(ops, MIDDLE)
    weighted.subtract(expand(histogram(code[pc+1:labels[2]]), 6*4096))
    standalone_columns = Counter()
    for key in ("forward", "inverse"):
        _, sites = kernels[key]
        assert sites["bra"] == sites["bra.uni"] == 0
        standalone_columns.update(expand(sites, MIDDLE))
    internal, live = pipeline(kernels["pipeline1"], counts)
    exit_ops, exit_live = exit_cost(kernels["exit1"])
    assert pipeline(kernels["pipeline3"], counts) == (internal, live)
    assert exit_cost(kernels["exit3"]) == (exit_ops, exit_live)
    total = expand(internal, 1583)+expand(weighted, 1584)+standalone_columns+exit_ops
    print("Pipeline and exit peak words, visits", live, exit_live, internal.total(), exit_ops.total())
    return total, (live, exit_live)


def options(data):
    yield "scaled", build(data, order=None)
    for order in ("normal", "reverse", "late"):
        for position in ("first", "last"):
            yield order+"-"+position, build(data, order, position)
    yield "plain-exit", build(data, plain_exit=True)


def compare():
    base = port_data(RADIX, False)
    counts = dispatch(base)
    original = compile_all(work.variant(base, "plus_both"))
    old, before = interval(original, counts)
    assert before == (208, 29)
    for name, data in options(base):
        updated = compile_all(data)
        for key, kernel in original.items():
            first, second = signatures(*kernel), signatures(*updated[key])
            assert first[:2] == second[:2]
            if key in ("middle", "forward", "inverse"):
                assert first == second
        new, after = interval(updated, counts)
        repetitions = (65536+32)*1583 if name != "scaled" else 0
        if name not in ("plain-exit", "scaled"):
            repetitions += 8*EXIT_BLOCKS
        assert old.total()-new.total() == wide_count(old)-wide_count(new) == 3*repetitions
        print(name, "live limits passed", all(x <= y for x, y in zip(after, before, strict=True)))
        if name in ("late-first", "plain-exit"):
            for extra in (0, 1):
                control, trial = (ops.total()+extra*wide_count(ops) for ops in (old, new))
                print("Extra wide price, control, trial, savings, %", extra, control, trial,
                      control-trial, round(100*(1-trial/control), 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the interval and checkpoint checks")
    compare()
    connected()
