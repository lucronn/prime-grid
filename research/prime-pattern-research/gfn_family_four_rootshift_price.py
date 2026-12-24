"""Audit preweighted carry and column paths on the fixed 40-block dispatch."""

from collections import Counter
from contextlib import redirect_stdout
from itertools import product
import re

from gfn_discovery_five_exchange_work import expand, histogram, wide_count
from gfn_discovery_float_carry_work import branch, parse, pressure
from gfn_family_four_rootshift import MODES, base, build
from gfn_fourth_port import column


def cost(ops, extra):
    return ops.total()+extra*wide_count(ops)


def paths(kernel, mode, guard, signed, addressing):
    """Check Clang's control flow before reconstructing full-warp paths."""
    code, labels = parse(*kernel)
    jumps = list(map(branch, code))
    split = mode not in ("control", "branch")
    end = 27
    if split:
        end = 30 if mode in ("project", "exchange") else 29
    destinations = [10, 10, 4, 10, 6, 10, 8, 10, 10, 11]
    if signed and not split:
        destinations += [26, 19, 28, 13, 18, 17, 27, 27, 27, 25, 25, 24, 26, 27]
    else:
        destinations += [end+1, 13, 18, 17, end, end]
        destinations += [26, end] if signed else [end, 26]
        destinations += [25, 25, 24]
        destinations += [28, 29, end] if split else [24, end]
    if signed:
        pc = jumps.index(26)
        assert code[pc-2].startswith("shr.s32") and code[pc-2].endswith(", 24")
        assert code[pc-1].startswith("setp.gt.s32") and code[pc-1].endswith(", 0")
        assert code[labels[19] if not split else pc+1].startswith("setp.lt.s32")
    assert [j for j in jumps if j is not None] == destinations
    assert [labels[j] for j in (4, 6, 8, 10)] == [41, 52, 63, 75]
    assert [int(code[i].split()[-1]) for i in (32, 41, 52, 64)] == [34, 50, 58, 237]
    assert labels[end+1] == len(code)-1 and code[-1] == "ret"
    loop = code[labels[end]:labels[13]]
    long_counter = addressing in ("epoch", "both")
    assert sum(line.startswith("setp.eq.b64") for line in loop) == (2 if long_counter else 0)
    assert sum(line.startswith("cvt.u32.u64") for line in loop) == (0 if long_counter else 2)
    if split:
        pc = jumps.index(28)
        predicate = code[pc].split()[0].removeprefix("@")
        cutoff = 1048576 if guard == "index" else 256
        test = "setp.lt.s32"
        if mode == "block":
            test, cutoff = "setp.lt.u32", 24
        assert any(line.startswith(test) and line.split()[1] == predicate+","
                   and line.endswith(", "+str(cutoff)) for line in code[:pc])
    before = jumps.index(11)+1
    assert before == (426 if mode == "branch" else 352)
    assert code[before-1].startswith("bra.uni")
    # Per-block setup: every warp past the preload, 20 attempt slots,
    # and 10 warps per present bank with two partially occupied arms.
    fixed = expand(histogram(code[:17]+code[75:before]), 32)
    fixed.update(expand(histogram(code[17:25]), 20))
    slot = Counter()
    for first, stop, warps in ((25, 34, 10), (34, 41, 2), (41, 43, 9), (43, 52, 1),
                               (52, 54, 9), (54, 63, 1), (63, 66, 9), (66, 75, 8)):
        slot.update(expand(histogram(code[first:stop]), warps))

    def trace(*take):
        pc = labels[11]
        path = []
        while not path or pc != labels[11]:
            assert len(path) < len(code) and code[pc] != "ret"
            path.append(code[pc])
            if code[pc].startswith("bra.uni") or jumps[pc] in take:
                pc = labels[jumps[pc]]
            else:
                pc += 1
        return histogram(path)

    roles = {"F": trace(), "I": trace(17), "-": trace(end), "idle": trace(18, end)}
    for half in (0, 1):
        lower = (28,) if split and not half else ()
        for name, take in (("C", (26,)), ("skip", (25,)), ("seed", (24,)), ("wrap", ())):
            path = trace(18, *take, *lower)
            assert path["st.global.b32"] == 11 and path["st.global.b8"] == 1
            assert path["bar.warp.sync"] == 1
            roles[half, name] = path
        wrap = roles[half, "wrap"]-roles[half, "seed"]
        assert wrap["neg.s32"] == 7 and wrap.total() == (7 if split or signed else 8)
    assert all(roles[k]["st.global.b32"] == 16 for k in ("F", "I"))
    assert code[labels[13]-1].startswith("bar.sync")
    return fixed, slot, roles, pressure(code, labels), len(code)


def placement(data):
    """Summarize identical block paths, retaining each epoch's full set for peaks."""
    counts = base.dispatch(data)
    table = [list(map(int, re.findall(r"\d+", row)))[:-1]
             for row in re.findall(r"\{([^{}]+)\}", data[column.TABLE])]
    roles = Counter()
    epochs = []
    for words in zip(*table, strict=True):
        epoch = set()
        for block, word in enumerate(words):
            tile = word >> 24
            assert (word & 0xffe008)*2 == ((word >> 13) & 2047)*16384 + ((word >> 3) & 1)*16
            assert (tile if tile < 128 else tile-256) == (-1 if tile == 255 else tile)
            half = int(block >= 24)
            action = ("-", "F", "I")[word & 3]
            carry = "idle"
            if tile < 128:
                first = (block-8)*16
                assert first >= 0 and first//256 == (first+15)//256 == half
                lo = first*4096+tile*32
                hi = lo+15*4096+31
                assert lo >> 20 == hi >> 20 == half
                carry = "C" if tile else ("wrap" if block == 8 else "seed")
            else:
                assert tile == 255
            spec = (action, half, carry)
            epoch.add(spec)
            roles[spec] += 1
        epochs.append(frozenset(epoch))
    assert len(epochs) == 142 and roles.total() == 5680
    return counts, roles, Counter(epochs)


def allocation(ledger, shape):
    fixed, slot, paths, live, length = ledger
    counts, roles, epochs = shape
    blocks = {}
    for key in roles:
        column_role, half, carry = key
        block = expand(paths[column_role], 16)
        if carry in ("seed", "wrap"):
            block.update(expand(paths[half, "skip"], 15))
            block.update(paths[half, carry])
        elif carry == "idle":
            block.update(expand(paths["idle"], 16))
        else:
            block.update(expand(paths[half, "C"], 16))
        blocks[key] = block
    total = expand(fixed, 40)+expand(slot, sum(map(len, column.SLOTS)))
    for key, visits in roles.items():
        total.update(expand(blocks[key], visits))
    # Independent arithmetic from the fixed number of jobs of each kind.
    control = expand(fixed, 40)+expand(slot, 78)
    for key, alias in (("F", "F"), ("I", "I"), ("idleI", "-"), ("idleC", "idle")):
        control.update(expand(paths[alias], counts[key]))
    for half in (0, 1):
        for name, n in (("C", 16*16*127), ("skip", 240), ("seed", 15+half), ("wrap", 1-half)):
            control.update(expand(paths[half, name], n))
    assert control == total
    # Epoch zero omits one grid stub. Every warp returns once.
    total["bar.sync"] -= 1280
    total["ret"] += 1280
    peaks = []
    for extra in (0, 1):
        by_block = {key: cost(ops, extra) for key, ops in blocks.items()}
        peak = cost(fixed, extra)+2*cost(slot, extra)
        peak += sum(n*max(by_block[key] for key in group) for group, n in epochs.items())
        peaks.append(40*peak)
    return total, peaks, live, length


def traffic(ops):
    counts = Counter()
    for op, n in ops.items():
        if op.startswith(("ld.", "st.")):
            space = ".".join(op.split(".")[:2])
            vector = re.search(r"\.v(\d+)\.", op)
            bits = int(re.search(r"(\d+)$", op)[1])
            counts[space] += n
            counts[space+".bytes"] += n*32*(bits//8)*(int(vector[1]) if vector else 1)
        elif op.startswith(("bar.", "barrier.", "shfl.")):
            counts[op] += n
    return counts


def run_case(radix, trials):
    control = build(radix, "control")
    shape = placement(control)
    kernels = base.compile_all(control)
    with redirect_stdout(None):
        interval, sizes = base.interval(kernels, shape[0])
    reference, cap = base.pipeline(kernels["pipeline1"], shape[0])
    fixed = interval-expand(reference, 1583)
    assert fixed+expand(reference, 1583) == interval
    assert sizes == (cap, 29)
    summary = {}
    baseline = ("control", "first", False, "base")
    matched = {}
    for case in [baseline, *trials]:
        mode, guard, signed, addressing = case
        if case == baseline:
            compiled = kernels
        else:
            variant = build(radix, mode, guard, signed=signed, addressing=addressing)
            assert variant[column.TABLE] == control[column.TABLE]
            compiled = base.compile_all(variant)
            for role in ("middle", "forward", "inverse", "exit1", "exit3"):
                assert base.signatures(*kernels[role]) == base.signatures(*compiled[role])
        ledgers = [paths(compiled["pipeline"+a], *case) for a in ("1", "3")]
        assert ledgers[0] == ledgers[1]
        total, peaks, live, static = allocation(ledgers[0], shape)
        roles = ledgers[0][2]
        prices = []
        for extra in (0, 1):
            for visits in (cost(total, extra), peaks[extra]):
                prices.append(1583*visits+cost(fixed, extra))
        if case == baseline:
            assert total == reference and live == cap
            original = prices
            print("Control interval, unit sum/peak then wide sum/peak", *prices)
        gains = [(old-new)/old for old, new in zip(original, prices, strict=True)]
        added = traffic(total)-traffic(reference)
        removed = traffic(reference)-traffic(total)
        ok = not added and live <= cap and min(gains) > 0
        print(mode, guard, "signed" if signed else "original", addressing,
              "static, live, F, I, lower, upper", static, live,
              *(roles[key].total() for key in ("F", "I", (0, "C"), (1, "C"))),
              "savings %", *(round(x*100, 6) for x in gains), "eligible", ok)
        print("Traffic added, removed", dict(added), dict(removed))
        if mode == "control":
            matched[signed, addressing] = prices
        elif mode == "recover" and guard == "index":
            reference_prices = matched[signed, addressing]
            print("Marginal %", *(round(100*(x-y)/x, 6)
                                  for x, y in zip(reference_prices, prices, strict=True)))
        if ok:
            summary[case] = min(gains), sum(gains)
    return summary


def main():
    tests = [("branch", "first"), *product(MODES[1:], ("first", "row", "index"))]
    trials = [(mode, guard, False, "base") for mode, guard in tests]
    trials += [("block", "index", signed, "base") for signed in (False, True)]
    for addressing in ("base", "epoch", "pairs", "both"):
        trials += [("control", "first", True, addressing), ("recover", "index", True, addressing)]
    scores = run_case(base.RADIX, trials)
    control = max((k for k in scores if k[0] == "control"), key=scores.get)
    preferred = max((k for k in scores if k[0] != "control"), key=scores.get)
    print("Leaders", control, preferred)
    checks = [("control", "first", True, "base"), ("recover", "index", True, "base"),
              control, ("control", "first", preferred[2], preferred[3]), preferred]
    for name in ("low", "high", "public"):
        print("Confirmation", name)
        confirmed = run_case(base.work.panels()[name], list(dict.fromkeys(checks)))
        print("Confirmed", control in confirmed, preferred in confirmed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable all path checks")
    main()
