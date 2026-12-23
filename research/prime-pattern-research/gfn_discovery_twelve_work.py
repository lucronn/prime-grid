"""Virtual warp paths and scheduler sensitivity for the 12-warp carry."""

from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_discovery_parity_kernel import kernel, kernel_bodies
from gfn_discovery_twelve import BLOCKS, WARPS, carry_rows, dispatch, parity_sources, sources, variant, words


def prices(body, ops, split):
    """Count each visited PTX instruction once per warp, including partial masks.

    The grid synchronization is the Clang stub. Exclude its placeholder bar
    from both schedules. The one bootstrap warp wrapping row zero follows
    the additional seven negations. Every advancing warp takes both sides of
    the parity fork, and in the split layout only lane 31 updates the slope.
    """
    blocks = {0: []}
    index = 0
    for line in body.splitlines():
        line = line.strip()
        label = re.match(r"\$L__BB\d+_(\d+):", line)
        if label:
            index = int(label[1])
            assert index not in blocks
            blocks[index] = []
        elif re.match(r"^(?:@!?%p\d+\s+)?[a-z][\w.]+\b", line):
            blocks[index].append(line)
    n = {index: len(block) for index, block in blocks.items()}
    assert sum(n.values()) == sum(ops.values())
    assert ops["bar.warp.sync"] == 1 and ops["shfl.sync.idx.b32"] == 7
    assert body.count("barrier.sync 1, 512;") == 2
    assert body.count(f"barrier.sync 2, {384 if split else 512};") == 1

    def branch(block, dest, occurrence=0):
        matches = [i+1 for i, op in enumerate(blocks[block])
                   if re.search(r"\bbra(?:\.uni)?\s+\$L__BB\d+_"+str(dest)+r";", op)]
        return matches[occurrence]

    end = 23 if split else 21
    assert n[end+1] == 1 and blocks[end+1] == ["ret;"]
    assert branch(1, 3) == n[1]-1 and "bar.sync" in blocks[1][-1]
    assert branch(3, end, 1) == n[3] and branch(7, end) == n[7]
    price = dict(entry=n[0]+1, loop=n[1]-1+n[end], F=n[3],
                 I=branch(3, 7)+n[7], idleI=branch(3, end))
    upper = branch(3, 8)
    if split:
        assert branch(20, 22, 1) == n[20]
        advance = n[17]+n[20]+n[22]
        price["C"] = upper+branch(8, 17)+advance
        price["idleC"] = upper+branch(8, 17)+branch(17, end)
        price["skip"] = upper+branch(8, 16)+n[16]+advance
        price["wrap"] = upper+n[8]+n[12]+n[15]+n[16]+advance
        sign = n[12]-branch(12, 15)
    else:
        assert branch(18, 20, 1) == n[18]
        advance = n[18]+n[20]
        price["C"] = upper+branch(8, 18)+advance
        price["idleC"] = upper+branch(8, end)
        price["skip"] = upper+branch(8, 17)+n[17]+advance
        price["wrap"] = upper+n[8]+n[13]+n[16]+n[17]+advance
        sign = n[13]-branch(13, 16)
    assert sign == 7
    price["seed"] = price["wrap"]-sign
    return price


def workload(table, split, price):
    """Sum work and peak load under a warp index modulo four assignment."""
    warps = WARPS if split else 16
    entry = price["entry"]+len(table)*price["loop"]
    total = BLOCKS*(16+warps)*entry
    critical = (4+warps//4)*entry
    for e, row in enumerate(table):
        peak = 0
        for b, word in enumerate(row):
            lower = ("idleI", "F", "I")[word & 3]
            schedulers = [4*price[lower]]*4
            if split:
                active = {w for w, _, _ in carry_rows(word, b)}
            else:
                active = range(16) if word >> 24 < 128 else ()
            for w in range(warps):
                role = "C" if w in active else "idleC"
                if e == 1 and w in active:
                    role = "skip" if w else ("wrap" if b == (0 if split else 8) else "seed")
                schedulers[w%4] += price[role]
            total += sum(schedulers)
            peak = max(peak, *schedulers)
        critical += peak
    return total, critical


def compile_trial(folder, split):
    data = sources() if split else variant(parity_sources(), "skipped")
    table = words(data[dispatch.TABLE], 143 if split else 142)
    for name, code in data.items():
        (folder/name).write_text(code)
    (folder/"cuda_runtime.h").write_text(kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)
    result = {}
    for name, body, ops in kernel_bodies(folder, "#include <square.cu>\n"):
        if "pipeline" in name:
            a = int(name.split("ILi")[1][0])
            price = prices(body, ops, split)
            result[a] = workload(table, split, price)
            print("Split, multiplier, virtual paths, total and peak", split, a, price, result[a])
    assert result.keys() == {1, 3}
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable virtual path checks")
    with TemporaryDirectory() as tmp:
        base = compile_trial(Path(tmp), False)
        trial = compile_trial(Path(tmp), True)
    for a in base:
        print("Multiplier, change in summed and peak virtual visits %",
              a, *(round(100*(y/x-1), 6) for x, y in zip(base[a], trial[a], strict=True)))
