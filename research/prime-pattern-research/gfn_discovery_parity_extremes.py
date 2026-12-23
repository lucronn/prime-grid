"""Sweep the active grid's two extreme surviving radices per multiplier."""

from collections import Counter, defaultdict
from contextlib import redirect_stdout
from hashlib import sha256
from math import prod
from pathlib import Path
from random import Random
import re
from tempfile import TemporaryDirectory

import numpy as np

import gfn_discovery_ordinary as ordinary
import gfn_discovery_parity_kernel as parity
from gfn_discovery_parity_check import Plan, output_limit, replay
from gfn_discovery_parity_grid import PRIMES, VARIABLE, axis, screen, select, unpack
from gfn_discovery_parity_inventory import inventory
from gfn_discovery_parity_siblings import REVERSE_MASK, digest, holdout, rank
from gfn_dither_columns_ptx import kernel_bodies


def active():
    with redirect_stdout(None):
        columns = axis()
        rows = select(columns)
        initial = screen(columns, rows)
        live = unpack(inventory(columns, rows, initial))
        families, _, _, _ = rank(columns, rows, initial, live)
        _, removed = holdout(columns, rows, initial, live, families)
    live &= ~removed
    assert live.sum() == 3_692_511 and digest(live) == REVERSE_MASK
    return columns, rows, live


def extrema(columns, rows, live):
    # Each row's base is decreasing with column number. Check the shortcuts
    # by enumerating every represented integer with a recomputed row key.
    choices = defaultdict(list)
    bounds = {}
    for i, row in enumerate(rows):
        indices = np.flatnonzero(live[i])
        if not indices.size:
            continue
        for j in (int(indices[0]), int(indices[-1])):
            x, triple = columns[j]
            group = tuple(sorted(triple+row.pair))
            assert len(set(group)) == 5
            choices[row.d].append((row.key*x, group))
        left = prod(VARIABLE[k] for k in row.pair)*row.d
        values = [left*columns[j][0] for j in indices]
        low, high = bounds.get(row.d, (values[0], values[0]))
        bounds[row.d] = min(low, min(values)), max(high, max(values))
    assert len(bounds) == 61
    result = []
    for d, pairs in sorted(choices.items()):
        assert (min(pairs)[0], max(pairs)[0]) == bounds[d]
        for c, group in (min(pairs), max(pairs)):
            variable = [VARIABLE[k] for k in group]
            plan = Plan(variable, list(PRIMES[:6]), d, Counter())
            assert plan.radix == c
            result.append(plan)
    assert len(set(p.radix for p in result)) == len(result) == 122
    return result


def arithmetic(plans):
    limits = {q: output_limit(q) for q in PRIMES}
    rng, stats = Random(20261221973), Counter()
    for plan in plans:
        replay(plan, limits, rng, stats)
    assert stats["squares"] == 12*len(plans)
    assert stats["inverse words"] == 11*32*stats["squares"]
    print("Integer check", dict(stats))


def role(name):
    if "pipeline" in name or "direct_exit" in name:
        return ("pipeline" if "pipeline" in name else "exit") + name.split("ILi")[1][0]
    if "columns" in name:
        return "inverse" if "ILb1E" in name else "forward"
    assert "middle" in name
    return "middle"


def signatures(body, ops):
    # Preserve the complete mnemonic, including signedness and vector width.
    # Block IDs vary across kernels, so identify branch destinations in
    # encounter order. Keep predicates including their sense.
    labels = re.findall(r"^\s*(\$\w+_\d+):", body, re.M)
    positions = {key: j for j, key in enumerate(labels)}
    flow, memory, instructions = [], [], []
    token = re.compile(r"^\s*(@!?%p\d+\s+)?([a-z][\w.]+)\b(.*)$")
    for line in body.splitlines():
        if line.strip().startswith("$"):
            flow.append("label")
        match = token.match(line)
        if not match:
            continue
        guard, op, args = match.groups()
        predicate = "" if not guard else ("@!" if guard.startswith("@!") else "@")
        instructions.append(predicate+op)
        if op.startswith("bra"):
            target = args.strip().rstrip(";")
            flow.append((predicate+op, positions[target]))
        if op.startswith(("bar", "shfl", "ret")):
            flow.append(predicate+op+(args.strip() if op.startswith("bar") else ""))
        if op.startswith(("ld.", "st.", "atom.", "red.")):
            memory.append(predicate+op)
    assert len(instructions) == sum(ops.values())
    return tuple(flow), tuple(sorted(Counter(memory).items())), tuple(instructions)


def compile_plan(folder, base, plan):
    kernel = parity.kernel
    changed = {kernel.PLAN, parity.rounded.ARITHMETIC}
    data = parity.sources(plan)
    assert data.keys() == base.keys() and changed <= data.keys()
    for name, source in data.items():
        assert name in changed or source == base[name]
        if name in changed:
            (folder/name).write_text(source)
    modules = {}
    for name, body, ops in kernel_bodies(folder, "#include <square.cu>\n"):
        key = role(name)
        assert key not in modules
        if key.startswith("pipeline"):
            assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
            assert ops["bar.sync"] == ops["bar.warp.sync"] == ops["ld.const.b32"] == 1
            assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
        if key.startswith("exit"):
            assert ops["ld.global.b8"] == ops["bar.sync"] == 2 and ops["st.global.b8"] == 1
        modules[key] = signatures(body, ops)
    assert sorted(modules) == ["exit1", "exit3", "forward", "inverse", "middle", "pipeline1", "pipeline3"]
    return modules


def setup(folder, base):
    for name, contents in base.items():
        (folder/name).write_text(contents)
    kernel = parity.kernel
    (folder/"cuda_runtime.h").write_text(kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)


def analyze(folder, plans):
    controls = (parity.plan(), ordinary.plan())
    base = parity.sources(controls[0])
    setup(folder, base)
    anchors = [compile_plan(folder, base, p) for p in controls]
    keys = sorted(anchors[0])
    print("Roles", *keys)
    for p, modules in zip(controls, anchors, strict=True):
        print("Control", p.d, *(len(modules[k][2]) for k in keys))
    counts = {k: Counter() for k in keys}
    shapes = {k: Counter() for k in keys}
    changes = {k: Counter() for k in keys}
    divergent = defaultdict(list)
    digest = sha256()
    for index, plan in enumerate(plans):
        modules = compile_plan(folder, base, plan)
        for k in keys:
            flow, memory, code = modules[k]
            counts[k][len(code)] += 1
            diff = Counter(code)
            diff.subtract(anchors[1][k][2])
            changes[k][tuple(sorted((op, n) for op, n in diff.items() if n))] += 1
            signature = sha256(repr(modules[k]).encode()).hexdigest()
            shapes[k][signature] += 1
            digest.update(f"{plan.radix} {k} {signature}\n".encode())
            if any((flow, memory) != reference[k][:2] for reference in anchors):
                divergent["flow or memory", k].append(index)
            if 100*len(code) >= 102*max(len(ref[k][2]) for ref in anchors):
                divergent["growth", k].append(index)
        if (index+1) % 20 == 0:
            print("Extrema compiled", index+1)
    for k in keys:
        print(k, "site counts", sorted(counts[k].items()), "opcode sequences", len(shapes[k]))
        if len(changes[k]) > 1 or () not in changes[k]:
            print("Changes vs d=538", changes[k].most_common(6))
    print("Combined plan and code SHA-256", digest.hexdigest())
    for key, cases in divergent.items():
        print("Reject", key, len(cases), "first indices", cases[:10])
    print("Control, memory and size gates", not divergent)


def main():
    if not __debug__:
        raise RuntimeError("enable validation")
    plans = extrema(*active())
    payload = "".join(f"{p.d} {p.radix}\n" for p in plans)
    print("41-bit extrema", len(plans), sha256(payload.encode()).hexdigest())
    arithmetic(plans)
    with TemporaryDirectory() as folder:
        analyze(Path(folder), plans)


if __name__ == "__main__":
    main()
