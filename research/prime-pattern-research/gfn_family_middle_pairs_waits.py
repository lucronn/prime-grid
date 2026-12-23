"""Decode middle wait sources and stress fixed delays on a single warp."""

from argparse import ArgumentParser
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np

from gfn_discovery_middle_reuse_sass import ROW, SYMBOLS, summarize, verify
from gfn_family_gauge_sass import SYMBOL
from gfn_family_middle_pairs import CONTROL, FOLLOWUP, VECTOR
from gfn_skip_counts import opcode

DELAYS = (32, 64, 128, 256, 512)
CASES = list(product(DELAYS, DELAYS, (8,16,32,64), (1,4,8,16)))
ARMS = (CONTROL, "starts", "rounded", "vector_starts", "vector_both")


def listing(root, arm, case):
    folder = root/f"{case}_{arm}"/"parity"
    return kernel(folder, (folder/"assembly.txt").read_text(), SYMBOL)


def kernel(folder, text, symbol):
    block = text.split("Function : "+symbol)[1]
    words = ROW.findall(block.split("Function : ")[0])
    raw = b"".join(int(word,16).to_bytes(8,"little")
                   for _, _, low, high in words for word in (low, high))
    assert (folder/"square.cubin").read_bytes().count(raw) == 1
    rows = []
    for _, op, _, high in words:
        control = int(high,16) >> 41
        rows.append((op.strip(), control))
        if op.strip() == "EXIT":
            return rows
    raise ValueError("Missing kernel exit")


def delay_class(op, read):
    if read:
        return 3
    if op.startswith("LDG."):
        return 0 if ".CONSTANT." in op else 1
    if op.startswith("LDS"):
        return 2
    assert opcode(op) in ("S2UR", "S2R", "R2UR"), op
    return 3


def forward(rows):
    """Carry maximum pending ready time for every bit, issue at the earliest legal time."""
    latency = np.array(CASES, dtype=np.int64).T
    now = np.zeros(len(CASES), dtype=np.int64)
    ready = np.zeros((6,len(CASES)), dtype=np.int64)
    tags = [set() for _ in range(6)]
    groups = Counter()
    fixed = 0
    for op, ctrl in rows:
        mask = (ctrl >> 11) & 63
        if mask:
            awaited = set()
            for bit, pending in enumerate(tags):
                if mask & (1 << bit):
                    assert pending
                    awaited.update(pending)
                    np.maximum(now, ready[bit], out=now)
                    ready[bit].fill(0)
                    pending.clear()
            groups[tuple(sorted(awaited))] += 1
        for shift, read in ((5,False),(8,True)):
            bit = (ctrl >> shift) & 7
            if bit == 7:
                continue
            assert bit < 6 and not op.startswith("@")
            tags[bit].add(opcode(op).split(".")[0])
            due = now + latency[delay_class(op,read)]
            np.maximum(ready[bit], due, out=ready[bit])
        fixed += ctrl & 15
        now += ctrl & 15
    assert not any(tags)
    assert (now >= fixed).all()
    return now, groups


def reverse(rows, delays):
    """Assign each setter to the next later wait on its slot, working backwards."""
    cost = 0
    next_wait = {}
    for op, ctrl in reversed(rows):
        cost += ctrl % 16
        for read in (True, False):
            bit = (ctrl >> (8 if read else 5)) & 7
            if bit < 6:
                cost = max(cost, next_wait[bit]+delays[delay_class(op,read)])
        for bit in range(6):
            if ctrl & (1 << (11+bit)):
                next_wait[bit] = cost
    return cost


def path_forms(rows):
    """Group paths by their counts of the four delay classes, with release <= 8."""
    outstanding = [dict() for _ in range(6)]
    # Each intercept omits the fixed spacing from the start to this point.
    paths = {(0,0,0,0): 0}
    fixed = 0
    for op, ctrl in rows:
        latest = {}
        for bit, setters in enumerate(outstanding):
            if ctrl & (1 << (11+bit)):
                # Issue is monotone. Only the last setter per delay class
                # can bind among the slots consumed by this wait.
                for kind, snapshot in setters.items():
                    if kind not in latest or snapshot[0] > latest[kind][0]:
                        latest[kind] = snapshot
                setters.clear()
        if latest:
            paths = paths.copy()
            for kind, (start, prior) in latest.items():
                if kind == 3 and fixed-start >= 8:
                    continue
                for counts, intercept in prior.items():
                    extended = list(counts)
                    extended[kind] += 1
                    key = tuple(extended)
                    value = intercept + start - fixed
                    if key not in paths or value > paths[key]:
                        paths[key] = value
        for shift, read in ((5,False),(8,True)):
            bit = (ctrl >> shift) & 7
            if bit != 7:
                outstanding[bit][delay_class(op,read)] = (fixed, paths)
        fixed += ctrl & 15
    return {key: value+fixed for key, value in paths.items()}


def box_margin(base, trial, caps):
    """Choose one dominating control path for each trial path on a real box."""
    def gap(left, right):
        slope = (min(0, a-b)*h for a,b,h in zip(left, right, caps, strict=True))
        return base[left] - trial[right] + sum(slope)

    return min(max(gap(left,right) for left in base) for right in trial)


def certify(initial, costs):
    rows = [listing(initial, name, "484") for name in (CONTROL, "starts")]
    base, trial = map(path_forms, rows)
    assert (len(base),len(trial)) == (169,291)
    for name, forms in ((CONTROL,base),("starts",trial)):
        slopes = np.array(list(forms))
        values = np.array(list(forms.values()))
        predicted = (np.array(CASES) @ slopes.T + values).max(axis=1)
        for i, delays in enumerate(CASES):
            if delays[3] <= 8:
                assert predicted[i] == costs[name][i]

    for limit, expected in ((512,9),(583,9),(591,1),(592,0),(593,-1)):
        assert box_margin(base, trial, (limit,limit,64,8)) == expected
    for delays, expected in (((32,128,8,8), (2775,2766)),
                             ((592,32,8,1), (4361,4361)),
                             ((593,32,8,1), (4365,4366)),
                             ((593,593,64,8), (4430,4368))):
        actual = tuple(reverse(code, delays) for code in rows)
        assert actual == expected
        print("Witness", delays, actual)
    # Along (r,32,8,1) the maximizing terms at r=592 also have the
    # largest possible r coefficients. They persist for every r >= 592.
    for forms, slope, intercept in ((base,4,1993),(trial,5,1401)):
        assert max(key[0] for key in forms) == slope
        assert forms[slope,0,0,0] == intercept
        assert max(592*a+32*b+8*c+d+v for (a,b,c,d),v in forms.items()) == 4361
    print("Path forms", len(base), len(trial), "common global delay threshold 592")


def historical(folder, costs):
    """Use equal global delays because K and N lack B's distinct read qualifier."""
    text = (folder/"assembly.txt").read_text()
    assert not verify(summarize(text))
    selected = [i for i, delays in enumerate(CASES) if delays[0] == delays[1]]
    speeds = {}
    for name, symbol in SYMBOLS.items():
        rows = kernel(folder, text, symbol)
        result, _ = forward(rows)
        speeds[name] = result[selected]
    assert np.array_equal(speeds["B"], costs[CONTROL][selected])
    match = (speeds["B"] < speeds["N"]) & (speeds["N"] < speeds["K"])
    change = (costs["starts"][selected] - speeds["B"])[match]
    outcomes = [int((np.sign(change) == s).sum()) for s in (-1,0,1)]
    print("Reproduced historical B < N < K", int(match.sum()), "of", len(selected),
          "starts lower/equal/higher among matches", outcomes)


def compare(initial, followup, vector, history):
    costs = {}
    for arm in ARMS:
        root = initial
        if arm in FOLLOWUP:
            root = followup
        if arm in VECTOR:
            root = vector
        rows = listing(root, arm, "484")
        assert rows == listing(root, arm, "538")
        current, groups = forward(rows)
        for i, delays in enumerate(CASES):
            assert current[i] == reverse(rows, delays)
        costs[arm] = current
        delta = current - costs[CONTROL]
        print(arm, "wait sites", groups.total(), "shared-store only", groups["STS",],
              "shared-load only", groups["LDS",], "lower/equal/higher",
              [int((np.sign(delta) == s).sum()) for s in (-1,0,1)],
              "min and max change", delta.min(), delta.max(),
              "at", CASES[delta.argmin()], CASES[delta.argmax()])
    for arm, current in costs.items():
        if arm != CONTROL:
            better = [k for k, other in costs.items()
                      if (other <= current).all() and (other < current).any()]
            print(arm, "dominated across the grid by", better)
    certify(initial, costs)
    if history:
        historical(history, costs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with both path checks enabled")
    parser = ArgumentParser(description=__doc__)
    for name in ("initial", "followup", "vector"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--history", type=Path)
    args = parser.parse_args()
    compare(args.initial, args.followup, args.vector, args.history)
