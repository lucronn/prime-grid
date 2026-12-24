"""Exact tag coverage, warp traffic and insertion costs for two-stage joins."""

from array import array
from hashlib import sha256
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np

import gfn_family_four_inline as inline
from gfn_family_four_filter_model import BUCKETS, SIDE, SPAN, TARGET, capture, roots, signature, wave
from gfn_family_four_mask_bound import choose_bank

END = inline.END
ARMS = ("control", "cascade", "single", "common", "bank32", "bank64")
LANES = np.arange(SIDE, dtype=np.uint32)
WARP_COUNT = (SIDE+31)//32


def marks(tags, arm):
    if arm == "cascade":
        return ((np.uint32(1) << ((tags >> 9) & 7)) |
                (np.uint32(256) << ((tags >> 6) & 7)) |
                (np.uint32(65536) << ((tags >> 4) & 3)))
    assert arm == "single"
    return np.uint32(1) << ((tags >> 8) & 15)


def secondary(query, arm):
    mask = marks(query, arm)
    if arm == "cascade":
        mask[query % 16 < 12] &= 65535
        mask[query % 64 < 12] &= 255
        mask[query % 512 < 12] = 0
    else:
        mask[query % 256 < 12] = 0
    return mask


def rotated(tags, seeds, insert):
    shift = 12 if len(seeds) == 32 else 11
    cell = 1 << shift
    index = (tags >> (shift+5)) & (len(seeds)-1)
    mask = seeds[index]
    rotation = (tags >> shift) & 31
    mask = (mask << rotation) | (mask >> (32-rotation))
    if insert:
        edge = tags % cell >= cell-12
        mask[edge] |= (mask[edge] << 1) | (mask[edge] >> 31)
    else:
        mask[tags % (32*cell) < 12] = 0
    return mask, index


def aggregate(bucket, bits):
    table = np.zeros(BUCKETS, dtype=np.uint32)
    np.bitwise_or.at(table, bucket, bits)
    return table


def requests(lanes, address, atomic=False):
    """Count issued instructions and summed peak distinct words per bank."""
    if not len(lanes):
        return 0, 0
    encoded = ((lanes >> 5) << 12) | address
    if not atomic:
        encoded = np.unique(encoded)
    slots = ((encoded >> 12) << 5) | (encoded & 31)
    counts = np.bincount(slots, minlength=WARP_COUNT*32).reshape(-1, 32)
    peaks = counts.max(axis=1)
    return np.count_nonzero(peaks), peaks.sum()


def lists(left):
    # Increasing exchange order. The low twelve bits of a link address
    # the previous row. Its high twenty bits store the current rounded tag.
    bucket = left >> 22
    order = np.argsort(bucket, kind="stable")
    first = np.r_[True, bucket[order[1:]] != bucket[order[:-1]]]
    final = np.r_[first[1:], True]
    head = np.full(BUCKETS, END, dtype=np.uint32)
    head[bucket[order[final]]] = order[final]
    previous = np.full(len(left), END, dtype=np.uint32)
    previous[order[~first]] = order[:-1][~first[1:]]
    link = ((left >> 2) << 12) | previous
    return head, link, previous != END


def walk(query, lanes, bucket, indices, link):
    issued = service = comparisons = 0
    hits = []
    depth = 0
    while len(indices):
        live = indices != END
        indices, lanes = indices[live], lanes[live]
        if not len(indices):
            break
        depth += 1
        if depth > len(link) or np.any(indices >= len(link)):
            raise ValueError("broken pointer or cycle")
        count, banks = requests(lanes, indices)
        issued += count
        service += banks
        comparisons += len(indices)
        words = link[indices]
        saved = (bucket[lanes] << 22) | ((words >> 12) << 2)
        close = query[lanes]-saved <= 12
        hits.extend(zip(lanes[close].tolist(), indices[close].tolist(), strict=True))
        indices = words & END
    return issued, service, comparisons, hits


def score(left, query, table, arm, seeds, expected):
    head, link, displaced = table
    bucket = left >> 22
    extra = extra_banks = setup = seed_loads = seed_banks = 0
    if arm in ("control", "cascade", "single"):
        stored = signature(left, TARGET)
        required = inline.required(query, True)
    elif arm == "common":
        layout = (8, 8, 8, 8)
        stored = signature(left, layout)
        required = signature(query, layout) & signature(query-np.uint32(12), layout)
    else:
        bank = seeds[:32] if arm == "bank32" else seeds
        stored, left_class = rotated(left, bank, True)
        required, right_class = rotated(query, bank, False)
        setup = 10*(len(bank)//32)
        for classes in (left_class, right_class):
            count, peak = requests(LANES, classes)
            seed_loads += count
            seed_banks += peak
    bitmap = aggregate(bucket, stored)
    packed = head
    two = arm in ("cascade", "single")
    if two:
        packed = head | (aggregate(bucket, marks(left, arm)) << 12)
        need = secondary(query, arm)
        extra, extra_banks = requests(LANES[displaced], bucket[displaced], atomic=True)
    reads = banks = comparisons = admitted = 0
    hits = []
    last, first = query >> 22, (query-np.uint32(12)) >> 22
    for h, active in ((last, LANES), (first, LANES[first != last])):
        if not len(active):
            continue
        count, peak = requests(active, h[active])
        reads += count
        banks += peak
        passed = (bitmap[h[active]] & required[active]) == required[active]
        lanes = active[passed]
        count, peak = requests(lanes, h[lanes])
        reads += count
        banks += peak
        words = packed[h[lanes]]
        if two:
            passed = ((words >> 12) & need[lanes]) == need[lanes]
            lanes, words = lanes[passed], words[passed]
        admitted += len(lanes)
        count, peak, compared, matched = walk(query, lanes, h, words & END, link)
        reads += count
        banks += peak
        comparisons += compared
        hits.extend(matched)
    assert sorted(hits) == expected
    return (reads, banks, comparisons, admitted, extra, extra_banks, seed_loads, seed_banks, setup)


def event_check(n):
    # Fix the exchange order by relabeling. Every pending restoration may
    # run before or after the next exchange, even after several later ones.
    def visit(i, head, pending):
        if i == n and not pending:
            assert head == (((1 << n)-1) << 12) | (n-1)
            return 1
        count = 0
        if i < n:
            assert head & END == (i-1 if i else END)
            new = (1 << (12+i)) | i
            later = pending+(head & ~END,) if i else pending
            count += visit(i+1, new, later)
        for j, mask in enumerate(pending):
            count += visit(i, head | mask, pending[:j]+pending[j+1:])
        return count
    return visit(0, END, ())


def controls(seeds):
    print("All restore interleavings for occupancies 1 to 5", *(event_check(n) for n in range(1, 6)))
    # Enumerate all rounded low 16 bits in the last complete class.
    saved = np.arange(2**32-65536, 2**32, 4, dtype=np.uint64).astype(np.uint32)
    for delta in range(13):
        query = saved+np.uint32(delta)
        for arm in ("cascade", "single"):
            need = secondary(query, arm)
            for low in range(4):
                assert np.all((marks(saved+np.uint32(low), arm) & need) == need)
    assert requests(np.array([0, 1, 2]), np.array([0, 0, 32])) == (1, 2)
    assert requests(np.array([0, 1, 2]), np.array([0, 0, 32]), True) == (1, 3)
    left = np.full(SIDE, 1 << 20, dtype=np.uint32)
    # Spread the remaining rows out so only the first few can hit the test edges.
    left[9:] += (LANES[9:] % BUCKETS) << 22
    left[:9] = [0, 0, 512, 12, 60, 4092, 65535, SPAN-4, 2**32-1]
    query = np.full(SIDE, 200000, dtype=np.uint32)
    query[:10] = [0, 12, 16, 64, 512, 4096, 65536, SPAN, 8, 523]
    expected = inline.oracle(left, query)
    table = lists(left)
    for arm in ARMS:
        score(left, query, table, arm, seeds, expected)
    need = secondary(query[1:2], "cascade")[0]
    assert (marks(left[2:3], "cascade")[0] & need) != need
    assert (1, 0) in expected and (1, 1) in expected
    head, link, _ = table
    link[head[0]] = SIDE
    try:
        score(left, query, table, "control", seeds, expected)
    except ValueError:
        print("Detected missing restore and corrupt pointer, verified duplicate and wrapped matches")
    else:
        raise AssertionError("lost pointer guard")


def evaluate(rows, seeds):
    scores = []
    for left, query, checks in rows:
        expected = inline.oracle(left, query)
        assert len(expected) == checks
        table = lists(left)
        scores.append([score(left, query, table, arm, seeds, expected) for arm in ARMS])
    print("Probes, exact pairs", len(rows)*SIDE, rows["checks"].sum())
    values = np.array(scores)
    passed = np.ones(len(ARMS), dtype=bool)
    for label, group in (("8-9", values[:32]), ("10-11", values[32:]), ("pooled", values)):
        totals = group.sum(axis=0)
        base, base_banks, compared = totals[0, :3]
        for i, arm in enumerate(ARMS):
            reads, banks, checks, admitted, extra, atomic, loads, traffic, setup = totals[i]
            cost = reads+extra+loads
            service = banks+atomic+traffic
            register = reads+extra+setup
            print(label, arm, *totals[i], "saved", *(round(1-n/d, 6) for n, d in
                  ((cost, base), (service, base_banks), (register, base), (banks+atomic+setup, base_banks))))
            if label != "pooled":
                target = 80 if arm == "cascade" else 90
                passed[i] &= (100*reads <= target*base and checks < compared and
                              min(cost, register) < base and 100*min(reads+loads, reads+setup) <= target*base)
    print("Raw gates", [arm for arm, ok in zip(ARMS, passed) if ok])
    return any(passed)


def sample(folder, plan, dtype, positions):
    result = run([folder/"capture"], input=plan+array("Q", positions).tobytes(),
                 stdout=PIPE, check=True, timeout=30)
    rows = np.frombuffer(result.stdout, dtype=dtype)
    assert len(rows) == 64
    print("Tag SHA-256", sha256(result.stdout).hexdigest())
    return rows


def main():
    if not __debug__:
        raise RuntimeError("enable all experiment checks")
    seeds = np.array(choose_bank(), dtype=np.uint32)
    controls(seeds)
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        plan, _, _ = wave.graph.build(folder)
        original = capture(folder, wave.headers(data, fast=True), plan)
        assert sha256(original.tobytes()).hexdigest() == inline.ARCHIVE
        starts = dict.fromkeys(start for panel, start, _ in roots.schedule() if panel >= 8)
        sequences = [wave.passing(start, 24)[1] for start in starts]
        assert len({row[i] for row in sequences for i in (0, 1, -2, -1)}) == 256
        second = sample(folder, plan, original.dtype, (row[1] for row in sequences))
        if evaluate(second, seeds):
            evaluate(sample(folder, plan, original.dtype, (row[-2] for row in sequences)), seeds)


if __name__ == "__main__":
    main()
