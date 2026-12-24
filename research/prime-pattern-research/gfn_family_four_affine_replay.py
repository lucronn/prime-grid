"""Paired synthetic test of the two direct four-mark formulas."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import gfn_family_four_affine as affine
import gfn_family_four_cascade as replay
import gfn_family_four_mask_formula_bound as progression
from gfn_family_four_filter_model import SIDE, SPAN, capture, roots, wave
from gfn_family_four_inline import ARCHIVE, oracle

IMMEDIATE = 0x54834231
RULES = ("control", "common", "affine", "progression")


def direct(tags, rule, insert):
    c = (tags >> 16) & 63
    one = np.uint32(1)
    if rule == "affine":
        byte = np.uint32(IMMEDIATE) >> ((c >> 4)*8)
        slope = 2*(c & 15)+1
        # Only the low five product bits can affect either shift.
        a = (2*slope*byte) & 31
        b = (2*slope*(byte >> 4)) & 31
        mask = one | (one << slope) | (one << a) | (one << b)
    else:
        assert rule == "progression"
        x, y = c & 7, c >> 3
        mask = one | (one << (24+x)) | (one << (1+2*y)) | (one << (2+2*(x ^ y)))
    shift = (tags >> 11) & 31
    mask = (mask << shift) | (mask >> ((-shift) & 31))
    if insert:
        mask |= np.where(tags % 2048 >= 2036, (mask << 1) | (mask >> 31), np.uint32(0))
    else:
        mask[tags % 65536 < 12] = 0
    return mask


def controls(banks):
    start = np.arange(2048, dtype=np.uint32)*2048+np.uint32(2**32-SPAN)
    for rule, bank in banks.items():
        for offset in (0, 11, 12, 2035, 2036, 2047):
            values = start+np.uint32(offset)
            for insert in (False, True):
                assert np.array_equal(direct(values, rule, insert), replay.rotated(values, bank, insert)[0])
    left = (np.arange(SIDE, dtype=np.uint32)*1219193)
    query = left & np.uint32(0xfffffffc)
    left[:7] = [2047, 2044, 4092, 65532, SPAN-4, 2**32-4, 2**32-1]
    query[:7] = [2048, 2056, 4096, 65536, SPAN, 0, 8]
    expected = oracle(left, query)
    assert len(expected) >= SIDE+4
    scores(left, query, expected, banks)
    print("Duplicate, wrapped, cell and bucket control pairs", len(expected))


def scores(left, query, expected, banks):
    table = replay.lists(left)
    result = []
    for rule in RULES:
        arm, bank = rule, None
        if rule in banks:
            # Reuse the bank replay for the list walk only. Both direct
            # expressions must reproduce the entire stored and queried arrays.
            bank = banks[rule]
            arm = "bank64"
            for values, insert in ((left, True), (query, False)):
                actual = direct(values, rule, insert)
                assert np.array_equal(actual, replay.rotated(values, bank, insert)[0])
        result.append(replay.score(left, query, table, arm, bank, expected)[:4])
    return result


def evaluate(rows, banks):
    records = []
    for left, query, checks in rows:
        expected = oracle(left, query)
        assert len(expected) == checks
        records.append(scores(left, query, expected, banks))
    print("Queries and exact pairs", len(rows)*SIDE, rows["checks"].sum())
    passed = np.ones(2, dtype=bool)
    for name, group in (("8-9", records[:32]), ("10-11", records[32:]), ("all", records)):
        total = np.sum(group, axis=0)
        base, common = total[:2]
        for i, rule in enumerate(RULES):
            reads, banks_used, comparisons, admitted = total[i]
            print(name, rule, reads, banks_used, comparisons, admitted,
                  "read and bank saving", *(1-total[i, :2]/base[:2]))
            if i < 2:
                continue
            if name == "all":
                passed[i-2] &= np.all(total[i, :2] < common[:2])
            else:
                passed[i-2] &= (10*reads <= 9*base[0] and 20*banks_used <= 19*base[1]
                                and comparisons < base[2])
    print("Gates", dict(zip(RULES[2:], map(bool, passed), strict=True)))
    return passed


def main():
    if not __debug__:
        raise RuntimeError("enable all formula checks")
    banks = {"affine": np.array([affine.seed(IMMEDIATE, i) for i in range(64)], dtype=np.uint32),
             "progression": np.array(progression.choose(), dtype=np.uint32)}
    controls(banks)
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        plan, _, _ = wave.graph.build(folder)
        original = capture(folder, wave.headers(data, fast=True), plan)
        assert sha256(original.tobytes()).hexdigest() == ARCHIVE
        starts = dict.fromkeys(start for panel, start, _ in roots.schedule() if panel >= 8)
        sequences = [wave.passing(start, 24)[1] for start in starts]
        assert len({row[i] for row in sequences for i in (0, 1, 2, -3, -2, -1)}) == 384
        third = replay.sample(folder, plan, original.dtype, (row[2] for row in sequences))
        first = evaluate(third, banks)
        if first.any():
            later = replay.sample(folder, plan, original.dtype, (row[-3] for row in sequences))
            print("Confirmed", (first & evaluate(later, banks)).tolist())


if __name__ == "__main__":
    main()
