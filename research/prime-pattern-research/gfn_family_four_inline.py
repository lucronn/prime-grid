"""Replay the first-tag and tail-only bitmap on the archived synthetic joins."""

from array import array
from hashlib import sha256
from pathlib import Path
from random import Random
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np

import gfn_family_four_filter_model as model
from gfn_family_four_filter_model import BUCKETS, SIDE, SPAN, TARGET, signature, wave

END = 4095
ARCHIVE = "46473074a76fba63a8e533a8de14bb9ab4562b4dd481ad25532ab0ed532033c8"
ARMS = ("A", "B", "A'", "C")
ORDERS = ("forward", "reverse", "shuffled")
# Counts per warp include partial warps. The two passes are issued separately.
COLUMNS = ("passes", "heads", "admitted", "links", "maxima", "comparisons", "hits", "issued")


def required(query, partial):
    mask = signature(query, TARGET)
    if partial:
        mask[query % 4096 < 12] &= np.uint32(0xffff)
        mask[query % 65536 < 12] = 0
    else:
        mask[query % 4096 < 12] = 0
    return mask


def oracle(left, query):
    """All (right, left) index pairs by an independent sorted circular search."""
    tags = left.astype(np.int64)//4*4
    order = np.argsort(tags)
    doubled = np.concatenate((tags[order]-2**32, tags[order]))
    right = query.astype(np.int64)
    start = np.searchsorted(doubled, right-12)
    stop = np.searchsorted(doubled, right, side="right")
    return sorted((int(j), int(order[i % len(left)])) for j in np.flatnonzero(stop != start)
                  for i in range(start[j], stop[j]))


class Chains:
    def __init__(self, left, order):
        # A stable bucket sort implements the per-bucket atomic exchange order.
        bucket = left >> 22
        indices = order[np.argsort(bucket[order], kind="stable")]
        groups = bucket[indices]
        begins = np.r_[True, groups[1:] != groups[:-1]]
        ends = np.r_[begins[1:], True]
        packed = ((left >> 2) << 12) | np.arange(len(left), dtype=np.uint32)
        self.head = np.full(BUCKETS, END, dtype=np.uint32)
        self.head[groups[ends]] = packed[indices[ends]]
        self.link = np.full(len(left), END, dtype=np.uint32)
        displaced = indices[:-1][~begins[1:]]
        self.link[indices[~begins]] = packed[displaced]
        self.full = np.zeros(BUCKETS, dtype=np.uint32)
        np.bitwise_or.at(self.full, bucket, signature(left, TARGET))
        self.tail = np.zeros_like(self.full)
        prior = self.link[indices[~begins]]
        np.bitwise_or.at(self.tail, groups[~begins], signature((prior >> 12) << 2, TARGET))
        assert len(displaced) == len(left)-np.count_nonzero(self.head != END)

    def probe(self, query, inline, partial):
        needed = required(query, partial)
        bitmap = self.tail if inline else self.full
        last = query >> 22
        first = (query-np.uint32(12)) >> 22
        warps = np.arange(0, len(query), 32)
        passes = heads = admitted = links = maxima = comparisons = 0
        hits = []
        for bucket, active in ((last, np.ones(len(query), bool)), (first, first != last)):
            if not active.any():
                continue
            passes += np.maximum.reduceat(active, warps).sum()
            admit = active & ((bitmap[bucket] & needed) == needed)
            admitted += admit.sum()
            read_head = active if inline else admit
            heads += np.maximum.reduceat(read_head, warps).sum()
            # A loads an index then d links. B loads the first tag with the
            # head, then d links including the sentinel if the tail passes.
            lengths = np.zeros(len(query), dtype=np.int32)
            lanes = np.flatnonzero(read_head & (self.head[bucket] != END))
            words = self.head[bucket[lanes]]
            depth = 0
            while len(lanes):
                depth += 1
                indices = words & END
                if depth > len(self.link) or np.any(indices >= len(self.link)):
                    raise ValueError("damaged index or cycle")
                comparisons += len(lanes)
                saved = (bucket[lanes] << 22) | ((words >> 12) << 2)
                close = query[lanes]-saved <= 12
                hits.extend(zip(lanes[close].tolist(), indices[close].tolist(), strict=True))
                if inline and depth == 1:
                    follow = admit[lanes]
                    lanes, indices = lanes[follow], indices[follow]
                lengths[lanes] += 1
                words = self.link[indices]
                live = words != END
                words, lanes = words[live], lanes[live]
            links += lengths.sum()
            maxima += np.maximum.reduceat(lengths, warps).sum()
        return (passes, heads, admitted, links, maxima, comparisons, len(hits),
                passes+heads+maxima), sorted(hits)


def controls():
    # Test the two carried groups at every cell of the last bucket including wrap.
    prefixes = np.arange(1024, dtype=np.uint32) << 12
    for edge in (0, 4, 8, 12, 4084, 4088, 4092):
        rounded = prefixes+np.uint32(2**32-SPAN+edge)
        for delta in range(13):
            query = rounded+np.uint32(delta)
            need = required(query, True)
            for low in range(4):
                stored = signature(rounded+np.uint32(low), TARGET)
                assert np.all((need & stored) == need)
    # Two copies behind a distinct head at each edge, including the cyclic one.
    for boundary in (4096, 65536, SPAN, 2**32):
        left = np.array([boundary-4, boundary-1, boundary-2048], dtype=np.uint32)
        query = np.arange(boundary-4, boundary+9, dtype=np.uint64).astype(np.uint32)
        chains = Chains(left, np.arange(len(left)))
        expected = oracle(left, query)
        assert len(expected) == 26
        for inline in (False, True):
            for partial in (False, True):
                assert chains.probe(query, inline, partial)[1] == expected
        chains.tail.fill(0)
        assert chains.probe(query, True, True)[1] != expected
    left = np.array([0, 0, 0], dtype=np.uint32)
    chains = Chains(left, np.arange(3))
    for bad in (3, END-1, END+(1 << 12), int(chains.head[0])):
        chains.link[2] = bad
        try:
            chains.probe(np.array([12], dtype=np.uint32), True, False)
        except ValueError:
            continue
        raise AssertionError("undetected damaged link")
    print("Checked edges, low-bit rounding, duplicate ranks, lost tail, invalid ranks and cycle")


def evaluate(rows, development):
    rng = Random(202612240711)
    scores = np.empty((len(rows), len(ORDERS), len(ARMS), len(COLUMNS)), dtype=np.int64)
    writes = 0
    for n, (left, query, checks) in enumerate(rows):
        expected = oracle(left, query)
        assert len(expected) == checks
        natural = np.arange(SIDE)
        shuffled = list(range(SIDE))
        rng.shuffle(shuffled)
        for k, order in enumerate((natural, natural[::-1], np.array(shuffled))):
            chains = Chains(left, order)
            if k == 0:
                writes += np.count_nonzero(chains.link != END)
            for i, arm in enumerate(ARMS):
                values, actual = chains.probe(query, arm in ("B", "C"), arm in ("A'", "C"))
                assert actual == expected
                scores[n, k, i] = values
    assert np.all(scores[:, :, ::2] == scores[:, :1, ::2])
    total = scores.sum(axis=0)
    if development:
        assert total[0, 0, 2:5].tolist() == [4291, 18590, 14016]
        assert total[0, 0, 6] == 3
    print("Probes, displaced ORs, columns", SIDE*len(rows), writes, *COLUMNS)
    passed = True
    for k, order in enumerate(ORDERS):
        for i, arm in enumerate(ARMS):
            if k == 0 or i % 2:
                print(order, arm, *total[k, i])
        for half in (scores[:32], scores[32:]):
            issued = half[:, k, :, -1].sum(axis=0)
            print(order, "issued", *issued, "saved", *(1-issued[1::2]/issued[::2]))
            passed &= bool(np.all(20*issued[1::2] <= 19*issued[::2]))
    print("Gate", passed)
    return passed


def holdout(folder, plan, dtype):
    starts = list(dict.fromkeys(start for panel, start, _ in model.roots.schedule() if panel >= 8))
    passing = [wave.passing(start, 24)[1] for start in starts]
    last = array("Q", (positions[-1] for positions in passing))
    assert len(set(last)) == 64 and set(last).isdisjoint(row[0] for row in passing)
    result = run([folder/"capture"], input=plan+last.tobytes(), stdout=PIPE,
                 check=True, timeout=30)
    rows = np.frombuffer(result.stdout, dtype=dtype)
    assert len(rows) == 64
    print("Last positions SHA-256", sha256(result.stdout).hexdigest())
    return rows


def main():
    if not __debug__:
        raise RuntimeError("enable replay assertions")
    controls()
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        plan, _, _ = wave.graph.build(folder)
        rows = model.capture(folder, wave.headers(data, fast=True), plan)
        assert sha256(rows.tobytes()).hexdigest() == ARCHIVE
        if evaluate(rows, True):
            evaluate(holdout(folder, plan, rows.dtype), False)


if __name__ == "__main__":
    main()
