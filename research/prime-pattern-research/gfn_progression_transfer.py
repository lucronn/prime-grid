"""Exact 41- and 42-bit hits on all shift-four pairs and the old 40-bit survivors."""

from hashlib import sha256

import numpy as np

from gfn_class_screen import collect_strikes
from gfn_progression_t4 import axes
from gfn_shift_four import PLAN, SIZE, census
from structure import progression_primes


def fold_hits(state, q, hits):
    """Append all sorted hits at q, including duplicate D from different pairs."""
    for pair in hits.tolist():
        i, j = divmod(pair, SIZE)
        for item in (q >> 24, i, j):
            state = ((state ^ item)*1099511628211) & ((1 << 64)-1)
    return state


def transfer_census():
    """Reproduce the original list and its first new strikes through 42 bits."""
    if not __debug__:
        raise RuntimeError("enable the progression and direct-power checks")
    (left, _), (right, _) = axes()
    live = census(left, right)
    assert len(live) == 3_717_087 and PLAN.counts[-1] == 3_600_000
    primes = [q for q in progression_primes(1 << 24, 1 << 42) if q > 1 << 40]
    assert len(primes) == 13_820 and sum(q < 1 << 41 for q in primes) == 4_693
    counts = {41: 0, 42: 0}
    hashes = {41: 0, 42: 0}

    def record(q, hits):
        # The C++ stream is ordered by increasing q, then row-major pair index.
        # Duplicate products on different pairs remain distinct for the device check.
        bits = q.bit_length()
        counts[bits] += len(hits)
        hashes[bits] = fold_hits(hashes[bits], q, hits)

    # collect_strikes checks primality with FLINT, all hits by direct powers
    # on the whole base, and five entire joins with Python integer arithmetic.
    first, raw = collect_strikes(live, primes, left, right, 4, "--shift-four-transfer",
                                 record_hits=record)
    assert sum(counts.values()) == raw
    lines = [f"TRANSFER {b} {counts[b]} {hashes[b]:016x}" for b in (41, 42)]
    print(*lines, sep="\n")
    print("First new k per ascending 40-bit survivor, SHA256 little-endian u32",
          sha256(first.tobytes()).hexdigest())
    print("Prefix, newly removed at 41 and 42, cumulative removals, survivors at 41 and 42")
    for size in (*PLAN.counts, len(live)):
        removed = np.count_nonzero(first[:size])
        later = np.count_nonzero(first[:size] >= 1 << 17)
        earlier = removed-later
        print(size, earlier, later, removed, size-earlier, size-removed)

    for bits in (41, 42):
        index = int(np.argmax((first >= 1 << (bits-25)) & (first < 1 << (bits-24))))
        d = int(live[index])
        q = (int(first[index]) << 24)+1
        assert q.bit_length() == bits and index < PLAN.counts[-1]
        assert pow(16*d, 1 << 23, q) == q-1
        assert all(pow(16*d, 1 << 23, p) != p-1 for p in primes if p < q)
        print("Specimen bits, D, first q, residue", bits, d, q, q-1)
    return lines, left, right, live, first


def transfer():
    """Return the two GPU comparison lines."""
    return transfer_census()[0]


if __name__ == "__main__":
    transfer()
