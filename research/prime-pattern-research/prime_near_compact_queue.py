"""Exact bounds and a reduced-size replay of the split-prime queue."""

from collections import Counter, deque
from fractions import Fraction as F
from math import ceil, isqrt

from prime_norm_section_shift import log_bounds


RESIDUES = (1, 7, 11, 13, 17, 19, 23, 29)
SEGMENT = 1 << 16
QUEUES = 1 << 18
WORKSPACE = (64 << 20) + (384 << 10)
CAPACITY = (512 - 8) // 6
LOG2_LO, LOG2_HI = F(69314, 100000), F(69315, 100000)


def pack(prime, offset):
    quotient, residue = divmod(prime, 30)
    code = 8 * quotient + RESIDUES.index(residue)
    assert 0 <= code < 2**32 and 0 <= offset < SEGMENT
    return ((code << 16) | offset).to_bytes(6, "little")


def unpack(record):
    code, offset = divmod(int.from_bytes(record, "little"), SEGMENT)
    return 30 * (code >> 3) + RESIDUES[code & 7], offset


def first(prime, residue, start):
    index = (prime * prime - 1) // 8
    if residue == 7:
        index += ((6 * prime % 8) * prime - 6) // 8
    if index < start:
        index += ((start - index + prime - 1) // prime) * prime
    return index


def width_checks(limit):
    assert 8 * (limit // 30) + 7 < 2**32
    assert limit + SEGMENT - 1 < 2**34
    assert ceil(F(limit, SEGMENT)) < QUEUES
    assert limit**2 + 8 * limit < 2**68
    assert ((limit**2 // 8 + limit) // SEGMENT) < 2**49
    probes = 0
    for boundary in (SEGMENT, 2**32, 2**33, limit):
        for residue in RESIDUES:
            prime = boundary - (boundary - residue) % 30
            for offset in (0, 1, SEGMENT - 2, SEGMENT - 1):
                assert unpack(pack(prime, offset)) == (prime, offset)
                probes += 1
            for stream in (1, 7):
                for start in (0, 2**63, limit**2 // 8):
                    pos = first(prime, stream, start)
                    label = 8 * pos + stream
                    assert label % prime == 0 and label >= prime**2
                    assert pos >= start
                    assert pos - prime < start or label - 8 * prime < prime**2
                    assert pos < 2**65 and label < 2**68
    assert (limit - 1) >> 1 >= 2**32
    return probes


def bounds(depth_eighths):
    limit = 1 << depth_eighths
    for _ in range(4):
        limit = isqrt(limit)
    limit += 1
    assert (limit - 1)**16 < 2**depth_eighths <= limit**16
    log_lo = F(depth_eighths, 16) * LOG2_LO
    count = ceil(limit / log_lo * (1 + F(3, 2) / log_lo))
    blocks = ceil(F(count, CAPACITY)) + QUEUES + 2
    peak = 512 * blocks + WORKSPACE
    setup = F(2 * ((limit + 1) // 2), 10**7) + F(2 * count, 10**6)
    assert blocks < 2**32 and peak < 2**32 and setup < 3600
    checks = width_checks(limit)
    print(depth_eighths / 8, "limit", limit, "count", count, "blocks", blocks,
          "peak", peak, "spare", 2**32 - peak, "setup_s", float(setup),
          "jump", ceil(F(limit, SEGMENT)), "codec", checks)
    return count, peak


def rates(count, direct_count):
    positions = 2**58
    small_lo = 16 * LOG2_LO
    small_hi = 16 * LOG2_HI
    large_hi = F(135, 4) * LOG2_HI
    # Bound the product at 2^33.75 itself, before rounding up the base limit.
    def upper(log_x):
        return F(1782, 1000) * (log_x + 1 / (2 * log_x))

    lower = F(1781, 1000) * (small_lo - 1 / (2 * small_lo))
    direct = log_bounds(upper(small_hi) / 2)[1] + F(2 * direct_count, positions)
    queued = log_bounds(upper(large_hi) / lower)[1] + F(2 * count, positions)
    emitted = 4 / (57 * LOG2_LO)
    assert direct < F(24, 10) and queued < F(76, 100)
    assert F(direct_count, SEGMENT) < F(101, 1000) and emitted < F(11, 100)
    print("upper direct, queued, emitted", float(direct), float(queued), float(emitted))
    overhead = 3 + F(11, 100) * 5 + F(24, 10) * F(3, 2)
    overhead += F(101, 1000) * 8 + F(10000, SEGMENT)
    for budget, price in ((10, 15), (20, 40), (50, 120)):
        cost = (overhead + F(76, 100) * price) / 2
        assert cost < budget
        print("ns/queued", price, "ns/odd", float(cost), "budget", budget)


def direct_sieve(stop):
    flags = bytearray([1]) * stop
    flags[:2] = bytes(2)
    for p in range(2, isqrt(stop - 1) + 1):
        if flags[p]:
            flags[p*p::p] = bytes(1 + (stop - 1 - p*p) // p)
    return flags


def replay(low, high, residue, bases, stats, ring=32):
    size, capacity = 32, 3
    assert low % (8 * size) == high % (8 * size) == 0
    if isqrt(high - 1) > size * (ring - 1):
        raise ValueError("ring too short")
    queues = [deque() for _ in range(ring)]
    start, stop = low // 8, high // 8
    direct = {}
    active = live = blocks = next_base = 0
    output = bytearray()

    def schedule(prime, index):
        nonlocal live, blocks
        if index >= stop:
            stats["omitted"] += 1
            return
        target, offset = divmod(index, size)
        assert current <= target < current + ring
        queue = queues[target % ring]
        if not queue or len(queue[-1]) == capacity:
            queue.append(deque())
            blocks += 1
            stats["allocated"] += 1
        queue[-1].append(pack(prime, offset))
        live += 1
        assert live <= active and blocks <= (live + capacity - 1) // capacity + ring + 2
        stats["wraps"] += target // ring > current // ring
        stats["peak"] = max(stats["peak"], blocks)

    for left in range(start, stop, size):
        current = left // size
        flags = bytearray([1]) * size
        if left == 0 and residue == 1:
            flags[0] = 0
        while next_base < len(bases):
            p = bases[next_base]
            if (p*p - 1) // 8 >= left + size:
                break
            next_base += 1
            index = first(p, residue, start)
            assert left <= index < left + size + p
            if p <= size:
                direct[p] = index - left
            else:
                active += 1
                stats["delayed"] += index >= left + size
                schedule(p, index)
        for p, offset in direct.items():
            while offset < size:
                flags[offset] = 0
                offset += p
            direct[p] = offset - size
        due = queues[current % ring]
        while due:
            head = due[0]
            while head:
                p, offset = unpack(head.popleft())
                live -= 1
                flags[offset] = 0
                assert offset + p >= size
                schedule(p, left + offset + p)
                stats["served"] += 1
            due.popleft()
            blocks -= 1
        output.extend(flags)
    assert live == blocks == 0
    return output


def main():
    log_lo, log_hi = log_bounds(F(2))
    assert LOG2_LO < log_lo < log_hi < LOG2_HI
    for depth in (536, 538, 539, 540):
        count, peak = bounds(depth)
    assert peak + QUEUES * 512 > 2**32
    edges = (0, 65536, 262144, 524288, 655360)
    truth = direct_sieve(edges[-1])
    rates(count, sum(truth[:SEGMENT]))
    bases = []
    for p in range(3, isqrt(edges[-1]) + 1, 2):
        if all(p % d for d in range(3, isqrt(p) + 1, 2)):
            bases.append(p)
    stats = Counter()
    for low, high in zip(edges, edges[1:]):
        for residue in (1, 7):
            output = replay(low, high, residue, bases, stats)
            assert output == truth[low + residue:high:8]
            stats["tested"] += len(output)
            stats["emitted"] += sum(output)
    assert stats["peak"] > 32 and min(stats["wraps"], stats["delayed"]) > 0
    print(dict(stats))
    restricted = [p for p in bases if p % 8 in (1, 7)]
    assert replay(0, edges[1], 1, restricted, Counter())[3] and not truth[25]
    try:
        replay(edges[-2], edges[-1], 7, bases, Counter(), ring=16)
    except ValueError as error:
        assert str(error) == "ring too short"
    else:
        raise AssertionError("undersized ring accepted")


if __name__ == "__main__":
    main()
