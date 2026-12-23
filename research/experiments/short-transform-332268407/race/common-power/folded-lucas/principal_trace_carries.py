"""Exact folded words from the fixed Lucas seed after multiple wraps."""

from collections import Counter
from hashlib import sha256
from random import Random
from struct import pack
from time import process_time

from flint import ctx, fmpz

from principal_trace_fold import WIDTH, MASK, exponents, read, step, trace

MIDDLE = 255_009_441
SHARED = 0xAA4FC7AEA28A0A1F
BENCHMARKS = (332_268_407, 337_223_773)


def section(raw, start, size):
    # The section is contained in one p-bit chunk. Beyond the top, pad by zero.
    pos, shift = divmod(start, 8)
    length = (size+shift+7)//8
    return (int.from_bytes(raw[pos:pos+length], "little") >> shift) & ((1 << size)-1)


def circular(raw, p, block, offset, width):
    first = min(p-offset, width)
    low = section(raw, block*p+offset, first)
    if first == width:
        return low
    return low + (section(raw, block*p, width-first) << first)


def word(raw, length, p, offset):
    """Rotate each chunk and bound the end-around carry by top-limb inspection."""
    assert WIDTH <= p and 0 <= offset <= p-WIDTH
    count = (length+p-1)//p
    low = sum(read(raw, p*k+offset) for k in range(count))
    depth = min(p, WIDTH)
    while depth < p:
        start = (offset-depth) % p
        top = sum(circular(raw, p, k, start, depth) for k in range(count))
        carry = top >> depth
        if (top+count) >> depth == carry:
            return (low+carry) & MASK, depth
        depth = min(2*depth, p)
    exact = sum(circular(raw, p, k, offset, p) for k in range(count))
    return (exact % ((1 << p)-1)) & MASK, depth


def controls():
    rng = Random(332_268_407)
    visits = Counter()
    checked = 0
    for p in (67, 89, 127, 137, 257, 523, 1021):
        modulus = (1 << p)-1
        cases = [(k*modulus+delta, (k*modulus+delta) % modulus)
                 for k in (1, 2, 11) for delta in (-1, 0, 1)]
        cases += [(value, value % modulus)
                  for count in (2, 3, 5, 11, 32) for _ in range(16)
                  for value in [rng.getrandbits(count*p)]]
        y = 4
        for j in range(13):
            if j >= 6:
                cases.append((int(trace(j)), y))
            y = step(y, modulus)
        for value, expected in cases:
            size = value.bit_length()
            raw = value.to_bytes((size+7)//8, "little")
            for offset in {0, 1, p-WIDTH, (p-WIDTH)//2, rng.randrange(p-WIDTH+1)}:
                got, depth = word(raw, size, p, offset)
                assert got == (expected >> offset) & MASK
                visits["64" if depth == WIDTH else "full" if depth == p else "extended"] += 1
                checked += 1
    assert len(visits) == 3
    print("Small direct comparisons and lookbacks", checked, dict(visits))


def full():
    ps = exponents()
    start = process_time()
    value = trace(29)
    size = value.bit_length()
    assert size == 1_020_037_890
    raw = int(value).to_bytes((size+7)//8, "little")
    setup = process_time()
    digest = sha256()
    previous = None
    changes = []
    columns = [set() for _ in range(4)]
    carries = Counter()
    samples = {}
    chunks = Counter()
    for p in ps:
        chunks[(size+p-1)//p] += 1
        words = []
        for col, offset in enumerate((0, 101_010_101, MIDDLE, p-WIDTH)):
            result, depth = word(raw, size, p, offset)
            columns[col].add(result)
            carries[depth] += 1
            words.append(result)
        digest.update(pack("<I4Q", p, *words))
        if previous is not None:
            changes.append((words[2] ^ previous).bit_count())
        previous = words[2]
        if p in BENCHMARKS:
            samples[p] = words
    end = process_time()
    assert digest.hexdigest() == "626ba6cf1bb1d10db84923ae9b2093b7544ce49ddef1f5e78ee7b1845c312363"
    assert [len(c) for c in columns] == [39_197, 38_936, 38_832, 39_197]
    assert carries == {WIDTH: 4*len(ps)}
    assert SHARED not in columns[2]
    tail = [p for p in ps if p+MIDDLE >= size]
    assert len(tail) == 366 and tail[0]+MIDDLE-size >= WIDTH
    assert changes[1-len(tail):] == [0]*(len(tail)-1)
    print("Mean middle XOR population excluding the repeated tail",
          sum(changes)/(len(ps)-len(tail)))
    print("Bits, bytes, chunk populations, lookback counts", size, len(raw), dict(chunks), dict(carries))
    print("Distinct words by position, matches to step 28 middle", [len(c) for c in columns],
          int(SHARED in columns[2]))
    print("Consecutive middle XOR population min, mean, max",
          min(changes), sum(changes)/len(changes), max(changes))
    print("Sorted <I4Q> digest", digest.hexdigest())
    del raw
    for p in BENCHMARKS:
        # A direct FLINT integer remainder uses neither sections nor rotation.
        exact = value % ((fmpz(1) << p)-1)
        expected = [int((exact >> offset) & MASK) for offset in (0, 101_010_101, MIDDLE, p-WIDTH)]
        assert expected == samples[p]
        print("Direct check", p, [format(v, "016x") for v in expected])
        del exact
    print("CPU s setup, read, direct controls",
          [round(v, 4) for v in (setup-start, end-setup, process_time()-end)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    controls()
    full()
