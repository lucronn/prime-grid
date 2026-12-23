"""A shared fixed-seed Lucas checkpoint across the archived Mersenne exponents."""

import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
from struct import pack
from time import process_time

from flint import ctx, fmpz

from principal_trace_signs import step

POOL = Path(__file__).resolve().parents[2] / "broad-screen" / "refresh-8m"
WIDTH = 64
MASK = (1 << WIDTH)-1
STEPS = 28


def exponents():
    receipts = POOL / "receipts"
    raw = (receipts / "manifest.json").read_bytes()
    summary = json.loads((POOL / "result.json").read_bytes())
    assert sha256(raw).hexdigest() == summary["sources"]["manifest_sha256"]
    manifest = json.loads(raw)
    pool = set()
    for name in ("short.csv", "pm1.csv", "deep.csv"):
        data = gzip.decompress((receipts / (name+".gz")).read_bytes())
        assert sha256(data).hexdigest() == manifest[name]["sha256"]
        for row in csv.DictReader(data.decode().splitlines()):
            assert not row["PRP status"] and not row["LL status"]
            pool.add(int(row["Exponent"]))
    assert len(pool) == summary["counts"]["distinct"] == 39_197
    assert all(fmpz(p).is_prime() for p in pool)
    return sorted(pool)


def trace(depth):
    value = fmpz(4)
    for _ in range(depth):
        value = value*value - 2
    return value


def read(raw, offset):
    i, shift = divmod(offset, 8)
    return (int.from_bytes(raw[i:i+9], "little") >> shift) & MASK


def prepare(value, smallest):
    size = value.bit_length()
    assert smallest < size < 2*smallest-2
    raw = int(value).to_bytes((size+7)//8, "little")
    # A zero above the maximum possible high summand kills every carry.
    first = size-smallest
    while read(raw, first) & 1:
        first += 1
    assert first+1 < smallest
    # A second zero guarantees the sum cannot equal 2^p-1.
    assert first+1+WIDTH <= smallest and read(raw, first+1) != MASK
    return raw, first+1


def window(raw, p, offset, common):
    """Word starting at offset in the canonical residue, plus carry lookbacks."""
    assert 0 <= offset <= p-WIDTH
    if offset >= common:
        return read(raw, offset), 0
    start = offset
    scans = 0
    carry = 0
    while start:
        width = min(WIDTH, start)
        start -= width
        mask = (1 << width)-1
        pair = (read(raw, start) & mask) + (read(raw, p+start) & mask)
        scans += 1
        if pair != mask:
            carry = int(pair > mask)
            break
    return (read(raw, offset)+read(raw, p+offset)+carry) & MASK, scans


def small():
    count = multi = 0
    for depth in range(7, 12):
        value = trace(depth)
        size = value.bit_length()
        smallest = 3*size//4
        raw, common = prepare(value, smallest)
        for p in range(smallest, size+101, 13):
            modulus = (1 << p)-1
            y = 4
            for _ in range(depth):
                y = step(y, modulus)
            assert y == int(value) % modulus
            for offset in range(0, p-WIDTH+1, 17):
                predicted, scans = window(raw, p, offset, common)
                assert predicted == (y >> offset) & MASK
                count += 1
                multi += scans > 1
    # Explicit carry through two all-one sums.
    p = 640
    value = fmpz((1 << 192)-1 + (1 << p) + (1 << (p+300)))
    raw, common = prepare(value, p)
    y, scans = window(raw, p, 192, common)
    assert scans == 3 and y == 1
    print("Direct small comparisons, natural multiple lookbacks, forced lookbacks",
          count, multi, scans)


def full():
    ps = exponents()
    t0 = process_time()
    value = trace(STEPS)
    length = value.bit_length()
    t1 = process_time()
    raw, common = prepare(value, ps[0])
    t2 = process_time()
    digest = sha256()
    samples = {}
    lows = set()
    highs = set()
    center = (common+ps[0]-WIDTH)//2
    offsets = [0, 101_010_101, center]
    max_lookback = 0
    for p in ps:
        words = []
        for offset in offsets+[p-WIDTH]:
            result, scans = window(raw, p, offset, common)
            words.append(result)
            max_lookback = max(max_lookback, scans)
        digest.update(pack("<I4Q", p, *words))
        lows.add(words[0])
        highs.add(words[-1])
        if p in (ps[0], 332_268_407, 337_223_773):
            samples[p] = words
    t3 = process_time()
    reduced = sum(p < length for p in ps)
    assert length not in ps
    print("All exponents, minimum, maximum, folded, untouched",
          len(ps), ps[0], ps[-1], reduced, len(ps)-reduced)
    print("Unreduced bits, bytes, common interval [start,end), width",
          length, len(raw), common, ps[0], ps[0]-common)
    assert (length-1)*256 > 8*16_000_000_000 > length*128
    assert (length-1)*512 > 8*(16 << 30) > length*256
    assert digest.hexdigest() == "95256c54000eaf2ed11fe62d8348d3681dc8ea608bcfebfb8153a28a4441d192"
    print("Low and high distinct, center offset, maximum lookback",
          len(lows), len(highs), center, max_lookback)
    print("SHA-256 of sorted <I4Q>", digest.hexdigest())
    assert len(samples) == 3
    for p, words in samples.items():
        # Independent FLINT integer remainder, without the carry shortcut.
        remainder = value % ((fmpz(1) << p)-1)
        expected = [int((remainder >> offset) & MASK) for offset in offsets+[p-WIDTH]]
        assert words == expected
        print("Verified exponent, four words", p, [format(word, "016x") for word in words])
    print("CPU s trace, setup, reads with digest, three direct divisions",
          [round(v, 5) for v in (t1-t0, t2-t1, t3-t2, process_time()-t3)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    ctx.threads = 1
    small()
    full()
