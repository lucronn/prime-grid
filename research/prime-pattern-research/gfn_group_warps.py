"""Count masked warp operations and check a table-free variant of the grouped powers."""

from array import array
from contextlib import redirect_stdout
from itertools import batched
from math import ceil
from struct import iter_unpack

from gfn_group_seeds import RADIX, controls, schedule


def assembly(words):
    seeds, *ends = words[:6]
    start = seeds+1
    stages = []
    for end in ends:
        stages.append(ceil((end-start)/32))
        start = end
    outputs = words[1030:3430]
    extra = [bool(code >> 20) for code in outputs]
    assert len(outputs) == 2400 and 416 % 32 == 0
    total = sum(stages)+len(outputs)//32
    raw = sum(any(warp) for warp in batched(extra, 32))
    order = sorted(range(len(outputs)), key=extra.__getitem__)
    grouped = sum(any(extra[i] for i in warp) for warp in batched(order, 32))
    assert grouped == ceil(sum(extra)/32)
    # The physical values fit in 18 bits. Keep the original rank in the high bits.
    assert max(words[3430:]) < 1 << 18
    packed = [(outputs[i], (i << 18) | words[3430+i]) for i in order]
    restored = [None]*len(outputs)
    for code, word in packed:
        assert word < 1 << 32 and restored[word >> 18] is None
        restored[word >> 18] = (code, word & ((1 << 18)-1))
    assert restored == list(zip(outputs, words[3430:], strict=True))
    print("Node warps, three-term outputs, mixed and grouped extra warps",
          stages, sum(extra), raw, grouped)
    return total+raw, total+grouped


def ladder_warps(primes):
    """Mirror the conditional multiply and obligatory square for each exponent bit."""
    square = product = 0
    for warp in batched(primes, 32):
        union = 0
        for p in warp:
            if p != 2:
                union |= p-2
        square += union.bit_length()
        product += union.bit_count()
    return square, product


def dynamic_table(groups, table, positions):
    """Recompute CRT contributions using 22-bit offsets and two 11-bit constants."""
    checked = windows = 0
    for row in groups:
        for prime, offset, cofactor in row:
            base_shift = pow(1 << 24, -1, prime)
            initial = -RADIX*base_shift*pow(cofactor, -1, prime) % prime
            reciprocal = (2**32-1)//prime

            def reduce(x):
                r = x-((x*reciprocal) >> 32)*prime
                return r-prime if r >= prime else r

            def evaluate(j, packed):
                factor = reduce(j+(packed & 2047))
                power = prime-2
                value = packed >> 11
                while power:
                    if power & 1:
                        value = reduce(value*factor)
                    power >>= 1
                    if power:
                        factor = reduce(factor*factor)
                return value

            for j in range(prime):
                assert evaluate(j, (initial << 11) | base_shift) == table[offset+j]
                checked += 1
            for k in positions:
                j = k & ((1 << 22)-1)
                beta = (k-j+base_shift) % prime
                assert evaluate(j, (initial << 11) | beta) == table[offset+k % prime]
                windows += 1
    assert checked == len(table)
    print("On-demand residues including forbidden zeros and window checks", checked, windows)


def table_sectors(groups, positions):
    # Aligned uint16 table. Distinct factor slots execute separate loads.
    requests = []
    for k in positions:
        count = 0
        for warp in batched(groups, 32):
            for slot in range(3):
                indices = [row[slot] for row in warp if len(row) > slot]
                sectors = {(offset+k % p)//16 for p, offset, _ in indices}
                count += len(sectors)
        requests.append(count)
    print("CRT sectors, min, mean and max", min(requests), sum(requests)/len(requests), max(requests))
    assert max(requests) <= 304


def study():
    with redirect_stdout(None):
        data, units, _, _ = schedule()
    stop = 2*5830*4
    metadata = array("I", data[:stop])
    a, b = metadata[:5830], metadata[5830:]
    groups = []
    for words in iter_unpack("<17I", data[stop:stop+135*68]):
        row = [words[2+i*5:5+i*5] for i in range(words[1])]
        groups.append(row)
    table = array("H", data[-2*283_076:])
    pilot, edges = controls(units)
    table_sectors(groups, pilot+edges)
    dynamic_table(groups, table, pilot+edges)
    inverse = [code & 65535 for code in b[6+1:6+1+b[0]]]
    active = sorted(p for row in groups for p, _, _ in row)
    assert active == sorted(set(inverse)-{2})
    old_small, new_small = ladder_warps(inverse), ladder_warps(active)
    print("Old and on-demand modular square and multiply warps", old_small, new_small)
    trimmed = sum(new_small)-ceil(len(active)/32)
    print("On-demand warps with final square omitted", trimmed)
    assert trimmed < sum(old_small)

    left = assembly(a)
    right = assembly(b)
    original = 24*(ceil(a[0]/32)+ceil(b[0]/32))
    expansion = sum(ceil(ops/32) for ops in (168+1, 254+1, 80))
    assert expansion == 17
    aligned = 8*21+5*23+expansion
    # One inverse lane touches the final forward warp. Count either a common
    # masked loop or two independently compiled divergent paths there.
    merged = 7*21+6*23+expansion
    split = 8*21+6*23+expansion
    assert (original, aligned, merged, split) == (504, 300, 302, 323)
    print("Seed warps: original, aligned, unaligned merged and split", original, aligned, merged, split)
    for order, x, y in zip(("original", "partitioned"), left, right, strict=True):
        old = original+x+y
        new = aligned+x+y
        print(order, "assembly warps, old, new, saved %, exceeds 25% saving", x+y, old, new,
              round(100*(1-new/old), 7), 4*new < 3*old)
        assert old-new == 204


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable residue and schedule checks")
    study()
