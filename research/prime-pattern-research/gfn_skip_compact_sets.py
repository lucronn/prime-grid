"""Derive and test common column-root planes against the original packed header."""

from argparse import ArgumentParser
from pathlib import Path
from struct import iter_unpack
import subprocess
from tempfile import TemporaryDirectory


# Slot zero contains (q,-q). A depth d root with group g occupies slot 2**d + g.
COMMON = {2: ((9, 10), (13, 14)), 32: ((5, 6), (9, 10), (13, 14))}
PRIVATE = {
    2: ((0, 1), (2, 3), (4, 5), (6, 7), (8, 11), (12, 15)),
    32: ((0, 1), (2, 3), (4, 7), (8, 11), (12, 15)),
}
WINGS = 278_880
READ = r"""
#include "gfn_pair_transform.cuh"
#include <cstddef>
#include <cstdio>
using namespace pair_transform;
static_assert(fields == 11 && sizeof(Root) == 8 && sizeof(RootTwin) == 16);
static_assert(sizeof(Bank) == 3879808 && offsetof(Bank,wings) == 278880);
static_assert(sizeof(Bank::stripe) == 16384 && offsetof(Bank,stripe) == 262496);
int main() {
    for (const auto& bank : roots()) {
        if (std::fwrite(bank.stripe, sizeof(bank.stripe), 1, stdout) != 1) return 1;
    }
}
"""


def readout(folder):
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"read.cpp"
        path.write_text(READ)
        exe = path.with_suffix("")
        subprocess.run(["clang++", "-std=c++20", "-O1", "-I", str(folder),
                        str(path), "-o", str(exe)], check=True)
        raw = subprocess.check_output([str(exe)])
    assert len(raw) == 11*16384
    return tuple(iter_unpack("=ii", raw))


def labels(base, i, inverse):
    """Symbolic signed tree nodes, with negative indices denoting negative roots."""
    roots = [0]
    for span, j in ((base, i), (2*base, 2*i), (2*base, 2*i+1)):
        mirror = not (j&1) if inverse else bool(j&2) ^ (span == 32 and j >= 16)
        roots.append(-(2*span-1-j) if mirror else span+j)
    for width in (4, 8):
        span = width*base
        normal = [span+width*i+g for g in range(width)]
        mirror = [span+width*(base-1-i)+g for g in range(width)]
        if base == 2 and (inverse or width == 8):
            # The two wing families orient by sibling in inverse and by quarter in forward.
            for g in range(width):
                negative = not (g&1) if inverse else bool(g&2)
                value = -mirror[width-1-g] if negative ^ bool(i) else normal[g]
                roots.append(-value if negative else value)
        elif width == 4:
            roots.extend((mirror[3] if inverse else normal[0], normal[1],
                          mirror[1], normal[3] if inverse else mirror[0]))
        else:
            roots.extend((mirror[7] if inverse else normal[0], normal[1], mirror[5],
                          normal[3] if inverse else mirror[4], mirror[3] if inverse else normal[4],
                          normal[5], mirror[1], normal[7] if inverse else mirror[0]))
    assert len(roots) == 16
    return roots


def dictionary(q):
    """Evaluate tree labels directly by bit-reversed powers and centered rounding."""
    order = 1 << 19
    assert (q-1) % order == 0
    for seed in range(2, q):
        root = pow(seed, (q-1)//order, q)
        if pow(root, order//2, q) == q-1:
            break
    else:
        raise ValueError("missing field root")
    encoded = {0: (q, -q)}
    for i in range(2, 512):
        exponent = int(f"{i:018b}"[::-1], 2)
        value = pow(root, exponent, q)
        if value > q//2:
            value -= q
        quotient = ((abs(value)<<32)+q//2)//q
        if value < 0:
            quotient = -quotient
        encoded[i] = value, quotient
        encoded[-i] = -value, -quotient
    assert len(set(encoded.values())) == len(encoded)
    return encoded


def grouping(base):
    signatures = [list(zip(*(labels(base, i, inv) for i in range(base)), strict=True))
                  for inv in (False, True)]
    same = {(i, j) for i, x in enumerate(signatures[0])
            for j, y in enumerate(signatures[1]) if x == y}
    assert same == {(0, 0)} | {(k, k) for pair in COMMON[base] for k in pair}
    unique = len(set(signatures[0]+signatures[1]))
    planes = len(COMMON[base])+2*len(PRIVATE[base])
    assert unique == 2*planes-1

    # Construct each plane once, then reconstruct both complete ordered streams.
    packed = []
    restored = []
    for direction, slots in enumerate(signatures):
        rebuilt = [None]*16
        for i, (a, b) in enumerate(COMMON[base]+PRIVATE[base]):
            if not direction or i >= len(COMMON[base]):
                packed.append((slots[a], slots[b]))
            index = i if i < len(COMMON[base]) else i+direction*len(PRIVATE[base])
            rebuilt[a], rebuilt[b] = packed[index]
        assert rebuilt == slots
        restored.append(rebuilt)
    assert len(packed) == planes
    print("Base, common slots, distinct signatures, minimum planes", base, sorted(same), unique, planes)
    return restored, planes


def compare(raw, sets):
    fields = set()
    comparisons = 0
    for offset in range(0, len(raw), 2048):
        q = raw[offset][0]
        fields.add(q)
        encoded = dictionary(q)
        for base, first in ((2, 0), (32, 256)):
            for inv, slots in enumerate(sets[base]):
                for j in range(32):
                    for k, signature in enumerate(slots):
                        twin = 512*inv+first+32*(k//2)+j
                        actual = raw[offset+2*twin+k%2]
                        expected = encoded[signature[j % base]]
                        assert actual == expected, (q, base, inv, j, k, actual, expected)
                        comparisons += 1
    assert len(fields) == 11 and comparisons == 22_528
    print("Checked value/quotient pairs", comparisons)


def footprint(planes):
    size = sum(16*base*n for base, n in planes.items())
    assert size == 7104
    for padding in (0, 32, 64):
        start = WINGS-padding-size
        lines = (start+size-1)//128-start//128+1
        assert start%32 == 0 and lines == (57 if padding == 64 else 56)
        print("Padding, start, line offset, distinct 128-byte lines", padding, start, start%128, lines)
    start = WINGS-size-32
    origins = {32: start, 2: start+16*32*planes[32]}
    assert all(v%128 == 0 for v in origins.values())
    for vector in (False, True):
        union = set()
        requests = 0
        for inv in (0, 1):
            for base in (2, 32):
                for i in range(8):
                    plane = i if i < len(COMMON[base]) else i+inv*len(PRIVATE[base])
                    origin = origins[base]+16*base*plane
                    for warp in range(16):
                        j = {2*warp, 2*warp+1}
                        if vector:
                            j = {4*(warp//2)+k for k in range(4)}
                        addrs = {origin+16*(k%base) for k in j}
                        assert len({a//128 for a in addrs}) == 1
                        sectors = {a//32 for a in addrs}
                        union.update(sectors)
                        requests += len(sectors)
        assert len(union) == 222 and requests == (768 if vector else 512)
        print("Vector, sectors per square, unique per field", vector, requests*22*128, len(union))


def audit(folders):
    sets, planes = {}, {}
    for base in (2, 32):
        sets[base], planes[base] = grouping(base)
    footprint(planes)
    for folder in folders:
        print(folder.name)
        compare(readout(folder), sets)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable root-set checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("folders", type=Path, nargs="+", help="original packed source directories")
    audit(cli.parse_args().folders)
