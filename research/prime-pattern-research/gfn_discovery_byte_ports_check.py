"""Verify the two-word transpose at both ports of the eight-point byte tile."""

from itertools import product
from math import prod
from random import Random
from unittest.mock import patch

import gfn_discovery_tiles as tiles


def slot(branch, lower, column):
    """Independent bit placement for a logical word, in 32-bit units."""
    # j = 16h + 4t + v and column = 8*copy + g. Bank bit 3
    # mixes the high bit of g with the low bit of t.
    return ((lower & 1) | ((column & 3) << 1)
            | (((column ^ branch) & 4) << 1) | ((branch & 8) << 1)
            | ((branch & 3) << 5) | ((branch & 16) << 3)
            | ((branch & 4) << 6) | ((column & 8) << 6) | ((lower >> 1) << 10))


def outer(warp, thread, register):
    copy, pair = divmod(warp, 8)
    g, t = divmod(thread, 4)
    group, component = divmod(register, 2)
    h, v = divmod(group, 4)
    tag = (4*(t+4*h)+v, 2*pair+component, 8*copy+g)
    base = 1024*pair+512*copy+256*(t % 2)+2*(g ^ (4*t))
    return tag, base+32*group+component


def inner(warp, thread, register, forward):
    copy, group = divmod(warp, 8)
    h, v = divmod(group, 4)
    part, g = divmod(thread, 8)
    t = 2*(part % 2)+part//2
    branch = 4*(t+4*h)+v
    # The expected register permutation comes from the physical parent
    # and child orientations, independently of the warp's address mask.
    if forward:
        expected = 8*tiles.swap(4, branch//2)+4*tiles.swap(5, branch)
    else:
        expected = 8*tiles.swap(5, branch)
    tag = (branch, register ^ expected, 8*copy+g)
    mask = 4*(v ^ (2*h)) if forward else 8*(v % 2)
    base = 512*copy+256*(part//2)+32*group+2*(g ^ (4*t))
    return tag, base+1024*((register ^ mask)//2)+register % 2


def packet_table(port):
    """Audit aligned lane pairs, including every 16-lane service group."""
    table = {}
    groups = damaged = 0
    for warp, pair, first in product(range(16), range(8), (0, 16)):
        banks, unmixed = set(), set()
        for lane in range(first, first+16):
            words = [port(warp, lane, 2*pair+i) for i in (0, 1)]
            (tag, address), (other, second) = words
            assert tag[1] % 2 == 0 and other == (tag[0], tag[1]+1, tag[2])
            assert address % 2 == 0 and second == address+1
            for key, word in words:
                assert word == slot(*key) and 0 <= word < 8192 and word not in table
                table[word] = key, warp, lane
                banks.add(word % 32)
                unmixed.add((word % 32) ^ (2*(key[0] & 12)))
        assert len(banks) == 32
        groups += 1
        damaged += len(unmixed) != 32
    assert len(table) == len({key for key, _, _ in table.values()}) == 8192
    assert groups == damaged == 256
    return table


def check_image():
    """Image requests are scalar. Only the shared accesses use adjacent pairs."""
    requests = 0
    for pitch, half in product((tiles.PITCH, tiles.WIDTH), (0, 16)):
        seen = set()
        for warp, register in product(range(16), repeat=2):
            addresses = set()
            for thread in range(32):
                (branch, lower, column), _ = outer(warp, thread, register)
                row = 16*branch+lower
                assert 0 <= row < 512 and 0 <= column < 16
                addresses.add(row*pitch+half+column)
                # The tile's two input steps supply indices t and t+4.
                # The two scalar stages use all four v of each i locally.
                i, v = divmod(branch, 4)
                assert i % 4 == thread % 4 and column % 8 == thread//4
                assert row == 64*i+16*v+lower
            assert len(addresses) == 32 and seen.isdisjoint(addresses)
            assert len({a//8 for a in addresses}) == 4
            assert len({a//32 for a in addresses}) == 4
            seen.update(addresses)
            requests += 1
        assert len(seen) == 8192
    print("Scalar image requests, sectors and 128-byte lines per request", requests, 4, 4)


def check_ports():
    outer_table = packet_table(outer)
    for forward in (True, False):
        table = packet_table(lambda w,t,r: inner(w,t,r,forward))
        same_warp = same_thread = wrong_mask = 0
        for word, (key, warp, thread) in table.items():
            tag, owner, lane = outer_table[word]
            assert tag == key
            same_warp += warp == owner
            same_thread += (warp, thread) == (owner, lane)
            branch, lower, column = key
            flipped = slot(branch, lower ^ 8, column)
            wrong_mask += outer_table[flipped][0] != key
        assert (same_warp, same_thread, wrong_mask) == (1024, 128, 8192)
        print("Forward" if forward else "Inverse", "words, same warp, same thread,"
              " packets per port, bank groups per port", len(table), same_warp,
              same_thread, len(table)//2, 256)


def check_transform():
    """Use the existing direct byte-tile control with a full polynomial reference."""
    q = tiles.FIELDS[0]
    factor = tiles.FACTORS[0]
    forward, inverse = (tiles.Tile(q, matrix) for matrix in tiles.matrices(q, factor))
    scale = 512*pow(tiles.R, 5, q)*pow((tiles.N//8)*(prod(tiles.FIELDS)//q), -1, q) % q
    rng = Random(300302512)
    data = [[rng.randint(-255,255) for _ in range(512)] for _ in range(16)]
    with patch.object(tiles, "slot", slot):
        assert tiles.block(forward, inverse, scale, data) == 0
        damaged = tiles.block(forward, inverse, scale, data, omit_flip=True)
    assert damaged > 0
    print("Direct-control coefficients and damaged outputs without the upper flip", 8192, damaged)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertion checks")
    check_image()
    check_ports()
    check_transform()
