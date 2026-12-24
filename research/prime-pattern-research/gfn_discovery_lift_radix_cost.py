"""Audit packed radix-four tile addresses and static warp-visit budgets."""

from cmath import exp
from fractions import Fraction
from math import pi
from random import Random

from gfn_discovery_lift_blocks_price import (
    FOLDED, FULL, Layout, SECOND, SPAN, FIRST, prior, quote, saving,
)


def quartic(values, twist, shift):
    a, b, c, d = values
    aa, bb, cc = 2*a, 2*b, 2*c
    h = twist*d
    second = aa*b + cc*h
    third = b*b + aa*c + d*h
    if shift:
        k = twist*c
        return aa*h + bb*k, a*a + c*k + bb*h, second, third
    return a*a + twist*(c*c) + bb*h, second, third, aa*d + bb*c


def check_terminal():
    rng = Random(20261223119)
    trials = 0
    worst = 0.0
    for length in (4, 16, 64, 256, 1024):
        for root in range(length//4):
            twist = exp(1j*(pi/2 + 2*pi*root)/(length//4))
            for shift in (0, 1):
                for _ in range(8):
                    values = [complex(rng.uniform(-1, 1), rng.uniform(-1, 1))
                              for _ in range(4)]
                    direct = [0j]*4
                    for i, x in enumerate(values):
                        for j, y in enumerate(values):
                            power, slot = divmod(i+j+shift, 4)
                            direct[slot] += x*y*twist**power
                    actual = quartic(values, twist, shift)
                    worst = max(worst, *(abs(x-y) for x, y in zip(actual, direct)))
                    trials += 1
    assert worst < 1e-11
    print("Terminal", trials, "maximum absolute error", worst)


def verify_tile(name, vector, threads, registers, phases, exchanges, outer=False):
    """Addresses are in vector units. Each bank transaction covers 128 bytes."""
    group = 32//vector
    assert threads*registers*vector == 8192
    sizes = []
    reference = set()
    for layout in phases:
        indices = {layout(t, r) for t in range(threads) for r in range(registers)}
        assert len(indices) == threads*registers
        assert not reference or indices == reference
        reference = indices
    for index, address in enumerate(exchanges):
        mapping = {address(*coord) for coord in reference}
        assert len(mapping) == len(reference) and min(mapping) == 0
        sizes.append((max(mapping)+1)*vector*4)
        for layout in phases[index:index+2]:
            for r in range(registers):
                for start in range(0, threads, group):
                    banks = {address(*layout(t, r)) % group
                             for t in range(start, start+group)}
                    assert len(banks) == group
    # The outer block takes a strip of an image with 4,096 columns.
    # The fused middle takes an entire row and returns to its first layout.
    for layout in (phases[0], phases[-1]) if outer else (phases[0],):
        for r in range(registers):
            for start in range(0, threads, group):
                slots = []
                for t in range(start, start+group):
                    row, col = divmod(layout_index(layout(t, r)), 16)
                    slots.append((4096 if outer else 16)*row + col)
                assert slots[0] % 16 == 0
                assert slots == list(range(slots[0], slots[0]+16, vector//2))
    print(name, "threads", threads, "shared bytes", sizes)
    return max(sizes)


def layout_index(coord):
    if len(coord) == 2:
        u, v = coord
        return 64*u + v
    u, v, w = coord
    return 256*u + 16*v + w


def audit_xor(name, vector, threads, registers, phases, exchanges, period):
    """Factor vector addresses into one base, XOR masks and fixed offsets."""
    size = verify_tile(name, vector, threads, registers, phases, exchanges)
    assert size == 32768
    address = exchanges[-1]
    for layout in phases[-2:]:
        masks = set()
        for r in range(registers):
            offset, mask = divmod(address(*layout(0, r)), period)
            masks.add(mask)
            for t in range(threads):
                base = address(*layout(t, 0))
                slot = (base ^ mask) + period*offset
                assert slot == address(*layout(t, r))
        assert masks == set(range(period))
    # Two directions, each with a write and a read. Zero uses the original base.
    per_lane = vector*registers
    transfers = 4*registers/per_lane
    reused = 4*(period-1)/per_lane
    print(name, "warps at two blocks", 2*threads//32,
          "affected transfers and reused XORs per real", transfers, reused)
    return transfers, reused


def check_tiles():
    audits = {}
    for pairs in (1, 2):
        width = 16//pairs
        first = lambda t, r: (r, t//width, pairs*(t % width))
        second = lambda t, r: (t//width, r, pairs*(t % width))
        last = lambda t, r: (t//width, pairs*(t % width)+r//width, pairs*(r % width))
        natural = lambda u, v, w: (256*u + 16*v + w)//pairs
        padded = lambda u, v, w: ((width*17-1)*u + 17*(v//pairs)
                                  + width*(v % pairs) + w//pairs)
        verify_tile("outer", 2*pairs, 16*width, 16, (first, second), (natural,), True)
        verify_tile("middle", 2*pairs, 16*width, 16,
                    (first, second, last), (natural, padded))
        xor = lambda u, v, w: natural(u, v, w) ^ (v//pairs)
        label = "single" if pairs == 1 else "paired"
        audits[label] = audit_xor(label, 2*pairs, 16*width, 16,
                                  (first, second, last), (natural, xor), width)
    phases = (lambda t, r: (r, t), lambda t, r: (t, r))
    verify_tile("middle64", 2, 64, 64, phases, (lambda u, v: 65*u + v,))
    for label, period in (("deep", 64), ("deep low", 16)):
        xor = lambda u, v: 64*u + (v ^ (u % period))
        audits[label] = audit_xor(label, 2, 64, 64, phases, (xor,), period)
    return audits


def thresholds():
    bill = quote(Layout(298, 96624, 6), "colors")
    assert bill.images == 115
    slope = 298*(SPAN-FIRST)*prior.RATE*(SECOND//1000)*Fraction(65536, FULL)
    return tuple(float(109 + saving(bill, fold)[2]/slope) for fold in (FOLDED, 0))


def price(audits):
    folded, plain = thresholds()
    print("Folded and plain thresholds", folded, plain)
    assert 113.70 < folded < 113.71 and 115.43 < plain < 115.44
    # Each pair of shifted rotations fits a float4. Reload on inverse
    # except at the four final butterflies where the roots stay live.
    layouts = [
        # name, internal global, shared, table, barriers
        ("single", 4/2, 12/2, (8*5+6)/32, 9/32),
        ("paired", 4/4, 12/4, (8*5+6*2)/64, 9/64),
        ("deep", 2/4+2/2, 4/4+4/2, 4*5/64+(2*21+26)/128, 2/64+3/128),
    ]
    original = 20*(16+3*4)/8+3
    shear = 20*(16+3*3)/8+3
    last = 2*(16+3*3)+4*4
    plain_cost = 6+9+8+7*4
    shifted_cost = 6+6+8+8*4
    assert (original, shear, last, plain_cost, shifted_cost) == (73, 65.5, 66, 51, 52)
    shifted_cores = {}
    for name, internal, shared, table, barriers in layouts:
        overhead = internal+shared+table+barriers
        print(name, "movement, table, barriers", internal+shared, table, barriers)
        for mode, arithmetic in (("original", original), ("shear", shear),
                                 ("direct", shear+(plain_cost-last)/8),
                                 ("direct J", shear+(shifted_cost-last)/8)):
            core = arithmetic + 36 + 2 + 4 + overhead
            print(mode, "core", core, "folded room", round(folded-core, 6))
        shifted_cores[name] = core
        if name == "paired":
            for external in (4, 3, 2, 1, 0):
                for correction in (36, 31):
                    total = core-4+external-36+correction
                    print("J external", external, "correction", correction,
                          "cost", total, "extra instructions per lane across three kernels",
                          round((folded-total)*64, 3))
    for label, (transfers, reused) in audits.items():
        base = shifted_cores["deep" if label == "deep low" else label]
        for correction in (36, 31):
            core = base - 36 + correction
            prices = [core + count*transfers for count in (1, 2, 3)]
            print("XOR J", label, correction, "per-transfer cases", prices,
                  "reused", core+reused, "folded room", round(folded-core-reused, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_terminal()
    price(check_tiles())
