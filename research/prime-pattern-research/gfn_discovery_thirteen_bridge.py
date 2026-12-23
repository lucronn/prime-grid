"""Audit index dependencies and price the reflected streaming boundary."""

from collections import Counter
from itertools import product
from math import ceil, log2, prod
from random import Random

import numpy as np
from flint import arb, ctx

from gfn_discovery_smooth_twist import HEIGHT
from gfn_discovery_thirteen_binary import BANK, FIRST, cap, centered, samples, weighted
from gfn_discovery_thirteen_corrections import WORDS, correction_bits, determinants
from gfn_discovery_thirteen_mirror import SEED, emitted_cap, exceptions, mirrored, mont_product, twisted
from gfn_discovery_thirteen_price import (
    F, H, KEYS, K, OLD, R, SETUP, comparison, price, witness_price,
)


CHUNK = 32
WIDTHS = (32, 64, 128, 160, 192, 256, 1024, 4096)
# Per quartet, per first projection, per second projection, per emission.
INVERSE = sum(15+int(p > 1 << 30)+8*.5 for p in BANK)
FIRST_COST = 2*(3+4+6*4)+12+.5*(6+6*6)
SECOND_COST = 2*(3+3+2+6)+12+.5*6
OUTPUT_COST = 2*(7*4+6+14)+26+.5*(7*6+13*2)
assert FIRST_COST+SECOND_COST+OUTPUT_COST == 93*2+50+.5*116


def physical_order():
    """Check all phase indices, including preceding values across the true wrap."""
    indices = np.arange(R, dtype=np.int64)
    for phase in range(4):
        def position(j, k):
            return j+R*(((k-j)*pow(R, -1, 4)) % 4)
        i = position(indices, phase)
        assert np.all((i % 4 == phase) & (i % R == indices) & (0 <= i) & (i < 4*R))
        for distance in (1, 2):
            prior = position((indices-distance) % R, phase-distance)
            wrap = (i < distance)
            assert np.array_equal(prior, i-distance+wrap*(4*R))
            # The carry boundary must use a minus only on the physical wrap.
            assert np.count_nonzero(wrap) == int(phase < distance)
    for _, powers in samples(Random(SEED)):
        special = np.zeros(R, dtype=bool)
        for e in powers:
            special |= ((indices*(e << (K-2))) % R == 0)
        assert set(np.flatnonzero(special)) == exceptions(powers)
        # Consecutive ceiling increments select at most sixteen radix classes.
        classes = np.zeros(R, dtype=np.uint8)
        for e in powers:
            residue = (e << (K-2)) % R
            jump = (-indices*residue % R) < residue
            assert jump.sum() == residue
            classes = 2*classes+jump
        print("Exceptions and radix classes", special.sum(), len(np.unique(classes)))


def stripes(width):
    """Walk both mirrored strips. A stage uses its own input and the previous one."""
    owned = bytearray(R)
    reads = projects = emitted = peak = 0
    # Residue zero has its own small strip. The final pair straddles the midpoint.
    half = R//2
    intervals = [(0, 1, False)]+[(j, min(half+1, j+width), True) for j in range(1, half+1, width)]
    for start, stop, paired in intervals:
        saved = set()
        saved_projected = set()
        for lo in range(start, stop, CHUNK):
            hi = min(lo+CHUNK, stop)
            segments = [(lo, hi)]
            if paired:
                segments.append((1-hi, 1-lo))
            # Charge separate halos even where their physical addresses overlap.
            inverse = set()
            projected = set()
            outputs = set()
            for first, end in segments:
                inverse.update(range(first-2, end))
                projected.update(range(first-1, end))
                outputs.update(range(first, end))
            assert saved <= inverse and saved_projected <= projected
            staged = len(outputs)+2*len(segments)
            reads += staged-len(saved)
            projects += len(outputs)+len(segments)-len(saved_projected)
            emitted += len(outputs)
            peak = max(peak, staged)
            available = {i % R for i in inverse}
            for i in outputs:
                assert {i, i-1} <= projected and {i, i-1, i-2} <= inverse
                assert (-i) % R in available and (-i-1) % R in available
                assert not owned[i % R]
                owned[i % R] = 1
            saved = {hi-2, hi-1, -hi, -hi-1}
            saved_projected = {hi-1, -hi}
    strips = 1+2*ceil(half/width)
    assert all(owned) and emitted == R
    assert reads == R+2*strips and projects == R+strips
    return strips, peak


def largest(x, p):
    alternative = x-p if x >= 0 else x+p
    return alternative if abs(alternative) <= emitted_cap(p) else x


def centering(wide):
    """Construct 25 different final offset vectors from centered raw inputs."""
    rng = Random(SEED)
    tested = 0
    totals = Counter()
    for _, powers in samples(rng):
        positions = [0, 1, 2, R-1, R-2]+rng.sample(range(3, R-2), 8)
        for p in BANK:
            t = 13*p//50 if wide else p//3
            limit = 2*emitted_cap(p) if wide else p-1
            assert cap(limit, p) < p-t and p//2 < 2*t
            for j in positions:
                first, rotated = mirrored(j, powers, K-2, R, p, totals)
                a, b = pow(2*first, -1, p), pow(2*rotated, -1, p)
                traces = set()
                for u, v, w, z in product((-t, 0, t), repeat=4):
                    row = tuple(centered(k, p) for k in
                                (a*(u+v), a*w+b*z, a*(u-v), a*w-b*z))
                    if wide:
                        row = tuple(largest(x, p) for x in row)
                    x0, x1, x2, x3 = row
                    operands = (x0+x2, x0-x2, x1+x3, x1-x3)
                    for method in (weighted, mont_product):
                        results = tuple(method(x, c, p) for x, c in
                                        zip(operands, (first, first, first, rotated)))
                        assert results == (u, v, w, z)
                    raw = (u+w, u-w, v+z, v-z)
                    output = twisted(row, (first, rotated), p)
                    assert output == tuple(centered(x, p) for x in raw)
                    traces.add(tuple(x-y for x, y in zip(raw, output)))
                    tested += 1
                assert len(traces) == 25
    print("Wide, forward centering quartets and exact inputs", wide, tested//81, tested)
    return log2(25)/log2(5)/H


def field_relaxation():
    """Grant beta=1/2 with the same height certificate and remove the last fold."""
    m = H*R
    coefficient = arb("3081.321")
    required = m*coefficient*arb(2)**(arb(2*HEIGHT)/m)*100/(4*99)
    loss = (prod(BANK)/required).log()/arb(2).log()
    assert 0 < loss < arb(1)/2
    assert min(BANK)/2 > 11_059_201
    # The fractional correction discount is rounded up using a half-bit loss.
    discount = R+WORDS*.5*2/(F*log2(5))
    print("Maximum bit loss, generous sum discount", loss, discount/(WORDS*.5))
    return discount


def prices():
    words = H*R*F
    assert words == WORDS and len(FIRST) == 7
    count = sum(p < 1 << 30 for p in BANK)
    amount = price(2, .5, restore=True)-3*words-(2*F+count)*R
    assert amount == 2_519_170_864
    extra = witness_price()
    bits = float(correction_bits(determinants(), True))
    sums = bits/log2(5)
    constrained = amount+words*.5*sums
    center_sums = centering(False)
    assert center_sums == centering(True)
    centered_floor = constrained+words*.5*center_sums
    relaxed = centered_floor-field_relaxation()

    def compare(value, unfused=False):
        return comparison(2, .5, value, extra, KEYS, KEYS+SETUP, unfused)

    for label, value in (("Simple", amount), ("Five choices", constrained),
                         ("Forward centered too", centered_floor),
                         ("Relaxed field bank", relaxed),
                         ("Plus one sum", constrained+.5*words), ("Decoded", constrained+words)):
        fixed, best, bits_at, _ = compare(value)
        print(label, "amount, fixed, optimized, total, depth, dots",
              value, round(fixed, 3), round(best, 3), round(best+OLD, 3),
              round(bits_at, 6), round(compare(value, True)[1], 3))
    # Both halos need inverse + recover, only the immediate neighbor needs project.
    halo = 2*(INVERSE+4*FIRST_COST)+4*SECOND_COST
    print("Per strip inverse, recover, project, halo", INVERSE, FIRST_COST, SECOND_COST, halo)
    print("Width, strips, peak rows, reads MB (paired, decoded), extra input MB, optimized gaps")
    for width in WIDTHS:
        strips, peak = stripes(width)
        charged = constrained+strips*halo
        extra_words = 2*strips*H*F
        # Count a full pair for each exception on each field. Reserve 635 entries.
        patches = 635*F*2
        paired = (words+extra_words+patches)*8
        decoded = paired//2
        gaps = [compare(charged, flag)[1] for flag in (False, True)]
        gaps.append(compare(charged+words+extra_words+patches)[1])
        gaps.extend(compare(centered_floor+strips*halo, flag)[1] for flag in (False, True))
        print(width, strips, peak, round(paired/1e6, 3), round(decoded/1e6, 3),
              round(extra_words*4/1e6, 3), *(round(v, 3) for v in gaps))
    assert compare(centered_floor)[1] > compare(relaxed)[1] > 0
    print("Max strips to stay under tie cost if forward centering is free")
    lo, hi = 0, R
    while hi-lo > 1:
        mid = (lo+hi)//2
        if compare(constrained+mid*halo)[1] < 0:
            lo = mid
        else:
            hi = mid
    assert compare(constrained+lo*halo)[1] < 0 <= compare(constrained+hi*halo)[1]
    print(lo, "minimum width", ceil((R//2)/((lo-1)//2)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable physical ordering and schedule checks")
    physical_order()
    with ctx.workprec(128):
        prices()
