"""Screened row panels, using three difference-table edits for an entire translated run."""
from array import array
from ctypes import c_uint8, c_uint32
from functools import reduce
from math import gcd, isqrt, prod
from operator import xor
from random import Random
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly
from gmpy2 import primorial
import numpy as np

import grid_order_new_theta36_axisjoin as join
import grid_order_new_theta36_axisperiod as period
import grid_order_new_theta36_axisrounds as rounds
from grid_affine_depth import FACTORS, N, TWO, W
from grid_order_new_theta36_axisprefix import K_BITS, constraints
from grid_order_new_theta36_axissparse import timed
from grid_strip_holdout import small_primes


Y = 1 << 25
LEFT, RIGHT = tuple(rounds.LEFT), tuple(rounds.RIGHT)
CHUNK = 128


def bounds():
    low, high, _, _, loss, _ = constraints()
    assert loss < TWO**-40
    bits = (primorial(Y)//W).bit_length()
    scale = 1 << 96
    lower = upper = scale
    for p in small_primes(Y):
        lower += lower//(p-1)
        upper += (upper+p-2)//(p-1)
    density = arb(W)/prod(p-1 for p in FACTORS)
    c = arb(upper)/scale
    h_low = density/c-TWO**-1000
    h_high = density*scale/lower+TWO**-1000
    assert bits == 48_402_897 and bits+26+1000 < K_BITS
    span_bits = 110_948_864+(W//6).bit_length()+bits+(16_350).bit_length()
    assert span_bits == 159_351_796 and 2*span_bits+2 < N-5
    print("Wheel bits, C(Y) endpoints and H lower", bits, arb(lower)/scale, c, h_low)
    # Fixed-gap Selberg bound, averaging over the single screened start.
    z = 110_620_000
    error = (1+z*TWO.log())**2*TWO**(2*z-K_BITS)
    fixed = (2*density*c*(1+TWO**-492)**2/(z*TWO.log())**2+error)/h_low
    small_square = 2*density*(1+TWO**-492)/((K_BITS-120)*TWO.log()*Y)
    extras = 2*rounds.SIZE*(small_square+TWO**-60+TWO**(166_096_419-K_BITS))/h_low
    for anchors, panel, width, target in (
            (32, 8, 16_350, "0.50181"), (32, 1635, 80, "0.50014"),
            (48, 10_900, 8, "0.50094"), (64, 16_350, 4, "0.50050")):
        assert anchors*panel*width == rounds.SIZE
        assert panel < Y and width < Y and 2*width < 2**26
        assert (3*width+1)*(1+TWO**-K_BITS) < TWO**27
        assert 2*anchors*(1-h_low)**512 < TWO**-120
        b = K_BITS-bits-panel.bit_length()-46
        partner = 2*c*(1+TWO**-492)/(b*TWO.log())
        cross = (1+TWO**-18)*high*partner/h_low
        same_pairs = width*panel*(panel-1)*fixed
        other_pairs = panel**2*width*(width-1)*cross
        mean_low = panel*width*low/h_high
        mean_high = panel*width*high/h_low
        singleton = mean_low-same_pairs-other_pairs
        assert 0 < singleton < mean_high < arb("0.5")
        one = anchors*singleton*(1-mean_high)**(anchors-1)
        even = (1+(1-2*mean_high)**anchors)/2
        success = one*(1+even)-extras-TWO**-40-TWO**-120
        print("Anchors, panel, width, same, other, success", anchors, panel, width,
              *(value.str(13) for value in (same_pairs, other_pairs, success)))
        assert success > arb(target)


def read(anchors, panel, step, d, width, weighted):
    """Each run of panel residues splits into one suffix and the next prefix."""
    assert d % (panel*step) == 0 and min(anchors) >= 0
    last = max(anchors)+(panel-1)*step
    assert last < d
    top = last+(width-1)*d
    blocks = d//panel
    chunks = (panel+CHUNK-1)//CHUNK
    data = array("I", [0])*d
    sums = array("I", [0])*(blocks*chunks)
    edits = 0

    def toggle(block, index, phase):
        nonlocal edits
        value = 1
        if weighted:
            value = (LEFT[phase % len(LEFT)] << 13) | RIGHT[phase % len(RIGHT)]
        data[block*panel+index] ^= value
        sums[block*chunks+index//CHUNK] ^= value
        edits += 1

    answer = left = right = 0
    y, b = 1, 0
    for x in range(isqrt(24*top+1), 0, -1):
        if x % 6 not in (1, 5):
            continue
        a = (x*x-1)//24
        while b <= top-a:
            turns, residue = divmod(b, d)
            for i, start in enumerate(anchors):
                carry = start < residue
                key = start-residue+d*carry
                high, low = divmod(key, step)
                block, offset = divmod(high, panel)
                block = block*step+low
                phase = (i*panel-offset)*width+turns+carry
                toggle(block, offset, phase)
                if offset:
                    next_block = block+step
                    phase += panel*width
                    if next_block >= blocks:
                        next_block -= blocks
                        phase -= 1
                    toggle(next_block, 0, phase)
                    toggle(next_block, offset, phase)
            y += 2
            b = (y*y-1)//2
        turns, key = divmod(a, d)
        high, low = divmod(key, step)
        block, offset = divmod(high, panel)
        block = block*step+low
        count = offset//CHUNK
        value = reduce(xor, sums[block*chunks:block*chunks+count], 0)
        start = block*panel
        value ^= reduce(xor, data[start+count*CHUNK:start+offset+1], 0)
        if weighted:
            phase = turns+offset*width
            p, q = divmod(value, 1 << 13)
            if p:
                left ^= LEFT[(rounds.LEFT[p]+phase) % len(LEFT)]
            if q:
                right ^= RIGHT[(rounds.RIGHT[q]+phase) % len(RIGHT)]
        else:
            answer ^= value
    if weighted:
        pair = rounds.unpack(left)*join.LEFT_UNIT + rounds.unpack(right)*join.RIGHT_UNIT
        answer = rounds.pack(pair % (rounds.P*rounds.Q))
    return answer, edits, (y-1)//2


def reduced():
    """Include repeated anchors, short last chunks and wrap across zero."""
    rng = Random(321_635)
    q, k, wheel = 257, 22, 5
    _, marks = rounds.coefficients(1 << 16)
    legal = [(q-1)//2+q*i for i in range(k, 2*k) if (1+12*q+24*q*i) % wheel]
    proofs = proposals = reads = 0
    for i in range(128):
        panel, width = 1+i % 3, 1+i//3 % 4
        stride = wheel*panel
        first = (2*k+(panel-1)*wheel+stride-1)//stride
        d = q*stride*rng.randrange(first, (3*k+stride-1)//stride)
        groups = [rng.choices(legal, k=1+i//12 % 3) for _ in range(2)]
        pilot, _, _ = read(groups[0], panel, wheel*q, d, width, False)
        for j, anchors in enumerate(groups):
            starts = [a+t*wheel*q for a in anchors for t in range(panel)]
            hits = [row*width+col for row, c in enumerate(starts)
                    for col in range(width) if marks[c+col*d]]
            if not j:
                assert pilot == len(hits) % 2
            word, _, _ = read(anchors, panel, wheel*q, d, width, True)
            target = sum((rounds.Z**h for h in hits), nmod_poly([], 2))
            assert word == rounds.pack(target % (rounds.P*rounds.Q))
            reads += 1
            if j == 1-pilot:
                index, n = rounds.locate(starts, d, width, word)
                if len(hits) == 1:
                    assert index == hits[0]
                if n is not None:
                    passed = rounds.prove(n, [q], 0, 2)
                    assert passed == (bool(fmpz(n).is_prime()) and pow(2, (n-1)//q, n) != 1)
                    proposals += 1
                    proofs += passed
    assert proofs
    print("Reduced words, proposals and certificates", reads, proposals, proofs)


def panel_hits(start, step, panel):
    """One root per smaller coordinate whenever the panel is thinner than the next gap."""
    span = step*(panel-1)
    assert 3*span**2 <= start
    end = start+span
    for x in range(1, isqrt(24*(end//2)+1)+1, 2):
        if x % 3 == 0:
            continue
        a = (x*x-1)//24
        y = isqrt(2*(end-a)+1)
        y -= 1-y % 2
        b = (y*y-1)//2
        delta = a+b-start
        if a <= b and delta >= 0 and delta % step == 0:
            yield delta//step
    for y in range(1, isqrt(2*((end-1)//2)+1)+1, 2):
        b = (y*y-1)//2
        x = isqrt(24*(end-b)+1)
        x -= 1-x % 2
        if x % 3 == 0:
            x -= 2
        a = (x*x-1)//24
        delta = a+b-start
        if b < a and delta >= 0 and delta % step == 0:
            yield delta//step


def root_control(lib):
    """Cross-check all four columns of one full-length narrow panel."""
    panel, width, step = 16_350, 4, 5
    k = ((1 << 39)+23)//24
    start = next(a for a in range(k, k+step) if (24*a+13) % step)
    d = (2*k//(panel*step)+2)*panel*step
    assert 2*k+(panel-1)*step <= d < 3*k
    tags = np.zeros((panel, width), dtype=np.uint8)
    before = process_time()
    representations = 0
    for j in range(width):
        for i in panel_hits(start+j*d, step, panel):
            tags[i, j] ^= 1
            representations += 1
    elapsed = process_time()-before
    for j in range(width):
        flags = (c_uint8*panel)()
        counts = (c_uint32*2)()
        lib.check_marks(24*(start+j*d)+13, 24*step, panel, counts, flags)
        assert np.array_equal(tags[:, j], np.ctypeslib.as_array(flags))
    print("Root start, d, representations, marks, word, CPU seconds",
          start, d, representations, int(tags.sum()), hex(join.word(tags.ravel())), elapsed)


def full_count(lib):
    """Use q=1, W=6 for a disjoint arithmetic control, with direct FLINT checks."""
    panel, width, wheel = 16_350, 4, 5
    k = ((1 << 26)+23)//24
    d = 80*panel*wheel
    assert 2*k+(panel-1)*wheel <= d < 3*k
    anchors = [a+i*panel*wheel for i in range(32) for a in range(k, k+wheel)
               if (24*a+13) % wheel]
    assert len(anchors) == 128 and max(anchors) < 2*k
    Random(192_500).shuffle(anchors)
    groups = (anchors[:64], anchors[64:])
    before = process_time()
    pilot, events, visits = read(groups[0], panel, wheel, d, width, False)
    selected = groups[1-pilot]
    word, more, second = read(selected, panel, wheel, d, width, True)
    index = rounds.decode(word, rounds.SIZE)
    n = None
    if index is not None:
        row, column = divmod(index, width)
        h, t = divmod(row, panel)
        n = 24*(selected[h]+t*wheel+column*d)+13
    prime = n is not None and bool(fmpz(n).is_prime())
    elapsed = process_time()-before
    assert events+more <= 3*64*(visits+second)
    print("Full count, pilot, word, index, n, prime, CPU seconds",
          2*rounds.SIZE, pilot, hex(word), index, n, prime, elapsed)
    print("Difference edits, separate translated deposits",
          events+more, 64*panel*(visits+second))

    # An independent prefix table over every address recovers both groups.
    table = join.matrix_for(lib, 1, d, width)
    for j, group in enumerate(groups):
        bits = np.concatenate([table[:, a:a+panel*wheel:wheel].T for a in group]).ravel()
        assert len(bits) == rounds.SIZE
        if not j:
            assert pilot == int(bits.sum()) % 2
        reference = join.word(bits)
        if j == 1-pilot:
            assert reference == word
        else:
            assert reference == read(group, panel, wheel, d, width, True)[0]
        print("Group, marks, reference word", j, int(bits.sum()), hex(reference))

    def direct():
        for row in range(panel):
            for col in range(width):
                trial = 24*(groups[0][0]+row*wheel+col*d)+13
                if fmpz(trial).is_prime():
                    return row*width+col+1, trial
        raise AssertionError("Expected a prime")

    print("Direct attempts and prime, CPU ms", timed(direct, 101))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    bounds()
    reduced()
    with TemporaryDirectory() as folder:
        reader = period.compile_reader(folder)
        root_control(reader)
        full_count(reader)
