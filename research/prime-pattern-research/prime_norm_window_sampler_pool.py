"""Parity-only retrieval on synthetic marked sets, with integer occupancy checks."""

from array import array
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from random import Random
from time import process_time

from prime_norm_window_sampler_cubicgate import PLANS, SCALE, TAIL, minorant, polynomial

SIZE = 2**26
FIELD = 2**31-1
BUCKETS = 48
READ = 23
TAG = 2**13
MAX_MARKS = 199


def occupancy(adaptive):
    """At each j count assignments to buckets, distinguishing 0..4 outputs."""
    states = {(0, 0): 1} if adaptive else {(READ, 0): 1}
    base = 32 if adaptive else BUCKETS
    for j in range(MAX_MARKS+1):
        counts = [0]*5
        following = Counter()
        for (x, y), ways in states.items():
            if adaptive:
                # Odd buckets in the front and back halves.
                outputs = 4 if x >= 4 else min(x+y, 3)
                moves = ((x, x-1, y), (16-x, x+1, y),
                         (y, x, y-1), (16-y, x, y+1))
            else:
                # Empty and singleton buckets among the measured ones.
                outputs = min(y, 4)
                moves = ((x, x-1, y+1), (y, x, y-1), (base-x-y, x, y))
            counts[outputs] += ways
            for multiplicity, left, right in moves:
                if multiplicity:
                    following[left, right] += multiplicity*ways
        assert sum(counts) == base**j
        yield [F(n, base**j) for n in counts]
        states = following


def debit(j, adaptive):
    if adaptive:
        # Replace iid virtual positions by a uniform injection, then round shuffle draws.
        return F(comb(j, 2), SIZE)+F(SIZE*(SIZE+1), 8*2**64)
    # Probability of an odd nonsingleton under uniform bucket assignments.
    p = F(1, BUCKETS)
    odd = (1-(1-2*p)**j)/2
    singleton = j*p*(1-p)**(j-1)
    tag_error = F(1, TAG)+F(1, FIELD//BUCKETS)
    return (READ*(odd-singleton)*tag_error
            + F(j*BUCKETS, 4*FIELD)+F(200*FIELD, 4*2**64))


def certify(adaptive):
    plan, = [row for row in PLANS if row[1] == SIZE]
    assert minorant(plan[0], *plan[2:]) > 0
    laws = list(occupancy(adaptive))
    losses = [0]+[debit(j, adaptive) for j in range(1, MAX_MARKS+1)]
    worst = (F(0), 0, 0)
    checked = largest = 0
    for a in range(1, TAIL):
        c = polynomial(plan[2], a, 1)
        d = polynomial(plan[3], a, 0)
        assert d < 0
        for f in range(max(0, (c-1)//(-d)+1)):
            j = a+f
            assert j <= MAX_MARKS
            score = sum(q*(1-F(comb(f, r), comb(j, r)))
                        for r, q in enumerate(laws[j]) if q)
            gap = F(c+f*d, SCALE)-score+losses[j]
            worst = max(worst, (gap, a, f))
            checked += 1
            largest = max(largest, j)
    assert (checked, largest) == (3387, MAX_MARKS)
    floor = F('.50222376')-worst[0]
    assert floor > F('.50021' if adaptive else '.500107')
    print('adaptive, pairs, largest, worst counts, loss, net',
          adaptive, checked, largest, worst[1:], float(worst[0]), float(floor))


def descend(positions, bucket, bits):
    """Find one position in an odd bucket using the left child's parity."""
    start = bucket << bits
    for i in reversed(range(bits)):
        middle = start+(1 << i)
        if sum(start <= p < middle for p in positions) % 2 == 0:
            start = middle
    assert start in positions
    return start


def adaptive_scan(positions, bits=21):
    buckets = []
    calls = 0
    for b in range(32):
        calls += 1
        if sum((p >> bits) == b for p in positions) % 2:
            buckets.append(b)
        if len(buckets) == 4 or (b >= 15 and len(buckets) >= 3):
            break
    calls += len(buckets)*bits
    assert calls <= max(16+4*bits, 32+3*bits)
    return [descend(positions, b, bits) for b in buckets], calls


def assignment(address, coefficients):
    value = 0
    for c in coefficients:
        value = (value*address+c) % FIELD
    return value % BUCKETS, (value//BUCKETS) % TAG


def packets(marked, coefficients):
    words = [0]*READ
    for i in marked:
        b, tag = assignment(i, coefficients)
        if b < READ:
            words[b] ^= 1 | (i << 1) | (tag << 27)
    return words


def decode(words, coefficients):
    found = []
    for b, word in enumerate(words):
        if word & 1:
            i = (word >> 1) % SIZE
            if assignment(i, coefficients) == (b, word >> 27):
                found.append(i)
                if len(found) == 4:
                    break
    return found


def controls():
    # Exhaust parity descent and the nonsingleton check on small supports.
    descents = tests = 0
    for size in (1, 3, 5, 7):
        for marked in combinations(range(8), size):
            assert descend(marked, 0, 3) in marked
            descents += 1
    for size in (3, 5):
        for marked in combinations(range(6), size):
            address = 0
            for i in marked:
                address ^= i
            passes = 0
            for tags in product(range(2), repeat=8):
                passes += sum(tags[i] for i in (*marked, address)) % 2 == 0
                tests += 1
            assert passes == 128
    print('odd descents, tag tests', descents, tests)

    rng = Random(229031)
    clock = process_time()
    calls = winners = bad = trials = 0
    for j in (0, 1, 2, 3, 4, 13, 44, 60, 81, 127, 199):
        for _ in range(12):
            # Synthetic occupied ranks, independent of any screening procedure.
            positions = rng.sample(range(SIZE), j)
            picked, queries = adaptive_scan(positions)
            assert len(set(picked)) == len(picked) <= 4
            calls = max(calls, queries)
            coeffs = [rng.getrandbits(64) % FIELD for _ in range(200)]
            words = packets(positions, coeffs)
            left = packets(positions[::2], coeffs)
            right = packets(positions[1::2], coeffs)
            assert all(w == x ^ y for w, x, y in zip(words, left, right, strict=True))
            result = decode(words, coeffs)
            winners += len(result)
            bad += len(set(result)-set(positions))
            trials += 1
    print('synthetic sets, max adaptive replies, fixed outputs, wrong addresses, CPU',
          trials, calls, winners, bad, process_time()-clock)


def setup_controls():
    """Independent subset control and small, timed blocks of address operations."""
    plan, = [row for row in PLANS if row[1] == SIZE]
    required = F(polynomial(plan[2], 13, 1), SCALE)
    singleton = F(13, 48)*F(47, 48)**12
    for count in (23, 25):
        gap = required-1+(1-singleton)**count
        assert gap > F('.002725')
        print('independent masks, deficit on 13 marked winners', count, float(gap))

    rng = Random(8193)
    start = process_time()
    order = array('I', range(2**18))
    for k in range(len(order), 1, -1):
        j = rng.getrandbits(64) % k
        order[k-1], order[j] = order[j], order[k-1]
    elapsed = process_time()-start
    assert len(set(order)) == len(order)
    print('shuffled positions, CPU', len(order), elapsed)
    coefficients = [rng.getrandbits(64) % FIELD for _ in range(200)]
    start = process_time()
    words = [assignment(i, coefficients) for i in range(4096)]
    elapsed = process_time()-start
    assert all(0 <= group < BUCKETS and 0 <= tag < TAG for group, tag in words)
    print('address assignments, CPU', len(words), elapsed)


if __name__ == '__main__':
    certify(True)
    certify(False)
    controls()
    setup_controls()
