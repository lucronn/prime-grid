"""Certified high-bit affine wraps and a bounded remainder-tree benchmark."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random
from time import process_time

from flint import ctx, fmpz

from pell import floor_sum
from quadratic_line_stride import gaps, sample, strikes
from quadratic_line_window import WINDOW


PARAMETER_BITS = 12_303_612
CHUNK = 16_384
ROWS = 4096
CLASS_LIMIT = 2**33
SEED = 20261218


def prefixes(bits, start, step, width):
    assert 1 <= width <= bits
    offset = int(start >> (bits-width))
    slope = int(step >> (bits-width))
    if slope % 2 == 0:
        slope -= 1
    return 1 << width, offset, slope


def rotation(short, modulus, start_residue, step_residue, inverse_period, length):
    """Return the common data for all roots at a supplied odd modulus."""
    radix, offset, slope = short
    assert 0 < length <= radix
    period = modulus*radix
    v = step_residue*inverse_period % modulus
    delta = (slope-radix*v) % period
    spacing = gaps(delta, period, length)
    return offset, radix, period, delta, spacing, start_residue, inverse_period


def list_root(data, root, length):
    offset, radix, period, delta, spacing, start_residue, inverse_period = data
    u = (start_residue-root)*inverse_period % (period//radix)
    yield from strikes(offset-radix*u, delta, period, length, radix, spacing)


def check_small(bits, width, start, step, length, moduli, counts):
    period = 1 << bits
    short = prefixes(bits, start, step, width)
    radix, offset, slope = short
    exact = [(start+r*step)//period for r in range(length)]
    approx = [(offset+r*slope)//radix for r in range(length)]
    assert all(x >= y for x, y in zip(exact, approx))
    assert sum(exact) == floor_sum(length, period, step, start)
    assert sum(approx) == floor_sum(length, radix, slope, offset)
    good = sum(exact) == sum(approx)
    assert good == (exact == approx)
    counts["draws"] += 1
    counts["certified"] += good
    counts["negative stride"] += slope < 0
    counts["last rank misses"] += not good and exact[-1] == approx[-1]
    direct = sample(period, start, step, length)
    for p in moduli:
        data = rotation(short, p, start % p, step % p, pow(period, -1, p), length)
        counts["certified nonunit steps"] += good and gcd(data[3], p) > 1
        for root in range(p):
            got = sorted(list_root(data, root, length))
            want = [r for r, label in enumerate(direct) if label % p == root]
            if good:
                assert got == want
                counts["certified classes"] += 1
                counts["empty"] += not got
            else:
                counts["wrong if unchecked"] += got != want


def controls():
    counts = Counter()
    for bits, width in product((3, 4, 5), (2, 3)):
        period = 1 << bits
        for start, step in product(range(period), range(1, period, 2)):
            for length in range(1, (1 << width)+1):
                check_small(bits, width, start, step, length, (3, 5), counts)
    assert all(counts[key] for key in ("negative stride", "last rank misses",
                                      "certified nonunit steps", "wrong if unchecked"))
    print("Exhaustive controls", dict(counts))
    rng = Random(SEED)
    counts = Counter()
    for bits in (97, 252, 513):
        for _ in range(24):
            start = rng.getrandbits(bits)
            step = rng.getrandbits(bits) | 1
            width = rng.choice((8, 12, 64, 96))
            length = rng.randint(1, 128)
            check_small(bits, width, start, step, length, (7, 9, 35), counts)
    print("Longer controls", dict(counts))


def long_draws():
    rng = Random(SEED)
    period = fmpz(1) << PARAMETER_BITS
    begin = process_time()
    values = [fmpz(rng.getrandbits(PARAMETER_BITS) | (j % 2)) for j in range(8)]
    print("Four synthetic starts and strides, CPU", process_time()-begin)
    for width in (96, 128):
        risk = Fraction(WINDOW**2, 2**width)
        passed = checked = 0
        elapsed = 0
        for start, step in zip(values[::2], values[1::2]):
            begin = process_time()
            radix, offset, slope = prefixes(PARAMETER_BITS, start, step, width)
            exact = floor_sum(WINDOW, period, step, start)
            short = floor_sum(WINDOW, radix, slope, offset)
            elapsed += process_time()-begin
            assert exact == short
            passed += 1
            ranks = (0, 1, 2, WINDOW//3, WINDOW//2, WINDOW-2, WINDOW-1)
            for r in ranks:
                assert (start+r*step) >> PARAMETER_BITS == (offset+r*slope)//radix
                checked += 1
            length = 13
            labels = sample(period, start, step, length)
            for p in (3, 17, 103):
                data = rotation((radix, offset, slope), p, int(start % p), int(step % p),
                                pow(2, -PARAMETER_BITS, p), length)
                classes = [[] for _ in range(p)]
                for r, label in enumerate(labels):
                    classes[int(label % p)].append(r)
                for root, want in enumerate(classes):
                    assert sorted(list_root(data, root, length)) == want
                    checked += 1
        print("Width, wrap risk per draw and four, passed, direct checks, CPU for certificates",
              width, float(risk), float(4*risk), passed, checked, elapsed)
    return values


def product_tree(moduli):
    levels = [[fmpz(p) for p in moduli]]
    while len(levels[-1]) > 1:
        leaves = levels[-1]
        levels.append([leaves[i]*leaves[i+1] for i in range(0, len(leaves), 2)])
    return levels


def descend(value, tree):
    residues = [value % tree[-1][0]]
    for level in reversed(tree[:-1]):
        residues = [residues[i//2] % child for i, child in enumerate(level)]
    return list(map(int, residues))


def batch(values, moduli):
    begin = process_time()
    tree = product_tree(moduli)
    setup = process_time()-begin
    begin = process_time()
    residues = [descend(value, tree) for value in values]
    reduce_cpu = process_time()-begin
    begin = process_time()
    tests = 0
    for value, leaves in zip(values, residues):
        for i in range(0, CHUNK, CHUNK//16):
            assert leaves[i] == value % moduli[i]
            tests += 1
    direct = process_time()-begin
    print("Moduli, product bits, build CPU, eight descents CPU, samples, direct CPU",
          CHUNK, tree[-1][0].bit_length(), setup, reduce_cpu, tests, direct)
    print("One and four draws, projected batch days at one modulus per class",
          *[(setup+reduce_cpu*n/4)*CLASS_LIMIT/CHUNK/86400 for n in (1, 4)])
    print("Projected four-draw scalar days at one modulus per class",
          8*direct*CLASS_LIMIT/tests/86400)
    return residues


def pricing(values, moduli, residues):
    for width, roots in product((96, 128), (1, 4)):
        hits = 0
        begin = process_time()
        for j in range(0, 8, 2):
            short = prefixes(PARAMETER_BITS, values[j], values[j+1], width)
            for i, p in enumerate(moduli[:ROWS]):
                data = rotation(short, p, residues[j][i], residues[j+1][i],
                                pow(2, -PARAMETER_BITS, p), WINDOW)
                for root in range(roots):
                    hits += sum(1 for _ in list_root(data, root, WINDOW))
        elapsed = process_time()-begin
        per_class = elapsed/(4*ROWS*roots)
        print("Bits, roots, classes, hits, CPU, us/class, projected days for one and four",
              width, roots, 4*ROWS*roots, hits, elapsed, 1e6*per_class,
              *[per_class*CLASS_LIMIT*n/86400 for n in (1, 4)])


if __name__ == "__main__":
    ctx.threads = 1
    start_cpu = process_time()
    controls()
    inputs = long_draws()
    odd_moduli = [2**36-1-2*i for i in range(CHUNK)]
    leaves = batch(inputs, odd_moduli)
    pricing(inputs, odd_moduli, leaves)
    print("CPU excluding imports", process_time()-start_cpu)
