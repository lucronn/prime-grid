"""One pilot bit and one 22-bit answer for two screened groups."""
from collections import Counter
from ctypes import CDLL, POINTER, c_uint8, c_uint32, c_uint64
from itertools import product
from math import gcd, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly
from gmpy2 import primorial
import numpy as np

from grid_order_new_theta36_axisprefix import FACTORS, K_BITS, N, TWO, W, constraints
from grid_order_new_theta36_axissparse import timed
from grid_order_new_theta36_line import coefficients
from grid_order_new_theta36_screenyield import prove, wheel_ratio


ROWS = 48
WIDTH = 87_200
SIZE = ROWS*WIDTH
Z = nmod_poly([0, 1], 2)
P = Z**9 + Z**4 + 1
Q = Z**13 + Z**4 + Z**3 + Z + 1


def bounds():
    low, high, _, _, loss, _ = constraints()
    assert loss < TWO**-40
    schedule(low, high, ROWS, 1 << 24, 24_197_120)
    schedule(low, high, 256, 1 << 26, 96_805_547)


def schedule(low, high, rows, cutoff, expected_bits):
    width, remainder = divmod(SIZE, rows)
    assert remainder == 0
    before = process_time()
    extra_bits = (primorial(cutoff)//W).bit_length()
    print("Rows, width, wheel bits, construction CPU seconds",
          rows, width, extra_bits, process_time()-before)
    assert extra_bits == expected_bits and K_BITS-extra_bits > 1000
    smaller, larger = wheel_ratio(cutoff)
    density = arb(W)/prod(p-1 for p in FACTORS)
    h_low = density/larger-TWO**-1000
    h_high = density/smaller+TWO**-1000
    assert 2*rows*(1-h_low)**512 < TWO**-120
    assert width < cutoff and 2*width < 1 << (44-18)
    assert (3*width+1)*(1+TWO**-K_BITS) < TWO**27
    mean_low = width*low/h_high
    mean_high = width*high/h_low
    assert 0 < mean_low < mean_high < arb(1)/2
    # For a first prime, the second label ranges over an interval in one
    # class of modulus S times the extra wheel and the index difference.
    bin_bits = K_BITS-extra_bits-46
    partner = 2*larger*(1+TWO**-492)/(bin_bits*TWO.log())
    pair = (1+TWO**-18)*mean_high*width*partner
    assert 0 < pair < mean_low
    one = rows*(mean_low-pair)*(1-mean_high)**(rows-1)
    even = (1+(1-2*mean_high)**rows)/2
    # Marks p*s^2. The wheel excludes s=2,...,Y, then use Brun–Titchmarsh
    # for each s through 2^60 and charge every larger square multiple.
    small = 2*density*(1+TWO**-492)/((K_BITS-120)*TWO.log()*cutoff)
    extra = 2*SIZE*(small+TWO**-60+TWO**(166_096_419-K_BITS))/h_low
    losses = extra+TWO**-40+TWO**-120
    success = one*(1+even)-losses
    parallel = one*(1+(1-mean_high)**rows)-losses
    full, partial = divmod(1 << 22, width)
    upper = 1-(1-mean_high)**full*(1-mean_high*partial/width)+TWO**-40
    print("H lower and upper, means, factorial pair upper",
          *(x.str(15) for x in (h_low, h_high, mean_low, mean_high, pair)))
    print("Singleton, even, composite loss, 23-bit lower and 22-bit upper",
          *(x.str(15) for x in (one, even, extra, success, upper)))
    fixed = single_word_upper(rows, width, mean_high, pair, losses)
    print("Fixed word 43-bit upper and 44-bit lower", fixed.str(14), parallel.str(14))
    assert fixed < arb("0.489")
    if rows == 256:
        assert success > arb("0.533") and upper < arb("0.445") and parallel > arb("0.501")
    else:
        assert success > arb("0.5086637") and upper < arb("0.418861")


def single_word_upper(rows, width, high, pair, losses):
    """Arbitrary fixed XOR tags on all slots, with one final nomination."""
    # Remove the decoded slot and, if possible, another representative.
    # There is at most one pair of restorations per reply and remaining state.
    bound = arb(0)
    odds = high/(width*(1-high))
    parts = 4096
    for i in range(parts):
        left = 2*rows*high*i/parts
        right = 2*rows*high*(i+1)/parts
        first = right*(-left).exp()/(1-high)
        reciprocal = (1-(-left).exp())/left if i else arb(1)
        other = TWO**43*odds**2*reciprocal
        bound = bound.max(first+other)
    return bound+rows*pair+losses


def pack(poly):
    return sum(int(bit) << i for i, bit in enumerate(poly.coeffs()))


def cycle(poly):
    """Index every nonzero register state once, including the wrap to one."""
    mask = pack(poly)
    size = (1 << poly.degree())-1
    table = {}
    state = 1
    for i in range(size):
        assert state and state not in table
        table[state] = i
        state <<= 1
        if state > size:
            state ^= mask
    assert state == 1
    return table


LEFT, RIGHT = cycle(P), cycle(Q)
PERIOD = len(LEFT)*len(RIGHT)
INVERSE = pow(len(LEFT), -1, len(RIGHT))


def unpack(word):
    return nmod_poly([(word >> bit) & 1 for bit in range(22)], 2)


def decode(word, size):
    tag = unpack(word)
    left = LEFT.get(pack(tag % P))
    right = RIGHT.get(pack(tag % Q))
    if left is None or right is None:
        return None
    index = left+len(LEFT)*(((right-left)*INVERSE) % len(RIGHT))
    return index if index < size else None


def row_seeds(rows, width):
    return (c_uint32*rows)(*(pack(Z.pow_mod(i*width, P*Q)) for i in range(rows)))


def test_tags():
    assert pack(P*Q) == 0x4217ab and PERIOD == SIZE+1
    assert gcd(len(LEFT), len(RIGHT)) == 1
    assert decode(0, SIZE) is None and decode(pack(Z.pow_mod(SIZE, P*Q)), SIZE) is None
    rng = Random(511)
    for i in [0, 1, WIDTH-1, WIDTH, SIZE-1]+[rng.randrange(SIZE) for _ in range(4096)]:
        word = pack(Z.pow_mod(i, P*Q))
        assert decode(word, SIZE) == i
    print("Periods, product, number of stored states", len(LEFT), len(RIGHT),
          PERIOD, len(LEFT)+len(RIGHT))


def test_restorations():
    """Exhaust all 2-bit assignments, including repeated tags and zero."""
    # Three independent rows of two slots. Weights are out of 100 per row.
    masses = (5, 7, 3, 8, 4, 6)
    blanks = [100-sum(masses[i:i+2]) for i in (0, 2, 4)]
    states = []
    for choices in product((-1, 0, 1), repeat=3):
        hits = [2*i+c for i, c in enumerate(choices) if c >= 0]
        weight = prod(blanks[i] if c < 0 else masses[2*i+c] for i, c in enumerate(choices))
        states.append((hits, weight))
    assert sum(weight for _, weight in states) == 100**3
    cases = 0
    for tags in product(range(4), repeat=6):
        representatives = {max((s for s in range(6) if tags[s] == t), key=masses.__getitem__)
                           for t in set(tags)}
        scores = [[0]*6 for _ in range(4)]
        replies = []
        empty = reciprocal = 0
        for hits, weight in states:
            word = 0
            for slot in hits:
                word ^= tags[slot]
            for slot in hits:
                scores[word][slot] += weight
            count = len(representatives.intersection(hits))
            if count == 0:
                empty += weight
            reciprocal += weight*(12//(1+count))
            replies.append((word, hits, count, weight))
        decoder = [row.index(max(row)) for row in scores]
        first = other = 0
        for word, hits, count, weight in replies:
            chosen = decoder[word]
            if chosen in hits:
                if count == int(chosen in representatives):
                    first += weight
                else:
                    other += weight
        assert first+other == sum(map(max, scores))
        assert first*min(blanks) <= sum(masses[i] for i in representatives)*empty
        assert other*12*min(blanks)**2 <= 4*max(masses)**2*reciprocal
        cases += 1
    print("Exhaustive tag assignments and states per assignment", cases, len(states))


def compile_reader(folder):
    source = Path(__file__).with_suffix(".cpp")
    output = Path(folder)/"rounds.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-Werror", "-shared", "-fPIC", str(source), "-o", str(output)], check=True)
    kernel = CDLL(str(output))
    kernel.read_group.argtypes = (POINTER(c_uint64), c_uint32, c_uint64, c_uint32,
                                  POINTER(c_uint32))
    kernel.read_group.restype = c_uint32
    kernel.check_marks.argtypes = (c_uint64, c_uint64, c_uint32,
                                   POINTER(c_uint32), POINTER(c_uint8))
    kernel.check_marks.restype = c_uint64
    return kernel


def reduced_draw(rng, q, power, wheel, rows):
    """The reduced W is six. Repetitions within and between groups are allowed."""
    k = ((1 << power)+24*q-1)//(24*q)
    b = wheel*rng.randrange((2*k+wheel-1)//wheel, (3*k+wheel-1)//wheel)
    legal = [(q-1)//2+q*a for a in range(k, 2*k) if gcd(1+12*q+24*q*a, wheel) == 1]
    groups = [rng.choices(legal, k=rows) for _ in range(2)]
    return groups, q*b


def read(kernel, starts, d, width, seeds):
    rows = len(starts)
    data = (c_uint64*rows)(*starts)
    word = kernel.read_group(data, rows, d, width, seeds)
    assert word < 1 << 22
    return word


def locate(chosen, d, width, word):
    index = decode(word, len(chosen)*width)
    if index is None:
        return None, None
    row, column = divmod(index, width)
    return index, 24*(chosen[row]+column*d)+13


def select(kernel, groups, d, width, seeds):
    pilot = read(kernel, groups[0], d, width, None)
    assert pilot in (0, 1)
    chosen = groups[1-pilot]
    word = read(kernel, chosen, d, width, seeds)
    return pilot, word, *locate(chosen, d, width, word)


def fixed(kernel, groups, d, width, seeds):
    words = [read(kernel, group, d, width, seeds) for group in groups]
    chosen = 0 if words[0] else 1
    return words, *locate(groups[chosen], d, width, words[chosen])


def small(kernel):
    _, marks = coefficients(1 << 16)
    q = 257
    rng = Random(1357)
    counts = Counter()
    for trial in range(1024):
        rows, width = 1+trial % 4, 1+(trial//4) % 6
        groups, d = reduced_draw(rng, q, 16, 5, rows)
        seeds = row_seeds(rows, width)
        pilot, word, index, n = select(kernel, groups, d, width, seeds)
        words, other_index, other_n = fixed(kernel, groups, d, width, seeds)
        hits = []
        for group in groups:
            assert max(group)+(width-1)*d < len(marks)
            hits.append([i*width+j for i, start in enumerate(group)
                         for j in range(width) if marks[start+j*d]])
        assert pilot == len(hits[0]) % 2 and word == words[1-pilot]
        chosen = hits[1-pilot]
        for positions, actual in zip(hits, words, strict=True):
            direct = sum((Z**j for j in positions), nmod_poly([], 2)) % (P*Q)
            assert pack(direct) == actual
        if len(hits[0]) == 1 or (not hits[0] and len(hits[1]) == 1):
            assert other_index == (hits[0] or hits[1])[0]
            counts["fixed guaranteed"] += 1
        if other_n is not None:
            ok = prove(other_n, [q], 0, 2)
            assert ok == (bool(fmpz(other_n).is_prime()) and pow(2, (other_n-1)//q, other_n) != 1)
            counts["fixed proposals"] += 1
            counts["fixed proven"] += ok
        counts["first" if pilot else "second"] += 1
        if len(chosen) == 1:
            assert index == chosen[0]
            counts["singleton"] += 1
        if n is not None:
            counts["proposals"] += 1
            ok = prove(n, [q], 0, 2)
            assert ok == (bool(fmpz(n).is_prime()) and pow(2, (n-1)//q, n) != 1)
            counts["proven"] += ok
            counts["extra marks"] += not fmpz(n).is_prime()
    assert counts["singleton"] and counts["proven"] and counts["extra marks"]
    print("Reduced draws", dict(counts))


def sieve_check(kernel, groups, d, width, pilot, words):
    """Compare both group words with independent sums for each register."""
    totals = {}
    for start in sorted(set(groups[0]+groups[1])):
        flags = (c_uint8*width)()
        counts = (c_uint32*2)()
        kernel.check_marks(24*start+13, 24*d, width, counts, flags)
        indices = np.flatnonzero(np.ctypeslib.as_array(flags))
        assert len(indices) == counts[1]
        totals[start] = (tuple(counts), indices)
    assert sum(totals[c][0][1] for c in groups[0]) % 2 == pilot
    for group, word in zip(groups, words, strict=True):
        for poly, table in ((P, LEFT), (Q, RIGHT)):
            expected = 0
            cycle_values = np.array(list(table), dtype=np.uint32)
            for i, start in enumerate(group):
                slots = i*width+totals[start][1]
                expected ^= int(np.bitwise_xor.reduce(cycle_values[slots % len(table)]))
            assert expected == pack(unpack(word) % poly)
        print("Distinct starts, primes and marks counting repeats",
              len(set(group)), *(sum(totals[c][0][i] for c in group) for i in range(2)))


def benchmark(kernel, q, rows):
    width = SIZE//rows
    groups, d = reduced_draw(Random(2310), q, 26 if rows == ROWS else 25, 35, rows)
    assert fmpz(q).is_prime() and 24*width*d+13 < q**3
    seeds = row_seeds(rows, width)

    def run_search(method):
        response = method(kernel, groups, d, width, seeds)
        n = response[-1]
        return response, n is not None and prove(n, [q], 0, 2)

    def direct():
        for i in range(width):
            n = 24*(groups[0][0]+d*i)+13
            if prove(n, [q], 0, 2):
                return i+1, n
        raise AssertionError("Expected a prime")

    (adaptive, ok), ms = timed(lambda: run_search(select), 3)
    (parallel, checked), fixed_ms = timed(lambda: run_search(fixed), 3)
    (attempts, prime), direct_ms = timed(direct, 21)
    assert fmpz(prime).is_prime()
    for n, certificate in ((adaptive[-1], ok), (parallel[-1], checked)):
        if n is not None:
            assert certificate == (bool(fmpz(n).is_prime()) and pow(2, (n-1)//q, n) != 1)
    pilot, word, index, n = adaptive
    words, other_index, other_n = parallel
    assert word == words[1-pilot]
    print("Rows, stride, pilot, tag, proposal index, n, proof, CPU ms", rows, d,
          pilot, hex(word), index, n, ok, ms)
    print("Fixed words, proposal index, n, proof, CPU ms", *map(hex, words),
          other_index, other_n, checked, fixed_ms)
    print("Direct attempts, n, CPU ms", attempts, prime, direct_ms)
    sieve_check(kernel, groups, d, width, pilot, words)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    bounds()
    test_tags()
    test_restorations()
    with TemporaryDirectory() as folder:
        library = compile_reader(folder)
        small(library)
        benchmark(library, 32_749, ROWS)
        benchmark(library, 16_381, 256)
