"""Sanity checks for one base-three test and a prime counter on a Proth grid."""
from dataclasses import dataclass
from hashlib import sha256
from math import ceil, isqrt, lcm, log, log1p, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_companion_powers import LAST, WIDTH, viewer_sieve
from grid_gaussian_bitmap import inverse_window


@dataclass(frozen=True)
class Layout:
    r: int
    columns: int
    count_bits: int
    digit_bits: int

    def __post_init__(self):
        assert self.count_bits % 2 == self.digit_bits % 8 == 0
        assert self.columns * self.rows < 1 << self.count_bits
        assert self.rows * self.correction * sum(self.seeds) < 1 << self.digit_bits

    @property
    def rows(self):
        return 1 << self.r

    @property
    def width(self):
        return self.rows * self.digit_bits

    @property
    def correction(self):
        return 1 + (1 << self.count_bits)

    @property
    def seeds(self):
        return [1 + (3 << (self.count_bits + h)) for h in range(self.columns)]

    @property
    def common(self):
        return self.correction * lcm(*self.seeds)

    def weight(self, t):
        return self.correction if t.bit_count() % 2 else 1

    def multiplier(self, t):
        return prod(1 + (1 << (self.digit_bits << j))
                    for j in range(self.r) if t & (1 << j))


def read_count(window, w, bits):
    modulus = 1 << bits
    return int(window % modulus) * pow(int(w % modulus), -1, modulus) % modulus


def decode(window, shape, w):
    """Recover a mask in each row by inverting the sums over supersets."""
    modulus = fmpz(1) << shape.width
    unscaled = window * inverse_window(w, shape.width) % modulus
    raw = int(unscaled).to_bytes(shape.width // 8, "little")
    step = shape.digit_bits // 8
    sums = [int.from_bytes(raw[i:i+step], "little") for i in range(0, len(raw), step)]
    for bit in range(shape.r):
        half = 1 << bit
        for start in range(0, shape.rows, 2 * half):
            for i in range(start, start + half):
                sums[i] -= sums[i + half]
    masks = []
    for t, value in enumerate(sums):
        row, rem = divmod(value, shape.weight(t))
        mask, count = divmod(row, 3 << shape.count_bits)
        assert rem == 0 and 0 <= mask < 1 << shape.columns
        assert mask.bit_count() == count
        masks.append(mask)
    assert sum(mask.bit_count() for mask in masks) == read_count(window, w, shape.count_bits)
    return masks


def diagonal():
    """The visualizer's 32,768-step diagonal and a divisible-by-three control."""
    step = WIDTH + 1
    assert step == 1 << 15
    for residue in (1, 5):
        ks = range(residue, (LAST-1)//step + 1, 6)
        pixels = viewer_sieve(LAST, f"""
        process.stdout.write(primeProgression({1+step*ks[-1]}, {len(ks)}, {6*step}).reverse());
        """)
        labels = [1 + step*k for k in ks]
        assert list(pixels) == [int(fmpz(n).is_prime()) for n in labels]
        print("Grid k mod 6, pixels, primes", residue, len(ks), sum(pixels))
        if residue == 1:
            assert not any(pixels) and all(n % 3 == 0 for n in labels)
            continue

        # Inside a group k is constant modulo 16, so four bits count up to eight hits.
        batches = 0
        outcomes = set()
        for start in range(8):
            for i in range(start, len(ks), 64):
                group = slice(i, i + 64, 8)
                candidates = labels[group]
                modulus = prod(candidates)
                exponent = (step // 2) * lcm(*ks[group])
                d = (pow(fmpz(3), exponent, modulus) + 1).gcd(modulus)
                expected = prod(n for n, prime in zip(candidates, pixels[group]) if prime)
                assert d == expected
                count = read_count(d // step, ks[i], 4)
                assert count == sum(pixels[group])
                if len(candidates) == 8:
                    assert modulus % (step*16) == 1 + 8*step
                    outcomes.add(count)
                batches += 1
        print("Diagonal batches, counts at identical low 19 product bits", batches, sorted(outcomes))


def sparse_gcd(shape, s, w, labels):
    """Apply the odd multiple R-1 to avoid constructing the long common exponent."""
    modulus = prod(labels)
    x = pow(fmpz(3), (w * shape.common) << (s-1), modulus)
    return (pow(x, 1 << shape.width, modulus) + x).gcd(modulus)


def swapped_pairs(shape, s, w, ns, reference):
    """Find products with matching low bits and unequal prime counts."""
    for t in range(shape.rows // 4):
        u = t + 3 * (shape.rows // 4)
        x, y = t*shape.columns, u*shape.columns
        for a in range(shape.columns):
            for b in range(a+1, shape.columns):
                pairs = [(x+a, y+b), (x+b, y+a)]
                totals = [int(reference[i])+int(reference[j]) for i, j in pairs]
                if totals[0] == totals[1]:
                    continue
                products = [ns[i]*ns[j] for i, j in pairs]
                low = s + shape.count_bits + a + shape.width//4
                assert (products[0]-products[1]) % (1 << low) == 0
                for pair, total in zip(pairs, totals):
                    gcd = sparse_gcd(shape, s, w, [ns[i] for i in pair])
                    assert read_count(gcd >> s, w, shape.count_bits) == total
                return s, t, u, a, b, low, totals


def reduced():
    w = fmpz.primorial_ui(19) // 6
    base = fmpz(3)
    totals = [0.0, 0.0, 0.0]
    for shape in (Layout(2, 4, 6, 24), Layout(3, 4, 6, 24), Layout(2, 4, 24, 64)):
        h = shape.common * shape.multiplier(shape.rows-1)
        coefficients = [shape.weight(t) * shape.multiplier(t) * b
                        for t in range(shape.rows) for b in shape.seeds]
        assert len(set(coefficients)) == len(coefficients)
        assert all(h % v == 0 and v % 6 == 1 for v in coefficients)
        first = max(shape.width, (w*h).bit_length()) + 1
        first += (first % 2 == 0)
        times = [0.0, 0.0, 0.0]
        counts = []
        witness = None
        for s in range(first, first+32, 2):
            scale = w << s
            ns = [scale*v+1 for v in coefficients]
            assert all(n % 12 == 5 and n < 1 << (2*s) for n in ns)
            reference = [bool(n.is_prime()) for n in ns]
            counts.append(sum(reference))
            expected = prod(n for n, flag in zip(ns, reference) if flag)
            begin = process_time()
            direct = [pow(base, (n-1)//2, n) == n-1 for n in ns]
            times[0] += process_time() - begin
            assert direct == reference
            begin = process_time()
            modulus = prod(ns)
            d = (pow(base, scale*h//2, modulus) + 1).gcd(modulus)
            times[1] += process_time() - begin
            begin = process_time()
            sparse = sparse_gcd(shape, s, w, ns)
            times[2] += process_time() - begin
            assert d == sparse == expected
            window = (d >> s) % (1 << shape.width)
            masks = decode(window, shape, w)
            assert [bool(m & (1 << j)) for m in masks for j in range(shape.columns)] == reference

            if witness is None:
                witness = swapped_pairs(shape, s, w, ns, reference)
        print(shape, "first s, labels, hits, counts", first, len(ns)*len(counts), sum(counts), counts)
        print("CPU seconds separate, shared, sparse", [round(value, 6) for value in times])
        print("Swap witness (s,t,u,a,b,low bits,prime counts)", witness)
        assert witness is not None
        totals = [a+b for a, b in zip(totals, times)]
    print("Total seconds, shared/direct and sparse/direct ratios", totals,
          totals[1]/totals[0], totals[2]/totals[0])


def viewer_mask(shape, w):
    """Input a known mask of ordinary primes to stress the full-size decoder."""
    n = shape.rows * shape.columns
    limit = 2*n+1
    pixels = viewer_sieve(LAST, f"""
    process.stdout.write(primeProgression({limit}, {n}, 2).reverse());
    """)
    flags = np.frombuffer(pixels, dtype=np.uint8)
    independent = np.ones(n, dtype=np.uint8)
    for p in range(3, isqrt(limit)+1, 2):
        if independent[(p-3)//2]:
            independent[(p*p-3)//2::p] = 0
    assert np.array_equal(flags, independent)

    # Evaluate the integer sum directly by grouping factors 1+R^(2^j).
    # This input uses ordinary primes as supplied positions, not target labels.
    rows = flags.reshape(shape.rows, shape.columns)
    seeds = shape.seeds
    partial = [fmpz(shape.weight(t) * sum(b for b, bit in zip(seeds, row) if bit))
               for t, row in enumerate(rows)]
    for j in range(shape.r):
        shift = shape.digit_bits << j
        partial = [a + b + (b << shift) for a, b in zip(partial[::2], partial[1::2])]
    modulus = fmpz(1) << shape.width
    assert 0 <= partial[0] < modulus
    window = partial[0] * (w % modulus) % modulus
    begin = process_time()
    count = read_count(window, w, shape.count_bits)
    masks = decode(window, shape, w)
    actual = b"".join(mask.to_bytes(shape.columns//8, "little") for mask in masks)
    elapsed = process_time() - begin
    assert count == int(flags.sum()) and actual == np.packbits(flags, bitorder="little").tobytes()
    print("Viewer control bits, set, input bytes, output bytes, decode CPU s, SHA-256",
          n, count, shape.width//8, len(actual), round(elapsed, 5), sha256(actual).hexdigest())


def modulus_bound(shape, selected):
    """Bound overlap inside the most populated block of 128 consecutive rows."""
    rows = 128
    assert shape.columns == 256 and shape.rows >= rows
    blocks = shape.rows // rows
    in_block = (selected + blocks - 1) // blocks
    assert max(shape.seeds).bit_length() <= 281 and shape.correction.bit_length() <= 25
    ratios = {(t & ~u, u & ~t, t.bit_count()%2 - u.bit_count()%2)
              for t in range(rows) for u in range(t)}
    assert all(a > b for a, b, _ in ratios)
    column_pairs = shape.columns * (shape.columns-1)
    loss = (column_pairs+1) * sum(shape.digit_bits*a+307 for a, _, _ in ratios)
    loss += (column_pairs//2) * 281
    bits = in_block*332_192_809 - loss
    print("Selected, block population bound, ratio classes, lost bits, LCM bits",
          selected, in_block, len(ratios), loss, bits)
    return bits


def target():
    shape = Layout(15, 256, 24, 328)
    s = 235_387_244
    w = fmpz.primorial_ui(1 << 26) // 6
    assert w.bit_length() == 96_805_568 and (w % 3) * pow(2, s, 3) % 3 == 1
    assert shape.width < s and all(b % 6 == 1 for b in shape.seeds)
    wa = w * shape.common
    assert wa.bit_length() + shape.digit_bits*(shape.rows-1) + 1 < s
    log2 = arb(2).log()
    log_scale = s*log2 + arb(w).log()
    # The product u_t lies in [R^t, R^t/(1-1/R)). Both the relative
    # excess and the +1 in the label are covered by this log error.
    err = arb(2)**-300
    smallest = log_scale + arb(shape.seeds[0]).log()
    largest = (log_scale + arb(shape.seeds[-1]*shape.correction).log()
               + (shape.width-shape.digit_bits)*log2)
    assert (shape.rows-1).bit_count() % 2 == 1
    for x in (smallest, largest):
        digits = (x / arb(10).log()).floor().unique_fmpz()+1
        assert digits-1 < x/arb(10).log() and (x+err)/arb(10).log() < digits
        print("Digits and log2 N", digits, x/log2)
    assert smallest > 100_000_000*arb(10).log() and smallest > 332_192_809*log2
    count = shape.rows * shape.columns
    sum_logs = count*log_scale + shape.rows*sum(arb(b).log() for b in shape.seeds)
    sum_logs += (count//2)*(arb(shape.correction).log() + (shape.width-shape.digit_bits)*log2)
    print("Product TB, lower and upper", sum_logs/log2/8e12, (sum_logs+count*err)/log2/8e12)
    squares = wa.bit_length()-1 + s-1 + shape.width
    rate = 320_000_000_000 * 365.25 * 86400
    print("Bits A, WA, tail squares, total binary squares", shape.common.bit_length(),
          wa.bit_length(), s-1+shape.width, squares)
    print("One write per square at 320 GB/s, product device-years", sum_logs/log2/8*squares/rate)
    # Conditional scenarios under a favorable cap of one chance in seven million.
    # The union bound requires no independence. The second scenario assumes it.
    independent = ceil(log(0.5) / log1p(-1/7_000_000))
    for selected in (3_500_000, independent, count-214):
        bound = modulus_bound(shape, selected)
        print("LCM write bound in device-years", bound/8*squares/rate)
    # Independently materialize a label reported by grid_gaussian_scalar_sieve.
    t = 8114
    v = shape.seeds[0] * shape.weight(t) * shape.multiplier(t)
    label = 1 + ((w*v) << s)
    factor = 67_108_933
    quotient, remainder = divmod(label, factor)
    assert remainder == 0 and quotient*factor == label and quotient > 1
    print("Exact division of label (0, 8114), bits, factor", label.bit_length(), factor)
    viewer_mask(shape, w)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    ctx.prec = 144
    ctx.threads = 1
    diagonal()
    reduced()
    target()
