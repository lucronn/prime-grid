"""Exact controls for single-bit and packed reads of the binary theta square."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, prod
from random import Random

from flint import arb, ctx, fmpz

from prime_norm_window_heat import Row, count_signed, select, word
from prime_norm_window_turns import H, WIDTHS, constant, positive, proof, trial
from structure import primes_through


class BinarySquare:
    """Lower dyadic endpoint and rigorous truncation error for small tests."""

    def __init__(self, limit):
        root = isqrt(limit+128)+1
        scale = root**2
        theta = fmpz(1) << scale
        for x in range(1, root+1):
            theta += fmpz(2) << (scale-x*x)
        self.value = theta**2
        self.bits = 2*scale
        self.limit = limit
        # The omitted theta tail is at most 4 times its first power of two.
        self.error = (root+1)**2-5
        assert self.error > limit+120

    def floor_at(self, index):
        assert 0 <= index <= self.limit
        shift = self.bits-index
        low = self.value >> shift
        assert (self.value+(fmpz(1) << (self.bits-self.error))) >> shift == low
        return low

    def integer_part(self, labels):
        # Omit only sufficiently late binary digits in each individual product.
        scaled = sum((self.value >> (self.bits-n-80))*w for n, w in labels)
        err = sum(2*w for n, w in labels)
        assert max(n for n, w in labels) <= self.limit
        assert scaled >> 80 == (scaled+err) >> 80
        return scaled >> 80


def upper_tail(hist, n):
    """Upper bound for the positive tail after the nth coefficient."""
    width = 48
    bound = sum(hist[n+k] << (width-k) for k in range(1, width+1))
    return Fraction(bound+8*(n+width+2), 1 << width)


def fixed_small_guards(square, hist):
    period = 8*9*7*121
    base = next(n for n in range(5, period, 8)
                if n % 9 == 4 and n % 7 == 2 and n % 121 == 8)
    stats = Counter()
    for n in range(base, square.limit, period):
        assert not hist[n-1] and not any(hist[n+1:n+4])
        bit = int(square.floor_at(n-3) % 2)
        count = positive(n, 4)
        assert hist[n] == 8*count
        good = upper_tail(hist, n) < 8
        if good:
            assert bit == count % 2
        stats["tested"] += 1
        stats["certified"] += good
        stats["errors"] += bit != count % 2
        stats["ones"] += bit
    print("fixed guards", base, period, dict(stats))


def direct_bits(square, hist):
    stats = Counter()
    depth = 4
    step = 56*3**depth
    origin = constant(3**depth, 7)
    candidates = {}
    for n in range(origin, 3**(3*depth), step):
        assert hist[n] == 8*positive(n, 4)
        count = hist[n]//8
        value = int(square.floor_at(n) % 32)
        clean = hist[n-1] == 0 and upper_tail(hist, n) < 8
        if clean:
            assert value//8 % 2 == count % 2
            candidates[n] = count
            stats["positions"] += 1
            stats["wrong bit"] += value//16 != count % 2
        stats["dirty"] += not clean
    choices = {}
    for degree in (1, 2, 3):
        rows = [Row(n, step*j, degree) for n in candidates for j in range(1, 11)
                if all(n+step*j*i in candidates for i in range(1, 2**degree-1))]
        assert rows
        choices[degree] = rows
    random = Random(1289)
    for _ in range(240):
        rows = [random.choice(choices[d]) for d in (3, 2, 1)]
        labels = word(rows, 5)
        observed = 0
        for n, w in labels:
            if square.floor_at(n-3) % 2:
                observed ^= w
        full = sum(candidates[n]*w for n, w in labels)
        assert all(sum(candidates[r.start+r.step*j] for j in range(r.width)) < 32 for r in rows)
        chosen, answer = select(rows, observed, 5)
        assert (chosen, answer) == select(rows, full, 5)
        stats["row "+str(chosen+1)] += 1
        stats["multiple marks"] += sum(candidates[n] % 2 for n, _ in labels) > 1
        if answer is None:
            stats["empty"] += 1
        else:
            assert proof(answer, depth) == trial(answer)
            stats["proved" if trial(answer) else "rejected"] += 1
            stats["last"] += answer == rows[chosen].last
    assert all(stats[key] for key in ("wrong bit", "empty", "proved", "rejected", "last"))
    print("single bit", dict(stats))


def natural_gaps(square, hist):
    """Find reduced-width three-row panels by actual two-sided gaps."""
    clean = []
    controls = Counter()
    # The first two positive offsets always vanish. Force a large third one.
    forced = 8*5*13*17*29-3
    assert hist[forced+3] == 64
    # Five sites, seven one-bit digits, three orientation bits.
    for n in range(13, square.limit-48, 8):
        if n < 4096 or n == forced:
            residue = int(square.floor_at(n) % 16)
            affects_left = 2*hist[n-1] % 16
            controls["wrong left"] += bool(affects_left) and residue//8 != hist[n]//8 % 2
            controls["wrong right"] += not affects_left and residue//8 != hist[n]//8 % 2
        if hist[n] > 8:
            continue
        left = sum(hist[n-j] << j for j in range(1, 10))
        if left % 1024 == 0 and not any(hist[n+1:n+10]):
            if upper_tail(hist, n) < Fraction(1, 1024):
                clean.append(n)
    available = set(clean)
    runs = []
    for i, n in enumerate(clean):
        for last in clean[i+1:]:
            mid = (n+last)//2
            if mid in available and hist[n]+hist[mid]+hist[last] <= 8:
                runs.append(Row(n, mid-n, 2))
                if len(runs) >= 64:
                    break
        if len(runs) >= 64:
            break
    print("gap candidates", len(clean), "runs", len(runs), dict(controls))
    assert runs and all(controls[k] for k in ("wrong left", "wrong right"))
    random = Random(233)
    stats = Counter()
    examples = []
    for _ in range(96):
        rows = [random.choice(runs)]+[Row(random.choice(clean), 8, 1) for _ in range(2)]
        labels = word(rows, 1)
        expected = sum(hist[n]*w for n, w in labels)
        assert expected < 1024
        assert sum(w*upper_tail(hist, n) for n, w in labels) < Fraction(1, 4)
        whole = square.integer_part(labels)
        assert whole % 1024 == expected
        assert select(rows, int(whole % 1024)//8, 1) == select(rows, expected//8, 1)
        stats["panels"] += 1
        stats["nonzero"] += bool(expected)
        stats["last"] += bool(hist[rows[0].last])
        stats["missing orientation bits"] += int(whole % 128)//8 != expected//8
        if expected and len(examples) < 12:
            examples.append(int(whole % (1 << 4096)))
    print("packed", dict(stats))
    assert len(examples) == 12 and stats["last"] and stats["missing orientation bits"]
    return examples


def residue(numerator, denominator, shift, bits):
    """Nearest integer with upward ties, modulo a power of two."""
    period = denominator << bits
    remainder = numerator*pow(2, shift, period) % period
    return ((2*remainder+denominator)//(2*denominator)) % (1 << bits)


def convergent(integer, width):
    """Stop as soon as a convergent certifies the requested absolute precision."""
    scale = 1 << width
    target = integer % scale
    x, y = target, scale
    old_p, p, old_q, q = 0, 1, 1, 0
    while y:
        multiple, rem = divmod(x, y)
        old_p, p = p, multiple*p+old_p
        old_q, q = q, multiple*q+old_q
        if 8*abs(target*q-p*scale) <= q:
            return p, q
        x, y = y, rem
    raise AssertionError("finite fraction did not terminate")


def quotient_tests(examples):
    stats = Counter()
    for a, b, shift in product(range(-15, 16), range(1, 50), (0, 1, 5, 23, 129)):
        exact = ((a << (shift+1))+b)//(2*b)
        assert residue(a, b, shift, 7) == exact % 128
        stats["quotients"] += 1
        stats["ties"] += (a << shift) % b * 2 == b
        stats["wraps"] += exact % 128 == 0 and a % b != 0
    assert stats["ties"] and stats["wraps"]
    print("quotient", dict(stats))
    for width in (32, 64, 128, 256, 512, 1024, 2048, 4096):
        lengths = []
        for integer in examples:
            a, b = convergent(integer, width)
            assert residue(a, b, width, 10) == integer % 1024
            lengths.append(b.bit_length())
        print("known suffix", width, "denominator bits", min(lengths), max(lengths))


def guarded_offsets(primes, sign=1):
    period = 8*prod(p*p for p in primes)
    offsets = []
    for index in range(1 << len(primes)):
        e = 0
        for bit, p in enumerate(primes):
            if index >> bit & 1:
                base = period//(p*p)
                e += sign*(p+1)*base*pow(base, -1, p*p)
        offsets.append(2*index*period+e % period)
    return offsets


def collision(offsets, denominator, radix_bits):
    """Find two subsets with equal residue, normalize to the highest index."""
    sums = {0: 0}
    for j, shift in enumerate(offsets):
        step = pow(2, radix_bits*shift, denominator)
        for previous, mask in list(sums.items()):
            new = (previous+step) % denominator
            new_mask = mask+(1 << j)
            if new in sums:
                old = sums[new]
                return [((new_mask >> i) & 1)-((old >> i) & 1) for i in range(j+1)]
            sums[new] = new_mask
    raise AssertionError("insufficient positions")


def triangular(square, hist):
    stats = Counter()
    random = Random(127)
    for primes in ((3, 7), (3, 11), (7, 11)):
        original = guarded_offsets(primes)
        wrong = guarded_offsets(primes, -1)
        period = 8*prod(p*p for p in primes)
        origin = 1+4*prod(p*p for p in primes)
        for n in range(origin, square.limit-48, period):
            if n <= max(original+wrong)+10:
                continue
            gaps = {b-a for a in original for b in original if a < b}
            assert all(hist[n-d] == 0 for d in gaps)
            stats["zero shifts"] += len(gaps)
            stats["opposite leakage"] += sum(hist[n-b+a] != 0 for a in wrong for b in wrong if a < b)
            if hist[n] % 16 != 8 or upper_tail(hist, n) >= 1 or hist[n-1] % 8:
                continue
            span = min(8, (n-10)//(7*period))
            if not span:
                continue
            for _ in range(64):
                offsets = [e % period+period*(2*i*span+random.randrange(span))
                           for i, e in enumerate(original)]
                gaps = {b-a for a in offsets for b in offsets if a < b}
                assert all(hist[n-d] == 0 for d in gaps)
                stats["lifted families"] += 1
                if all(not hist[n-d-1] % 8 and upper_tail(hist, n-d) < 1 for d in gaps):
                    break
            else:
                continue
            stats["apertures"] += 1
            whole = square.floor_at(n)
            assert whole % 16 == 8 and all((whole >> d) % 16 == 0 for d in gaps)
            for b in range(1, 16):
                coeff = collision(offsets, b, 1)
                top = offsets[len(coeff)-1]
                multiple = sum(v << j for j, v in zip(offsets, coeff))
                assert multiple % b == 0 and coeff[-1] == 1
                observed = sum(v*((whole >> (top-j)) % 16) for j, v in zip(offsets, coeff))
                assert observed % 16 == 8
                scaled = sum(v*(whole << j) for j, v in zip(offsets, coeff)) >> top
                assert min(scaled % 16, (-scaled) % 16) >= 4
                stats["denominators"] += 1
                stats["signed"] += -1 in coeff
    print("binary triangle", dict(stats))
    assert stats["apertures"] and stats["opposite leakage"] and stats["signed"]


def physical_guards():
    lower = 1 << 19
    stop = 1 << 20
    primes = [p for p in primes_through(stop) if p > lower and p % 4 == 3]
    shifts = list(range(-6032, 0))+list(range(1, 6529))
    assert len(shifts) == 12560 and len(primes) >= len(shifts)+80
    used = primes[:12640]
    for p, k in zip(used, shifts):
        label = p-k
        assert 0 < label < p*p and label % p and (label+k) % (p*p) == p
        assert label+6529 > p and label+(1 << 18) < 2*p
    for p in used[-80:]:
        assert (1-(1+p)) % (p*p) == p*p-p
        for bit in (-1, 0, 1):
            assert (1-bit*(1+p)+6529) % p != 0
    length = prod(used).bit_length()
    assert length <= 252800 and 450000-length > 197000
    assert 3+2*length < 506000
    assert 3+2*252800+81+520000 < 1026000
    assert 1026000//2 < 520000
    assert 2**80 > 320*10**9*8*365*86400
    assert 23+6030+160+75-6528 < -200
    assert 23+6030+160+75+20040-2**18 < -200
    assert 23+6030+160+H+8-2*H < -200
    assert prod(used[-80:]).bit_length() > 1520
    assert sum(WIDTHS) == 8388605
    with ctx.workprec(128):
        assert arb(3).log()/arb(2).log()*12640+2 < 20040
        assert arb(2).log()*H < 2**28
    print("physical primes", len(primes), used[0], used[-1], "extra bits", length)


if __name__ == "__main__":
    physical_guards()
    limit = 600000
    table = count_signed(limit+48)
    constant_square = BinarySquare(limit)
    fixed_small_guards(constant_square, table)
    direct_bits(constant_square, table)
    examples = natural_gaps(constant_square, table)
    quotient_tests(examples)
    triangular(constant_square, table)
