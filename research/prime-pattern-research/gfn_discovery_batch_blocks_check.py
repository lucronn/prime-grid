"""Independent row-block census, interval extraction and 25-bit word check."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import ceil, gcd, prod

from flint import fmpz
from gmpy2 import iroot, mpz

from gfn_discovery_batch_blocks import RAW, RECEIPTS as MAIN_RECEIPTS


L = 1 << 23
WIDTH = 131_072
LENGTH = WIDTH+24
BLOCKS = 1_855
JOBS = (1_562_424, 1_578_221)
RECEIPTS = (
    (1, 242609, 227543, 993, 98_378, 130_740,
     "5c4e61db762a9ce7a96d5fa96304154291c6c08fbea3bcf35b280200d81d6957"),
    (2, 243886, 219883, 628, 98_269, 130_826,
     "2b95243819b3ad125c5fe6ab5c2fba0b35473becce4701eec3f650a90b424701"),
)


def axis(start, end):
    pairs = []
    for n in range(start, end+1):
        if n % 3 and n % 16:
            fac = fmpz(n).factor()
            if sum(int(e) for _, e in fac) > 1:
                pairs.append((int(fac[-1][0]), n))
    return sorted(n for _, n in sorted(pairs)[:2400])


def first_rows():
    left = axis(237377, 247389)
    right = axis(219468, 228725)
    right_set = set(right)
    for values, expected in (
        (left, "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067"),
        (right, "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9"),
    ):
        assert sha256(b"".join(x.to_bytes(8, "little") for x in values)).hexdigest() == expected
    primes = [q for q in range(2*L+1, 1 << 40, 2*L) if fmpz(q).is_prime()]
    assert len(primes) == 4882
    for index, raw in enumerate(RAW, 1):
        cell, block = divmod(raw, BLOCKS)
        i, j = divmod(cell, 2400)
        x, y = left[i], right[j]
        d = x*y
        if d > 56_032_534_376:
            continue
        if min(t for t in left if d % t == 0 and d//t in right_set) != x:
            continue
        core = d//(d & -d)
        factors = [(int(p), int(e)) for p, e in fmpz(core).factor()]
        if gcd(*(e for p, e in factors)) != 1:
            continue
        for q in primes:
            r = 16*d % q
            for _ in range(23):
                r = (r*r) % q
            if r+1 == q:
                break
        else:
            parts = sorted((p**e, p) for p, e in factors)
            skip = sum(len(parts) >= n for n in (5, 8, 9))
            w = 1
            for _, p in parts[skip:]:
                z = 1
                while z.bit_length() <= 37:
                    z *= p
                w *= z
            assert prod(t for t, _ in parts) == core and pow(core, L, w) == 0
            yield index, x, y, block, core, w


def truncate(core, w, block, steps=23):
    """Propagate one nonnegative lower integer and an outward error."""
    offset = block*WIDTH
    precision = core.bit_length()*(1 << steps)-offset+64
    low = mpz(core)
    gap = scale = 0
    for _ in range(steps):
        scale *= 2
        uncertainty = gap*(2*low+gap)
        square = low*low
        trim = max(0, square.bit_length()-precision)
        low = square >> trim
        gap = ((square+uncertainty) >> trim)-low+int(trim > 0)
        scale += trim
    tail = offset-scale
    assert tail >= 0
    first = (low >> tail)//w
    last = ((low+gap) >> tail)//w
    assert first == last
    return int(first[:LENGTH]), scale


def inspect(value):
    digits = f"{value:0{LENGTH}b}"
    marks = sum(digits[i:i+3] not in ("000", "111") for i in range(24, LENGTH-7))
    freq = Counter(digits[i:i+25] for i in range(WIDTH))
    digest = sha256(value.to_bytes(LENGTH//8, "big")).hexdigest()
    assert sum(freq.values()) == WIDTH
    assert marks-8*(WIDTH-len(freq)+398) >= 90_000
    return marks, len(freq), sorted(Counter(freq.values()).items()), digest


def small():
    checked = trimmed = 0
    for core, steps in product((9, 85, 625, 2187), (15, 16)):
        divisor = next(p for p in (3, 5) if core % p == 0)**13
        exact, remainder = divmod(mpz(core)**(1 << steps), divisor)
        assert remainder == 0
        for block in range(1+exact.bit_length()//WIDTH):
            shifted, scale = truncate(core, divisor, block, steps)
            offset = block*WIDTH
            assert shifted == exact[offset:offset+LENGTH]
            checked += 1
            trimmed += scale > 0
    assert trimmed > 0
    print("Exact small blocks, nonzero truncations", checked, trimmed)


def signed_checks():
    # Enumerate every attainable low residue, including negative signed cuts.
    three_sets = parity = 0
    for k in (1, 2):
        ds = range(-k, k+1)
        errors = range(1-k, k+1)
        mask = 31
        for r in range(16):
            possible = set()
            for digit in ds:
                words = set()
                for before, bit in product(errors, (0, 1)):
                    after = 2*before+digit-bit
                    if after not in errors:
                        continue
                    tag = (2*(r-before)+bit) & mask
                    assert tag == (2*r+digit-after) & mask
                    words.add(tag)
                possible.update(words)
                for a, b in combinations(words, 2):
                    assert min((a-b) & mask, (b-a) & mask) < 2*k
            assert len(possible) == 4*k
            for a, b, c in combinations(sorted(possible), 3):
                assert min(b-a, c-b, 32+a-c) < 2*k
                three_sets += 1
        # Any marked eight-bit word is impossible as a fully exact run.
        for word, end in product(range(32, 224), errors):
            value = word+end
            assert min(value, 256-value) > 25
        # At maximal mark weight the entering bit differs from both next bits.
        for word, bit, before, digit, end in product(range(128), (0, 1), errors, ds, errors):
            if word >> 5 == 3*bit:
                continue
            after = 2*before+digit-bit
            if after not in errors:
                continue
            for valuation in range(-k, k+1):
                if abs(128*(valuation-after)+word+end) <= 25:
                    assert digit == valuation+1-2*before
                    parity += 1
    print("Separated-triple exclusions, eight-mark parity cases", three_sets, parity)


def sample_bounds():
    universe = 3_600_000*BLOCKS
    band = 320_000_000_000*31_557_600
    record = 2*41*L//8
    for draws in (13, 14):
        bound = 1+int(iroot(universe**draws//20, draws)[0])
        assert 20*(bound-1)**draws <= universe**draws < 20*bound**draws
        for quota in JOBS:
            retained = bound-(3_600_000-quota)*BLOCKS
            print("Draws, bound, quota, retained blocks", draws, bound, quota, retained)
            for refine in (False, True):
                lengths = {}
                for slots in range(1, 200):
                    marks = 90_000+(16*(199-slots) if refine else 0)
                    loads = ceil(Fraction(retained*marks, 39*slots-21))
                    lengths[slots] = Fraction(loads*record, band)
                    if slots == 199:
                        years = loads*Fraction("0.00648008869930816857")/31_557_600
                        assert years > 1
                        print("At 199, admissions, years, ms", loads, float(years),
                              31_557_600_000/loads)
                assert (lengths[32] > 1) == (draws == 14)
                print("Refined, largest slots, years at 32", refine,
                      max(c for c in lengths if lengths[c] > 1), float(lengths[32]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    parser = ArgumentParser()
    parser.add_argument("--physical", action="store_true")
    args = parser.parse_args()
    small()
    signed_checks()
    sample_bounds()
    rows = first_rows()
    assert len(MAIN_RECEIPTS) == 14
    for number, recorded in enumerate(MAIN_RECEIPTS):
        i, x, y, block, d, w = next(rows)
        assert (i, x*y, block) == recorded[:3]
        if number >= len(RECEIPTS):
            continue
        receipt = RECEIPTS[number]
        assert (i, x, y, block) == receipt[:4]
        assert (recorded[4], WIDTH-recorded[5], recorded[-1]) == receipt[4:]
        print("Draw, x, y, block, d, W bits", i, x, y, block, d, w.bit_length())
        if args.physical:
            value, scale = truncate(d, w, block)
            m, u, histogram, digest = inspect(value)
            assert (m, u, digest) == receipt[4:]
            print("Dropped bits, M, U, histogram, SHA-256", scale, m, u, histogram, digest)
    print("Independent accepted draw checks", len(MAIN_RECEIPTS))
