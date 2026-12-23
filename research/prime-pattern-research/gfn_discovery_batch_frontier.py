"""Quantify changing cyclotomic fraction tables on real GFN exponent streams."""

from argparse import ArgumentParser
from decimal import Decimal, localcontext
from itertools import product
from math import gcd, isqrt, prod

import gmpy2 as mp

from gfn_axis_separation import L, axis, component
from structure import progression_primes


END = 56_032_534_376
SUPPLY = 3_600_000
QUOTAS = (1_562_424, 1_578_221)
THRESHOLD = 183_520_000
SAMPLE = 8
# Uniform zero-based indices in the raw Cartesian grid, before rejection.
DRAWS = (
    5148660, 505524, 2753680, 1935039, 5299592, 3926727, 5160255, 1881348,
    1364212, 2413261, 5483417, 1799765, 441998, 5394166, 4865395, 692895,
    54070, 5492383, 1959104, 3807584, 4832425, 3294585, 3892618, 4637258,
    5568422, 1414039, 4685721, 3714845, 3950374, 733792, 3719387, 893562,
)
RECEIPT = (
    # Draw index, product, exponent bit length and activity count.
    (2, 53687255000, 273836390, 205374510),
    (4, 53428184173, 298943633, 224215950),
    (5, 54494413954, 290794199, 218099866),
    (6, 53900396710, 290661553, 217976316),
    (8, 54819309482, 290866140, 218145709),
    (9, 53550287464, 273805465, 205366632),
    (10, 54185980030, 290725430, 218035801),
    (11, 55929048955, 299497218, 224629641),
)


def activity(h):
    """Nine consecutive transition bits with nonconstant leading three bits."""
    if h.bit_length() < 10:
        return 0
    changes = h ^ (h >> 1)
    marked = changes | (changes >> 1)
    # Exclude the initial one and the six low positions lacking a whole window.
    return mp.popcount(mp.f_mod_2exp(marked, h.bit_length()-3) >> 6)


def paths():
    assert L == 2**23 and (16*52_097_788_600)**4 > 2**158
    assert 7**64 > 2**168 and 3**32 < 2**52 < 3**33
    assert 2*(1 << 40)**2*L == 2**104
    # Rational scalar starts, including the reciprocal-three exception.
    cases = 0
    exceptional = set()
    for numerator, denominator in product(range(1, 6), repeat=2):
        if gcd(numerator, denominator) > 1:
            continue
        for w in range(512):
            a, b = numerator, denominator
            for bit in range(8, -1, -1):
                a, b = a*a*(3 if (w >> bit) & 1 else 1), b*b
                common = gcd(a, b)
                a, b = a//common, b//common
                if max(a, b) >= 2**40:
                    break
            else:
                assert w <= 32 or w >= 480
                assert (numerator, denominator) in ((1, 1), (1, 3))
                exceptional.add(w)
            cases += 1
    assert exceptional == set(range(26)) | set(range(487, 512))
    print("Scalar paths, feasible words", cases, len(exceptional))
    counts = 0
    for h in range(1, 1 << 15, 2):
        bits = bin(h)[3:]
        count = sum(len(set(bits[i:i+3])) > 1 for i in range(len(bits)-8))
        assert activity(mp.mpz(h)) == count
        if len(bits) >= 3:
            word = int(bits[-3:]+"000000", 2)
            assert 33 <= word < 480
        counts += 1
    print("Direct small words checked", counts)


def places():
    assert pow(3, L//2, 2*L) == 1 and pow(3, L//4, 2*L) != 1
    assert 3**102 < 2**164 < 3**104
    assert 3**25 < 2**40 < 3**26
    checked = 0
    for length in (7, 8, 9):
        scale = 1 << length
        for w in range(scale):
            feasible = [v for v in range(-51, 52) if abs(scale*v+w) <= 51]
            assert len(feasible) <= 1
            common = [v for v in feasible if abs(scale*v+w) <= 25]
            assert bool(common) == (w <= 25 or w >= scale-25)
            if length == 9 and 64 <= w < 448:
                assert 26 <= w//2 <= 256-26
            checked += 1
    # After the final mixed bit, 3/pi^2 = conjugate(pi)/pi.
    # In the basis 1, sqrt(-2), both powers fit the box through five squares.
    a, b = 1, 1
    for j in range(6):
        assert max(abs(a), abs(b)) < 2**40
        assert a*a+2*b*b == 3**(1 << j)
        if j < 5:
            a, b = a*a-2*b*b, 2*a*b
    print("Valuation word tests, sixth numerator (a, -b)", checked, a, -b)


def incidence():
    checked = 0
    for sizes in product(range(3), repeat=10):
        pairs = [a*b for a, b in zip(sizes, sizes[1:])]
        total = sum(sizes)
        assert 4*sum(pairs) <= total**2
        assert 6*sum(pairs[:2])+3*sum(pairs[2:]) <= 33*max(sizes)**2
        checked += 1
    record = 2*41*L//8
    fit = (16 << 30)//record
    print("Size vectors, packed bytes, resident entries, maximum lanes",
          checked, record, fit, 33*fit**2)
    for jobs in QUOTAS:
        bounds = [1+isqrt((jobs-1)//k) for k in (6, 33, 21)]
        occurrence = 1+isqrt((2*jobs-1)//3)
        fixed = 1+isqrt((4*jobs-1)//3)
        assert bounds[1] > fit
        print("Jobs, union, initial and stronger peak, initial and stronger occurrences",
              jobs, *bounds, occurrence, fixed)


def panel():
    xs = axis(237377, 247389, "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067")
    ys = axis(219468, 228725, "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9")
    primes = progression_primes(2*L, 1 << 40)
    assert len(primes) == 4882 and len(xs) == len(ys) == 2400
    return dict(xs), dict(ys), primes


def eligible(x, y, xs, ys, primes):
    value = x*y
    if value > END:
        return False
    factors = xs[x]+ys[y]
    factors.pop(2, None)
    if gcd(*factors.values()) > 1:
        return False
    return all(pow(16*value, L, q) != q-1 for q in primes)


def triple(xs, ys, primes):
    # Three rows on a common x with y offsets -1, 2, 3 times a single gap.
    for x in list(xs)[:12]:
        for left in ys:
            for gap in range(1, 25):
                y = left+gap
                keys = (left, y+2*gap, y+3*gap)
                if not all(v in ys for v in keys):
                    continue
                if not all(eligible(x, v, xs, ys, primes) for v in keys):
                    continue
                center, a = 16*x*y, 16*x*gap
                assert max(center, a, abs(6*a-center), 4*a+center) < 2**40
                for v in keys:
                    z = 16*x*v-center
                    assert max(abs(z), abs(4*a-z)) < 2**40 and z and 4*a != z
                    assert (z+6*a)*a*a == z*z*(4*a-z)
                for z in range(-4, 5):
                    assert (z+6*a)*a*a-z*z*(4*a-z) == (z+a)*(z-2*a)*(z-3*a)
                print("Three-lane witness", x, keys, center, a)
                # Without the coefficient box, one nonzero defect can cover four.
                fourth = next(v for v in ys if v not in keys and eligible(x, v, xs, ys, primes))
                bases = [16*x*v for v in (*keys, fourth)]
                assert len(set(bases)) == 4 and 1+prod(bases) > 2**40
                assert all(prod(z-v for v in bases) == 0 for z in bases)
                print("Wide control, fourth y and constant bits", fourth, (1+prod(bases)).bit_length())
                return
    raise AssertionError("no legal triple in assigned search")


def candidates(xs, ys, primes, *, draws=DRAWS, sample=SAMPLE):
    left, right = list(xs), list(ys)
    used = 0
    for i, draw in enumerate(draws, 1):
        ix, iy = divmod(draw, len(right))
        x, y = left[ix], right[iy]
        value = x*y
        if any(value % v == 0 and value//v in ys for v in left[:ix]):
            continue
        if not eligible(x, y, xs, ys, primes):
            continue
        factors = xs[x]+ys[y]
        shift = factors.pop(2, 0)
        core = value >> shift
        parts = sorted((p**e, p) for p, e in factors.items())
        assert prod(term for term, _ in parts) == core and len(parts) <= 9
        omit = 0 if len(parts) <= 4 else max(1, len(parts)-6)
        denominator = prod(component(p) for _, p in parts[omit:])
        yield i, x, y, core, denominator
        used += 1
        if used == sample:
            return
    raise AssertionError("fewer than eight draws accepted")


def samples(xs, ys, primes, *, physical):
    assert len(RECEIPT) == SAMPLE
    for row, saved in zip(candidates(xs, ys, primes), RECEIPT, strict=True):
        i, x, y, core, denominator = row
        assert (i, x*y) == saved[:2] and saved[3] >= THRESHOLD
        if not physical:
            continue
        h, remainder = divmod(mp.mpz(core)**L, denominator)
        assert remainder == 0 and h % 2 == 1
        for q in (1_000_000_007, 1_000_000_009):
            assert h % q == (pow(core, L, q)*pow(denominator, -1, q)) % q
        total = activity(h)
        print("Draw, X, Y, D, W bits, mixed bits, active windows",
              i, x, y, x*y, denominator.bit_length(), h.bit_length(), total)
        assert (i, x*y, h.bit_length(), total) == saved
        del h


def price():
    # Largest replacement-sampling count rejected by eight successes.
    lo, hi = 0, SUPPLY
    while hi-lo > 1:
        m = (lo+hi)//2
        if 20*m**SAMPLE < SUPPLY**SAMPLE:
            lo = m
        else:
            hi = m
    print("Rejected count, first retained count, risk", lo, hi, (lo/SUPPLY)**SAMPLE)
    for jobs in QUOTAS:
        rows = jobs-(SUPPLY-hi)
        active = rows*THRESHOLD
        # 5*sqrt(6*jobs)*slots >= active.
        slots = isqrt((active**2-1)//(150*jobs))+1
        assert (slots-1)**2*150*jobs < active**2 <= slots**2*150*jobs
        seconds = Decimal(".00648008869930816857")
        print("Jobs, retained, occurrences, T4-years, break-even ms", jobs, rows, slots,
              round(slots*seconds/31_557_600, 9), round(Decimal(31_557_600_000)/slots, 9))
        assert slots*seconds > 31_557_600
        # Keep only the R guaranteed lanes. Each marked nine-bit word gives
        # one eight-bit word, using nine consecutive state layers.
        divisor = 81*6*rows
        improved = isqrt(((2*active)**2-1)//divisor)+1
        assert (improved-1)**2*divisor < 4*active**2 <= improved**2*divisor
        print("Refined occurrences, T4-years, break-even ms, one-write T4-years",
              improved, round(improved*seconds/31_557_600, 9),
              round(Decimal(31_557_600_000)/improved, 9),
              round(Decimal(improved*2*41*L//8)/320_000_000_000/31_557_600, 9))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--physical", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    paths()
    places()
    incidence()
    tables = panel()
    triple(*tables)
    samples(*tables, physical=args.physical)
    if not args.physical:
        print("Using recorded activity counts. Pass --physical to regenerate them.")
    with localcontext() as context:
        context.prec = 50
        price()
