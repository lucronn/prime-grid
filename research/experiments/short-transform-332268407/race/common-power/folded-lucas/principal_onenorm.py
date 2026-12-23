"""Single-norm divisor recovery, batched trial roots and compact prize-size points."""

from hashlib import sha256
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from principal_euler import masked
from principal_orthogonal import MODULI, binary_sum
from principal_words import ELIGIBLE as BEFORE, STOP as START, word_mask
from proth_eta import COUNT, EXPONENT, special_multipliers
from proth_eta_artin import clear
from proth_eta_inverse import small_primes
from proth_eta_lattice import reduced_forms


STOP = START + (1 << 21)
ELIGIBLE = 4_798_529
MASK_SHA = "9f3f9918e40cec29a753608a66fbaeba400a0c37fd95edfb9abde61b32165868"
HITS = [
    (60_967_505, 17_186_301_257), (14_408_971, 17_186_441_171),
    (18_537_965, 17_186_507_467), (45_610_513, 17_186_556_403),
    (24_191_195, 17_186_560_967), (17_755_685, 17_186_717_279),
    (59_283_766, 17_186_834_149), (66_772_191, 17_187_027_031),
    (52_140_816, 17_187_061_747), (38_006_854, 17_187_078_551),
    (22_243_843, 17_187_164_689), (5_739_668, 17_187_167_017),
    (49_150_239, 17_187_366_437), (57_294_160, 17_187_445_183),
    (31_097_101, 17_187_938_983), (10_249_495, 17_187_945_371),
    (63_335_136, 17_187_946_319), (9_527_168, 17_188_030_231),
    (4_612_389, 17_188_038_313), (21_267_710, 17_188_039_651),
    (58_177_696, 17_188_044_227), (54_578_695, 17_188_198_421),
    (3_628_513, 17_188_232_573), (16_455_214, 17_188_270_361),
]


def norm_divisors(scale, base):
    """One representative per simultaneous sign, including content > 1."""
    n = 1+scale*base*base
    twist = scale*base
    for a, t, b in reduced_forms(scale):
        for y in range(isqrt(a*n//scale)+1):
            square = a*n-scale*y*y
            root = isqrt(square)
            if root*root != square:
                continue
            for value in ((root, -root) if y and root else (root,)):
                x, remainder = divmod(value-t*y, a)
                if not remainder:
                    yield gcd(n, value-twist*y, t*x+b*y+twist*x)


def power_residues(n, divisors):
    """Strip prime powers only at the smallest as yet unprocessed divisors."""
    remaining = n
    exponents = []
    for p in sorted(divisors):
        if p == 1 or remaining % p:
            continue
        multiplicity = 0
        while remaining % p == 0:
            remaining //= p
            multiplicity += 1
        exponents.append(multiplicity)
        if remaining == 1:
            break
    assert remaining == 1
    return tuple(prod(1+j*e for e in exponents) % modulus
                 for j, modulus in enumerate(MODULI, 1))


def compact_point(scale, exponent, divisor):
    """Return the reduced form and numerators of x,y as linear functions of B=2^e."""
    d = divisor
    square = d*d
    residue = pow(2, exponent, square)
    assert (1+scale*residue**2) % d == 0
    slope = 2*scale*residue*pow(1-scale*residue**2, -1, square) % square
    assert (slope*slope+scale) % square == 0
    a, t, b = square, -slope, (slope*slope+scale)//square
    left, right = (square, 0), (-slope, 1)
    while True:
        shift = (2*t+a-1)//(2*a)
        right = (right[0]-shift*left[0], right[1]-shift*left[1])
        b, t = b-2*shift*t+shift*shift*a, t-shift*a
        if a < b or (a == b and t >= 0):
            break
        a, t, b = b, -t, a
        left, right = right, (-left[0], -left[1])
    assert a*b-t*t == scale and -a < 2*t <= a <= b
    x = (right[1], -right[0])
    y = (-left[1], left[0])
    return (a, t, b), x, y


def verify_compact(scale, exponent, d, point):
    """Check all polynomial coefficients and both eigenline gcd conditions."""
    (a, t, b), (x0, x1), (y0, y1) = point
    square = d*d
    assert a*x0*x0+2*t*x0*y0+b*y0*y0 == square
    assert a*x0*x1+t*(x0*y1+x1*y0)+b*y0*y1 == 0
    assert a*x1*x1+2*t*x1*y1+b*y1*y1 == scale*square
    assert x0*y1-y0*x1 == square
    base = pow(2, exponent, square)
    x = x0+base*x1
    y = y0+base*y1
    assert x % d == y % d == 0
    assert (a*x+(t-scale*base)*y) % square == 0
    assert ((t+scale*base)*x+b*y) % square == 0
    # Opposite eigenline coordinates are constants times n/d, with coprime constants.
    assert gcd(y1, x1) == 1
    assert (a*x0+t*y0, a*x1+t*y1, x0*t+b*y0, x1*t+b*y1) == (
        y1, -scale*y0, -x1, scale*x0)


def compare():
    cases = repeated = total = shared = 0
    for scale in range(4, 150):
        for base in range(1, 30):
            n = 1+scale*base*base
            if n % 2 == 0:
                continue
            expected = set()
            for candidate in range(1, isqrt(n)+1):
                if n % candidate == 0:
                    expected.update((candidate, n//candidate))
            found = list(norm_divisors(scale, base))
            assert len(set(found)) == len(found) and set(found) == expected
            factors = fmpz(n).factor()
            powers = tuple(prod(1+j*e for _, e in factors) % modulus
                           for j, modulus in enumerate(MODULI, 1))
            assert power_residues(n, found) == powers
            assert (powers == (2, 3, 4, 5)) == bool(fmpz(n).is_prime())
            if base & (base-1) == 0:
                exponent = base.bit_length()-1
                for d in found:
                    point = compact_point(scale, exponent, d)
                    verify_compact(scale, exponent, d, point)
                    (a, t, b), (x0, x1), (y0, y1) = point
                    x, y = (x0+x1*base)//d, (y0+y1*base)//d
                    assert gcd(n, a*x+(t-scale*base)*y, (t+scale*base)*x+b*y) == d
                    shared += 1
            cases += 1
            total += len(found)
            repeated += any(e > 1 for _, e in factors)
    print("cases, repeated factors, canonical points, compact replays",
          cases, repeated, total, shared)


def compare_times():
    values = [(1+(k << m), 2*k, 1 << ((m-1)//2)) for m in (3, 5, 7)
              for k in range(2, min(1 << m, (600 >> m)+1), 3)]
    methods = (
        ("four indices", 1, lambda n, scale, base:
            tuple(binary_sum(n**j, scale)//2 % mod for j, mod in enumerate(MODULI, 1))),
        ("one index", 200, lambda n, scale, base:
            power_residues(n, norm_divisors(scale, base))),
        ("Proth", 4000, lambda n, scale, base: pow(3, (n-1)//2, n) == n-1),
    )
    answers = []
    for name, count, method in methods:
        times = []
        for _ in range(3):
            start = process_time()
            for _ in range(count):
                result = [method(*entry) for entry in values]
            times.append((process_time()-start)/count)
        answers.append(result)
        print(name, "median CPU us", round(1e6*median(times), 3))
    assert answers[0] == answers[1]
    assert [item == (2, 3, 4, 5) for item in answers[1]] == answers[2]
    print("parameter cases, distinct n, primes by case",
          len(values), len({n for n, _, _ in values}), sum(answers[2]))


def batch_residues(m, count):
    """Transpose prime divisors over all labels, without constructing the large n."""
    max_k = 3*count-1
    bits = m+max_k.bit_length()
    # The upper power of 2 avoids constructing each n or computing a real logarithm.
    cap = 1 << ((bits+1)//2)
    weights = [0]*count
    rows = [[1]*count for _ in MODULI]
    for p in small_primes(cap):
        if p <= 3:
            continue
        first = -(2+pow(2, -m, p))*pow(3, -1, p) % p
        if first >= count:
            continue
        for label in range(first, count, p):
            k = 2+3*label
            e = 1
            power = p*p
            while power.bit_length() <= bits and (1+k*pow(2, m, power)) % power == 0:
                e += 1
                power *= p
            weights[label] += e*(p.bit_length()-1)
            for j, (row, modulus) in enumerate(zip(rows, MODULI), 1):
                row[label] = (row[label]*(1+j*e)) % modulus
    for label, weight in enumerate(weights):
        if 2*weight < m+(2+3*label).bit_length():
            for j, (row, modulus) in enumerate(zip(rows, MODULI), 1):
                row[label] = row[label]*(j+1) % modulus
    return list(zip(*rows))


def check_batch():
    count = 4096
    for m in (15, 19, 23, 27, 31):
        start = process_time()
        answers = batch_residues(m, count)
        middle = process_time()
        proofs = []
        for label in range(count):
            n = 1+((2+3*label) << m)
            proofs.append(pow(3, (n-1)//2, n) == n-1)
        end = process_time()
        assert proofs == [row == (2, 3, 4, 5) for row in answers]
        for label, row in enumerate(answers):
            n = 1+((2+3*label) << m)
            factors = fmpz(n).factor()
            assert row == tuple(prod(1+j*e for _, e in factors) % modulus
                                for j, modulus in enumerate(MODULI, 1))
        print("m, labels, primes, batch/Proth CPU ms", m, count, sum(proofs),
              round(1e3*(middle-start), 3), round(1e3*(end-middle), 3))


def trial_rows():
    """Each prime chooses a unique possible M across the entire label interval."""
    flags = bytearray([1])*(STOP-START)
    for p in small_primes(isqrt(STOP)):
        start = (-START-1) % p
        flags[start::p] = bytes((len(flags)+p-1-start)//p)
    rows = []
    for index, flag in enumerate(flags, 1):
        if not flag:
            continue
        p = START+index
        scale = p-int(pow(fmpz((p+1)//2), EXPONENT-1, p))
        if scale < 6*COUNT and scale % 6 == 4:
            rows.append((scale//6, p))
    independent = []
    count = 0
    for p in range(START+2, STOP+1, 2):
        if not fmpz(p).is_prime():
            continue
        assert flags[p-START-1]
        count += 1
        k = p-pow(2, p-1-EXPONENT, p)
        if k < 3*COUNT and k % 3 == 2:
            independent.append((k//3, p))
    assert sum(flags) == count and independent == rows
    print("primes, raw matches", count, len(rows))
    return rows


@ctx.workprec(160)
def polynomial_bound():
    """Verify the mixed real and local polynomial bound, including all sieve primes."""
    assert 6*COUNT < 2**29 and isqrt(4*(6*COUNT-2)//3) < 2**15
    assert sum(gcd(j, 30) == 1 for j in range(1, 31)) == 8
    assert arb(101)/99 < arb("1.021") and arb(1).exp() < 4
    root = (arb(STOP).log()/3).exp()
    local = 300+arb("1.021")*8/30*3/2*root**2+9*root
    log_bound = (3+arb(29)/2+arb(15)/4-arb(EXPONENT)/4)*2/3+local/arb(2).log()
    assert log_bound < -51_000_000
    print("log2 local-cover fraction upper", log_bound.str(12))
    # Check the exact metric identity and preservation of the original lattice.
    cases = 0
    for scale in (4, 10, 58, 82):
        base = 32
        n = 1+scale*base*base
        for d in range(1, isqrt(n)+1):
            if n % d:
                continue
            (a, t, _), x, y = compact_point(scale, 5, d)
            x0 = (x[0]+base*x[1])//d
            y0 = (y[0]+base*y[1])//d
            X = a*x0+t*y0
            for h in range(-10, 11):
                den = 1+scale*h*h
                u = (1-scale*h*h)*X-2*scale*h*y0
                v = (1-scale*h*h)*y0+2*h*X
                assert (u-t*v) % a == 0
                assert u*u+scale*v*v == a*n*den*den
                assert (u-X*den)**2+scale*(v-y0*den)**2 == 4*scale*h*h*a*n*den
                cases += 1
    print("local chart identities", cases)


def norm_mask(original=None):
    if original is None:
        original = word_mask()
    assert masked(original, HITS) == HITS
    result = clear(original, HITS)
    assert sha256(result).hexdigest() == MASK_SHA
    return result


def prize():
    original = word_mask()
    mask = norm_mask(original)
    assert int.from_bytes(mask, "little").bit_count() == ELIGIBLE == BEFORE-len(HITS)
    rows = trial_rows()
    assert not special_multipliers() & {t for t, _ in rows}
    assert masked(original, rows) == HITS
    sizes = []
    start = process_time()
    for label, d in HITS:
        scale = 4+6*label
        exponent = (EXPONENT-1)//2
        point = compact_point(scale, exponent, d)
        verify_compact(scale, exponent, d, point)
        sizes.append(max(abs(c).bit_length() for pair in point for c in pair))
    print("compact points, max output integer bits, CPU ms", len(sizes), max(sizes),
          round(1000*(process_time()-start), 3))
    print("first point", compact_point(4+6*HITS[0][0], exponent, HITS[0][1]))
    print("updated cutoff, eligible, hash", STOP, ELIGIBLE, MASK_SHA)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    compare()
    compare_times()
    check_batch()
    polynomial_bound()
    prize()
