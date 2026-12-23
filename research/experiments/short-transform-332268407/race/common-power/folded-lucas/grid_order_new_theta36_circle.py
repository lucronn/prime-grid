"""Two random starts, one stride, one norm-one weighted E^13 coefficient."""
from collections import Counter
from ctypes import CDLL, POINTER, c_uint32, c_uint64
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx
import numpy as np

from grid_circle_certified import verify
from grid_circle_tracks import unpack
from grid_order_new_theta36_line import BITS, K_BITS, LEAVES, N, W, coefficients, raw_rates
from grid_radial_theta_batch import timed
from grid_strip_holdout import small_primes


LENGTH = 22_500_000
BASE = 1 << 26
ORDER = BASE+1
MODULUS = 0x1421C215087085
POLYNOMIAL = fmpz_mod_poly_ctx(2)([(MODULUS >> i) & 1 for i in range(53)])
FIELD = fq_default_ctx(modulus=POLYNOMIAL, var="u")
RING = fq_default_poly_ctx(FIELD)
U = FIELD.gen()


def probability():
    _, high, second, old_false, loss = raw_rates()
    two = arb(2)
    assert LENGTH <= 2**25 and 2*LENGTH < ORDER
    assert 3*(BITS-1)*LEAVES > N+44 and K_BITS == 221_243_920
    assert (3*LENGTH+1)*(1+two**(-K_BITS)) < two**27
    assert (N+27)*two.log() < 100_000_009*arb(10).log()
    # A balanced B bin has at least K/2^45 entries. Enlarge its A+iB interval.
    assert LENGTH < 2**(44-18)
    assert 2*two**(27+45-143)+2*two**(44+45-160) < two**-59
    assert 2*N*(1+two**-492)/(K_BITS-45) < arb("3.003")
    # The fixed wheel estimate also holds after division by m^2 up to 2^94.
    assert 2*two**(27-128)+2*two**(44+94-160) < two**-20
    false = old_false*(1+two**-20)+two**-47+two**(166096419-K_BITS)
    density = high/(1+two**-58)
    m = LENGTH*density*(1-two**-59)*N/(N+28)
    v = LENGTH**2*second/2
    assert m <= LENGTH*high < 1 and 0 < v < arb(1)/2
    assert arb(2).sqrt()*(m-v) > m
    clean = 2*m-m*m-2*v+2*v*v
    result = clean-2*LENGTH*false-loss
    assert result > arb("0.52810")
    print("Mean lower, mean excess upper, one or two primes lower, net lower",
          *(x.str(14) for x in (m, v, clean, result)))
    assert result-2*arb("0.014") > arb(1)/2
    print("Admissible average error per prefix for 50 percent",
          ((result-arb(1)/2)/2).str(12))
    assert N == 332_192_810 and 4*W % 24 == 0
    assert (LENGTH-1)*2 > 24*2**20
    print("Lower step exponent, bucket exponent, top degree exponent", N-4, N//2-3, N+20)


def partner_bound():
    """Second moment for x having an odd partner modulo the entire label gap."""
    two = arb(2)
    cutoff = 1 << 20
    bits = sum(p.bit_length() for p in small_primes(cutoff) if p > 19)
    assert bits == 1_547_581
    max_period_bits = (4*W).bit_length()+BITS*LEAVES+bits+128
    per_class = N//2-max_period_bits-1
    classes = (BITS-3)*LEAVES
    assert per_class == 53_599_805 and classes == 110_298_773
    assert N-(BITS-1)*LEAVES-25+3 < 221_460_645
    large_primes = 221_460_645//20
    assert 2*arb(large_primes)/cutoff < 32*two.log()
    coordinate_bits = classes+per_class-large_primes-32-32
    assert coordinate_bits == 152_825_482
    remainder = arb(3)**large_primes/two**per_class
    assert remainder < two**-36_000_000
    # The tail over odd p is below the telescoping sum of 1/((p-1)(p+1)).
    sigma = 1/two**21+(1+221_460_645*two.log())/two**K_BITS
    assert 2**63*3**40 < 2**128
    rare_powers = two**-64+arb(3)**-41+2*two**(-K_BITS)
    failure = rare_powers+6*(two**-31+4*sigma+remainder)
    assert failure < arb("0.00001145")
    assert 2*LENGTH < 2**26
    assert 26+262_144+(N+27)/16 < 21_025_000
    assert coordinate_bits-21_025_000 > 131_800_000
    print("Log2 coordinates passing the congruence, two-line exception upper",
          coordinate_bits, failure.str(13))
    # Check the sharp two-residue calculation independently on small fields.
    for p in small_primes(127):
        if p <= 3:
            continue
        allowed = {i*i % p for i in range(1, p)}
        for delta in range(p):
            count = sum((x+delta) % p in allowed for x in allowed)
            assert 4*count <= (p-1)*(2 if delta == 0 else 1)


def partner_control():
    """Check compatibility modulo the full gap and exact partners in the norm range."""
    q, x, width = 65_537, 1 << 40, 16
    k = (x+24*q-1)//(24*q)
    b = 1_398_083
    gap = 24*q*b
    assert k == 699_041 and 2*k < b < 3*k and fmpz(b).is_prime()
    coords = np.arange(1, isqrt(x), 2, dtype=np.int64)
    squares = coords[coords % 3 != 0]**2
    allowed = []
    for p in (q, b):
        flags = np.zeros(p, dtype=bool)
        flags[12*np.arange(p, dtype=np.int64)**2 % p] = True
        allowed.append(flags)
    for a, expected in ((k, (87_455, 2)), (k+1, (87_168, 1))):
        first = 1+12*q+24*q*a
        last = first+gap*(width-1)
        assert first > x and first < gap and last < q**3
        residues = first-squares
        compatible = allowed[0][residues % q] & allowed[1][residues % b]
        # Since 0 < first-x^2 < gap, a matching y in this range has an index >= 0.
        ys = np.arange(1, isqrt(last//12)+1, 2, dtype=np.int64)
        hits = np.isin(residues, 12*ys**2 % gap, kind="sort")
        assert not np.any(hits & ~compatible)
        exact = np.zeros(len(squares), dtype=bool)
        for i in range(width):
            values = first+i*gap-squares
            roots = np.sqrt(values//12).astype(np.int64)
            exact |= (12*roots**2 == values) & (roots % 2 == 1)
        assert np.array_equal(exact, hits)
        assert (int(compatible.sum()), int(hits.sum())) == expected
        primes = [i for i in range(width) if fmpz(first+i*gap).is_prime()]
        print("Start, x count, modular, exact, prime indices", a, len(squares),
              int(compatible.sum()), int(hits.sum()), primes)


def field_checks():
    primes = (5, 53, 157, 1613)
    assert POLYNOMIAL.is_irreducible() and U**ORDER == 1
    assert all(fmpz(p).is_prime() and U**(ORDER//p) != 1 for p in primes)
    assert prod(primes) == ORDER and ORDER % 3 == 2
    assert U**BASE == U.inverse()
    # Equality of two pair sums determines the product, even at other sizes.
    for m in (2, 4, 6, 8):
        field = fq_default_ctx(2, 2*m, "x")
        z = field.gen()**(2**m-1)
        tags = [z**i for i in range(2**m+1)]
        singles = {unpack(a) for a in tags}
        assert len(singles) == len(tags)
        sums = set()
        for a, b in combinations(tags, 2):
            value = a+b
            assert a*b*value**(2**m) == value
            word = unpack(value)
            assert word and word not in singles and word not in sums
            sums.add(word)
        print("Exhaustive circle size and unordered pairs", len(tags), len(sums))


def compile_reader(folder):
    source = Path(__file__).with_suffix(".cpp")
    library = Path(folder)/"circle.so"
    run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
         "-Werror", "-shared", "-fPIC", str(source), "-o", str(library)], check=True)
    kernel = CDLL(str(library))
    kernel.prefix.argtypes = (c_uint64, c_uint64)
    kernel.prefix.restype = c_uint64
    kernel.check.argtypes = (c_uint64, c_uint64, c_uint32, POINTER(c_uint32))
    kernel.check.restype = c_uint64
    kernel.addresses.argtypes = (c_uint64, c_uint64, c_uint32, POINTER(c_uint32))
    kernel.addresses.restype = None
    return kernel


def element(bits):
    return FIELD([(bits >> i) & 1 for i in range(52)])


def read(kernel, first, step, width):
    """The first degree is below the stride, so one prefix gives the entire line."""
    last = first + (width-1)*step
    assert 0 < width <= LENGTH and 0 <= first < step <= 2**21 and last < 2**54
    return element(kernel.prefix(last, step))


def independent(kernel, first, step, width):
    counts = (c_uint32*2)()
    last = first+(width-1)*step
    assert 0 < width <= LENGTH and 0 < step <= 2**21 and 0 <= first <= last < 2**54
    bits = kernel.check(24*first+13, 24*step, width, counts)
    return element(bits), tuple(counts)


def decode(kernel, value, size):
    if value == 0:
        return []
    conjugate = value**BASE
    if value*conjugate == 1:
        tags = [value]
    else:
        quadratic = RING([value/conjugate, value, FIELD.one()])
        tags = [t for t, _ in quadratic.roots()]
        if len(tags) != 2 or any(t**ORDER != 1 for t in tags):
            return []
    labels = (c_uint32*2)()
    kernel.addresses(unpack(tags[0]), unpack(tags[-1]), size, labels)
    result = sorted(labels[:len(tags)])
    if result[-1] >= size or sum((U**i for i in result), FIELD.zero()) != value:
        return []
    return result


def small(kernel):
    binary, marked = coefficients(1 << 15)
    q = 127
    k = ((1 << 15)+24*q-1)//(24*q)
    rng = Random(2310)
    counts = Counter()
    for trial in range(512):
        width = 2+trial % 5
        stride = q*rng.randrange(2*k, 3*k)
        starts = [(q-1)//2+q*rng.randrange(k, 2*k) for _ in range(2)]
        labels, positions = [], []
        score = FIELD.zero()
        for number, start in enumerate(starts):
            indices = range(start, start+width*stride, stride)
            assert indices[-1] < len(marked) and 24*indices[-1]+13 < q**3
            actual = read(kernel, start, stride, width)
            control, (primes, total) = independent(kernel, start, stride, width)
            direct = sum((U**i for i, j in enumerate(indices) if int(binary[j])), FIELD.zero())
            assert actual == control == direct
            assert total == sum(marked[j] for j in indices)
            assert primes == sum(bool(fmpz(24*j+13).is_prime()) for j in indices)
            score += actual*U**(number*width)
            for j in indices:
                if marked[j]:
                    positions.append(len(labels))
                labels.append(24*j+13)
        answers = decode(kernel, score, len(labels))
        counts[min(3, len(positions))] += 1
        if len(positions) <= 2:
            assert answers == positions
        elif answers:
            counts["alias"] += 1
        if answers:
            n = labels[answers[0]]
            proof = verify(n, (q,), 2)
            assert not proof or fmpz(n).is_prime()
            counts["certified"] += proof
            counts["composite"] += not fmpz(n).is_prime()
    assert counts["certified"] > 0 and counts["composite"] > 0
    print("Reduced groups by number of marks (3 includes higher counts)", dict(counts))


def benchmark(kernel):
    q = 131_071
    assert fmpz(q).is_prime()
    x = 1 << 23
    k = (x+24*q-1)//(24*q)
    stride = q*7
    starts = [(q-1)//2 + q*(k+j) for j in range(2)]
    assert k == 3 and 2*k <= 7 < 3*k
    assert x < 24*starts[0]+13 and 24*(starts[-1]+stride*(LENGTH-1))+13 < q**3
    assert 0 < starts[1]-starts[0] < stride
    for width in (8, 1 << 16, 1 << 20, LENGTH):
        def aggregate():
            return (read(kernel, starts[0], stride, width)
                    + U**width*read(kernel, starts[1], stride, width))

        def control():
            return [independent(kernel, start, stride, width) for start in starts]

        value, ms = timed(aggregate, repeats=3)
        answers, check_ms = timed(control, repeats=3)
        assert value == answers[0][0] + U**width*answers[1][0]
        counts = tuple(sum(result[1][i] for result in answers) for i in range(2))
        print("Labels, primes, marks, field word, prefix ms, independent sieve ms",
              2*width, *counts, hex(unpack(value)), ms, check_ms)
    assert counts == (4_802_078, 5_220_936) and unpack(value) == 0x1976583454A55

    def first_proof():
        for i in range(LENGTH):
            label = 24*(starts[0]+stride*i)+13
            if verify(label, (q,), 2):
                return i, label
        raise AssertionError("No small prime certificate")

    (position, prime), ms = timed(first_proof, repeats=7, passes=10)
    assert fmpz(prime).is_prime()
    print("Direct first base-two proof, index, label, ms", position, prime, ms)
    for pair in [(0,), (2*LENGTH-1,), (LENGTH-1, LENGTH), (2310, 2*LENGTH-1)]:
        value = sum((U**i for i in pair), FIELD.zero())
        result, ms = timed(lambda: decode(kernel, value, 2*LENGTH), repeats=1)
        assert result == list(pair)
        print("Synthetic positions, decode ms", result, ms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    probability()
    partner_bound()
    partner_control()
    field_checks()
    with TemporaryDirectory() as tmp:
        reader = compile_reader(tmp)
        small(reader)
        benchmark(reader)
    print("CPU seconds excluding compilation", round(process_time()-start, 3))
