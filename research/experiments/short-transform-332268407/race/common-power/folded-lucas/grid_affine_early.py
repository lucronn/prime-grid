"""Adaptive congruence screens, conditioned start windows and pruned power timings."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import next_prime, powmod

from grid_affine_depth import BITS, LEAVES, N, TWO, T4_YEAR_BYTES, W
from grid_affine_projection import LIMIT
from grid_affine_support import LINES, WIDTH
from grid_strip_holdout import small_primes


def smooth_bound(depth, visible, tilt):
    """Charge a smooth label once, regardless of how many tests target it."""
    height = 215_000_000-2*visible
    y = depth+2048
    assert y % 2 == 0 and 2*y < height
    t = arb(tilt)
    delta = t/(y*TWO.log())
    assert 0 < delta < arb(1)/4 and 0 < t < 5
    # Bound log E via the integral of (exp(u)-1)/u from 0 to t.
    term = arb(1)
    integral = arb(0)
    for j in range(1, 81):
        term *= t/j
        integral += term/j
    integral += term/80  # successive series ratios are below 5/81
    upper = integral+5*delta*t.exp()+15*delta
    cap = height-64
    h = arb(cap)/y
    r = arb(N-cap)/y
    c = 1-(-t).exp()
    correction = term = arb(1)
    for j in range(1, cap//y+1):
        term *= c*(r+j)/j
        correction += term
    mass = (1+TWO**-64)*(upper-t*(h-1)).exp()/correction
    return LINES*WIDTH*(mass+4*TWO**(-y//2)), correction


def bounds():
    assert LINES*WIDTH == 1 << 26 and WIDTH == LIMIT == 1 << 22
    assert 128*W < 1 << 31 and N-BITS*LEAVES-31 == 221_243_915
    period = fmpz.primorial_ui(LIMIT)//W
    assert period.bit_length() == 6_048_083
    assert 4+24+period.bit_length()+215_000_000-221_243_915 < -195_800
    assert LEAVES*TWO**(1-BITS) < TWO**-493
    ratio = prod(arb(p)/(p-1) for p in small_primes(LIMIT))*(1+TWO**-492)
    print("Progression modulus / totient upper", ratio.str(16))
    # Tests on formal numerators of size < 2^(2^(depth+62)).
    tests = TWO**80
    big_prime = tests*TWO**(62+1-2048)
    assert big_prime < TWO**-1900
    print("Depth, revealed bits per edge, correction, exceptional log2, prime upper per try,",
          "14 tries, one-year tries / upper, tries required, minimum write years")
    for depth, visible, tilt in (
            (14_000_000, 14_000_000, "3.9"), (16_000_000, 16_000_000, "3.7"),
            (18_000_000, 18_000_000, "3.5"), (20_000_000, 20_000_000, "3.3"),
            (20_000_000, 0, "3.6"), (25_000_000, 0, "3.3")):
        h = 215_000_000-2*visible
        smooth, correction = smooth_bound(depth, visible, tilt)
        identity = tests*TWO**(depth+1-h)
        assert identity < TWO**-100_000
        error = smooth+big_prime+identity+TWO**-195_800
        single = 2*ratio/(h*TWO.log())
        count = 8*T4_YEAR_BYTES//(N*depth)
        minimum = int(((arb(1)/2-error)/single).ceil().unique_fmpz())
        years = arb(minimum*N*depth)/(8*T4_YEAR_BYTES)
        assert (minimum-1)*single+error < arb(1)/2
        if depth == visible == 16_000_000:
            assert 14*single+error < arb('0.000006') and minimum == 1_167_543
        if depth == visible == 18_000_000:
            assert count*single+error < arb('0.005917') and years > arb('84.58')
        print(depth, visible, correction.str(8), (error.log()/TWO.log()).str(9),
              single.str(10), (14*single+error).str(10), count,
              (count*single+error).str(10), minimum, years.str(8))


def recurrence_check():
    """Exact controls of the smooth bound with item sizes scaled in fifths."""
    checked = 0
    c = Fraction(31, 32)
    for count in range(1, 6):
        for sizes in combinations_with_replacement(range(1, 6), count):
            weights = [1]
            for size in sizes:
                costs = [0]*size + [w*((1 << size)-1) for w in weights]
                weights.extend([0]*size)
                weights = [a+b for a, b in zip(weights, costs, strict=True)]
            assert sum(weights) == 1 << sum(sizes)
            total = 0
            for cap, weight in enumerate(weights):
                total += weight
                r = Fraction(sum(sizes)-cap, 5)
                correction = term = Fraction(1)
                for j in range(1, cap//5+1):
                    term *= c*(r+j)/j
                    correction += term
                assert 32*total >= (1 << cap)*correction
                checked += 1
    print("Exact divisor lower bounds", checked)
    assert checked == 3401


def path_check():
    """Classify exceptional zeros and test a product containing overlapping labels."""
    step = 3*256*13
    offset = 1+256*13*pow(256*13, -1, 3)
    start = 32
    first = offset+step*start
    # With stride first the first two labels have a common divisor.
    second = first+step*first
    assert gcd(first, second) == first
    assert second % first == 0 and second % (first*second) != 0
    # A numerator with both formal factors must vanish even on the product.
    delta = first*step
    for a in range(start, start+8192):
        n = offset+step*a
        expanded = (step*step*a+step*(2*offset+delta))*a+offset*(offset+delta)
        assert expanded % (n*(n+delta)) == 0

    # Force both types of exceptional equality and check all congruences.
    hits = smooth = 0
    for anchor in (start, 769):
        constant = pow(anchor, 8, offset+step*anchor)
        specialized = offset**8 - constant*step**8
        assert specialized != 0
        for a in range(start, start+8192):
            n = offset+step*a
            actual = pow(a, 8, n) == constant % n
            assert actual == (specialized % n == 0)
            if not actual:
                continue
            hits += 1
            rest = n
            for p in small_primes(64):
                while rest % p == 0:
                    rest //= p
            if rest == 1:
                smooth += 1
            else:
                assert rest > 64 and specialized % rest == 0
    assert 0 < smooth < hits
    print("Specialization controls, exceptional equalities, smooth", 16384, hits, smooth)


def individual(batch):
    return [powmod(3, (n-1)//2, n) for i, n in batch]


def shared(batch, first, step):
    """Two large powers on survivors, followed by short powers at their indices."""
    modulus = prod(n for i, n in batch)
    u = powmod(3, (first-1)//2, modulus)
    v = powmod(3, step//2, modulus)
    return [u % n * powmod(v % n, i, n) % n for i, n in batch]


def timings():
    rng = Random(2310)
    wheel = prod(small_primes(251))
    for bits in (64, 128, 256, 512):
        q = next_prime(1 << (bits//3+2))
        scale = 3*256*q
        start = 1+256*q*powmod(256*q, -1, 3)
        k = int(((1 << bits)+scale-1)//scale)
        lines = []
        for _ in range(8):
            first = start+scale*rng.randrange(k, 2*k)
            step = scale*rng.randint(1, k//(256*8))
            assert (1 << bits) < first < first+step*255 < (3 << bits) < q**3
            batch = [(i, first+step*i) for i in range(256) if gcd(first+step*i, wheel) == 1]
            lines.append((batch, first, step))
        count = sum(len(batch) for batch, first, step in lines)
        prime_count = 0
        baseline = []
        for batch, first, step in lines:
            results = individual(batch)
            baseline.extend(results)
            for (i, n), value in zip(batch, results, strict=True):
                prime = bool(fmpz(int(n)).is_prime())
                assert not prime or value == n-1
                prime_count += prime

        def measure(size):
            answers = []
            start_time = process_time()
            for batch, first, step in lines:
                if size == 1:
                    answers.extend(individual(batch))
                else:
                    for pos in range(0, len(batch), size):
                        answers.extend(shared(batch[pos:pos+size], first, step))
            return process_time()-start_time, answers

        times = {size: [] for size in (1, 4, 16)}
        for _ in range(5):
            order = list(times)
            rng.shuffle(order)
            for size in order:
                elapsed, answers = measure(size)
                assert answers == baseline
                times[size].append(elapsed)
        print("Bits, survivors, primes, median ms for individual, groups of 4, groups of 16",
              bits, count, prime_count, *(round(1000*median(t), 4) for t in times.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    bounds()
    recurrence_check()
    path_check()
    timings()
    print("CPU seconds", round(process_time()-started, 3))
