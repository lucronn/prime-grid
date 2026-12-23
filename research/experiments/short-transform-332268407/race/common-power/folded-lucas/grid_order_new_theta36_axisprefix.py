"""One common binary prefix series, lazy screening and a single proof."""
from collections import Counter
from ctypes import CDLL, POINTER, c_uint32, c_uint64
from fractions import Fraction
from math import factorial, gcd, prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time_ns

from flint import arb, ctx, fmpz, nmod_poly

from grid_affine_depth import FACTORS, N, TWO, W, mertens
from grid_order_new_theta36_circle import independent
from grid_order_new_theta36_line import K_BITS, coefficients, raw_rates
from grid_order_new_theta36_screenyield import prove, wheel_ratio
from grid_strip_holdout import small_primes


GROUPS = 10
MAX_WIDTH = 19_350_000


def constraints():
    """The long-stride bounds of the two-line calculation apply to each group."""
    _, high, second, old_false, loss = raw_rates()
    assert K_BITS == 221_243_920
    assert MAX_WIDTH < 2**25 and (3*MAX_WIDTH+1)*(1+TWO**-K_BITS) < 2**27
    assert 2*TWO**(27+45-143)+2*TWO**(44+45-160) < TWO**-59
    assert 2*N*(1+TWO**-492)/(K_BITS-45) < arb("3.003")
    assert 2*TWO**(27-128)+2*TWO**(44+94-160) < TWO**-20
    low = high/(1+TWO**-58)*(1-TWO**-59)*N/(N+28)
    false = old_false*(1+TWO**-20)+TWO**-47+TWO**(166_096_419-K_BITS)
    # Small-prime survivor variance and inflation on the long stride interval.
    assert mertens(55)[1] < 80 and 2*arb(80).log() < 10
    assert arb(10)**256/factorial(256)+3*TWO**(56*256+15-K_BITS) < TWO**-820
    assert TWO**50*TWO**-820 < TWO**-700
    moment = prod(1+((arb(p)/(p-1))**100-1)/p for p in small_primes(10_000) if p > 19)
    tail = arb("0.01")
    moment *= (tail*tail.exp()).exp()
    moment += arb(80)**100*TWO**-K_BITS
    return low, high, second, false, loss, moment


def widths(rate, budget, groups=GROUPS, maximum=MAX_WIDTH):
    return [min(maximum, (1 << (budget-i))*rate.numerator//rate.denominator)
            for i in range(1, groups+1)]


def schedule(inputs, budget, cutoff, rate, minimum):
    low, high, second, false, loss, moment = inputs
    density = arb(W)/prod(p-1 for p in FACTORS)
    if cutoff == 1:
        survival = arb(1)
    elif cutoff == 150_000_000:
        survival = density/wheel_ratio()[0]
    elif cutoff == 2**55:
        survival = density/mertens(55)[0]
    else:
        survival = prod(1-arb(1)/p for p in small_primes(cutoff) if p > 19)
    assert survival*rate.numerator <= rate.denominator
    lengths = widths(rate, budget)
    # Work from the smallest group up. This is a lower bound for independent
    # starts given B. The estimate for pairs on each line averages over B.
    reach = arb(1)
    detect = arb(0)
    trim = arb(0)
    for i in range(len(lengths), 0, -1):
        capacity = 1 << (budget-i)
        length = lengths[i-1]
        mean = high*length
        pair = second*length**2
        assert 0 < length <= MAX_WIDTH and 0 < mean < 1
        detect += (low*length-pair)*reach
        reach *= 1-mean
        if cutoff == 1:
            assert length <= capacity
            continue
        ratio = survival*length/capacity
        assert ratio <= 1
        common = moment*ratio**100*(arb(100)/101)**100/101
        if common > arb("0.010641"):
            common = arb("0.010641")
        trim += mean*common+((mean+pair)*(ratio/capacity+TWO**-700)).sqrt()
    result = detect-false*sum(lengths)-trim-loss
    print("Bits, cutoff, widths, detection, extra, thinning, lower",
          budget, cutoff, lengths,
          *(a.str(13) for a in (detect, false*sum(lengths), trim, result)))
    assert result > arb(minimum)


def compile_reader(folder):
    source = Path(__file__).with_suffix(".cpp")
    path = Path(folder)/"binary.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-Werror", "-shared", "-fPIC", str(source), "-o", str(path)], check=True)
    library = CDLL(str(path))
    library.binary_prefix.argtypes = (c_uint64, c_uint64)
    library.binary_prefix.restype = c_uint64
    library.check.argtypes = (c_uint64, c_uint64, c_uint32, POINTER(c_uint32))
    library.check.restype = c_uint64
    return library


def search(starts, lengths, budget, prefix, survivors, rng, counts):
    """Only the first odd group needs ranks. Each internal cut reads one bit."""
    for i, (start, length) in enumerate(zip(starts, lengths, strict=True), 1):
        if not prefix(start, length):
            continue
        ranks = survivors(start, length)
        capacity = 1 << (budget-i)
        if len(ranks) > capacity:
            ranks = sorted(rng.sample(ranks, capacity))
            counts["thinned groups"] += 1
        if not len(ranks):
            counts["empty ranks"] += 1
            return None
        left, right = 0, len(ranks)
        while right-left > 1:
            middle = (left+right)//2
            if prefix(start, int(ranks[middle])):
                right = middle
            else:
                left = middle
        counts["proposals"] += 1
        return start, int(ranks[left])
    counts["all even"] += 1
    return None


def tiny(kernel):
    """Compare a direct sieve, polynomial division and the norm sweep at every cut."""
    limit = 1 << 17
    binary, marked = coefficients(limit)
    rng = Random(245_767)
    q = 257
    counts = Counter()
    for b in range(6, 9):
        d = q*b
        denom = nmod_poly([1]+[0]*(d-1)+[1], 2)
        series = binary.mul_low(denom.inverse_series_trunc(limit), limit)
        for draw in range(256):
            budget = 5
            lengths = (27, 14, 7, 4) if draw % 2 else (16, 8, 4, 2)
            wheel = 5*7*11*13*17*19 if draw % 2 else 1
            starts = [(q-1)//2 + q*rng.randrange(3, 6) for _ in lengths]
            before = counts["bits"]
            def prefix(start, size):
                top = start + (size-1)*d
                assert start < d and top < limit
                bit = int(series[top])
                assert bit == sum(marked[start:top+1:d]) % 2
                assert bit == kernel.binary_prefix(top, d)
                counts["bits"] += 1
                return bit
            def survivors(start, size):
                return [i for i in range(size) if gcd(24*(start+i*d)+13, wheel) == 1]
            chosen = search(starts, lengths, budget, prefix, survivors, rng, counts)
            assert counts["bits"]-before <= budget
            if chosen is None:
                continue
            start, index = chosen
            n = 24*(start+index*d)+13
            base = rng.randrange(1, n)
            certified = prove(n, [q], 0, base)
            assert certified == (bool(fmpz(n).is_prime()) and pow(base, (n-1)//q, n) != 1)
            counts["certified"] += certified
    assert counts["thinned groups"] and counts["certified"]
    print("Reduced draw checks", dict(counts))


def benchmark(kernel):
    """Shared 45-million fixture and a complete unscreened descent on reduced labels."""
    q, d = 131_071, 7*131_071
    starts = [(q-1)//2+j*q for j in (3, 4, 5)]
    for start in starts[:2]:
        width = 22_500_000
        _, (primes, marks) = independent(kernel, start, d, width)
        top = start+(width-1)*d
        bit = kernel.binary_prefix(top, d)
        assert bit == marks % 2
        print("Large control start, primes, marks, parity", start, primes, marks, bit)
    rng = Random(1789)
    def readers(order, lengths, budget):
        log = []
        def read(start, size):
            bit = kernel.binary_prefix(start+(size-1)*d, d)
            assert bit in (0, 1)
            log.append((start, size, bit))
            return bit
        selected = search(order, lengths, budget, read, lambda start, size: range(size), rng, Counter())
        assert len(log) <= budget
        return selected, log
    width = 22_500_000
    prefix = starts[0]
    lengths = (width, 1 << 24, 1 << 23)
    timings = []
    for _ in range(5):
        before = process_time_ns()
        selected, log = readers(starts, lengths, 26)
        start, index = selected
        n = 24*(start+index*d)+13
        ok = prove(n, [q], 0, 2)
        timings.append(process_time_ns()-before)
        assert ok == (bool(fmpz(n).is_prime()) and pow(2, (n-1)//q, n) != 1)
    assert ok and n == 226_582_736_017_597 and len(log) == 26
    # Reconstruct every prefix by independent counts on disjoint intervals.
    before_size = total = 0
    for start, size, bit in sorted(log):
        assert start == prefix and size > before_size
        _, (_, marks) = independent(kernel, start+before_size*d, d, size-before_size)
        total += marks
        assert bit == total % 2
        before_size = size
    assert total == 2_609_775
    print("Reduced width, reads, n, proof, median CPU ms",
          width, len(log), n, ok, median(timings)/1e6)
    direct = []
    for _ in range(21):
        before = process_time_ns()
        for j in range(width):
            test = 24*(prefix+j*d)+13
            if prove(test, [q], 0, 2):
                break
        direct.append(process_time_ns()-before)
    assert fmpz(test).is_prime()
    print("Direct proof checks, prime, median CPU ms", j+1, test, median(direct)/1e6)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    inputs = constraints()
    schedule(inputs, 26, 1, Fraction(1), "0.54")
    schedule(inputs, 25, 127, Fraction(15019, 10000), "0.509")
    schedule(inputs, 24, 16384, Fraction(29586, 10000), "0.507")
    schedule(inputs, 23, 150_000_000, Fraction(57345, 10000), "0.502")
    schedule(inputs, 22, 2**55, Fraction(116, 10), "0.501")
    with TemporaryDirectory() as folder:
        lib = compile_reader(folder)
        tiny(lib)
        benchmark(lib)
