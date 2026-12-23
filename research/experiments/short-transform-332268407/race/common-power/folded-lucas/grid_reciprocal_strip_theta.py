"""Check a common binary square product on every odd strip position."""
from bisect import bisect_right
from collections import defaultdict
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_reciprocal_binary import ORDER, advance, encode, multiply, power
from grid_reciprocal_flat import (
    BITS, HEIGHT, LEAVES, MIN_W, N, SMALL_Y, T, TRIALS, UPPER, moments,
)
from grid_reciprocal_strip_bounds import COUNT, M, ROWS, estimate, spectral_bound


def square_terms(height):
    for y in range(1, isqrt((height-1)//2)+1):
        v = 2*y*y
        if 2*v < height:
            yield 2*v
        yield v
        yield -v


def prefix_check():
    """Materialize the tagged product and count all three representations."""
    height = 8192
    labels = list(range(1, height, 2))
    base = len(labels)
    exponents = set()
    pairs = [[0]*height for _ in range(3)]
    for x in range(1, isqrt(2*height-1)+1, 2):
        for y in range(1, isqrt((height-1)//2)+1):
            for i, coefficient in enumerate((4, 2, -2)):
                shift = coefficient*y*y
                n = x*x+shift
                if n < height and (shift > 0 or x > 2*y):
                    pairs[i][n] += 1
                tag = bisect_right(labels, -shift)
                if tag < base and abs(shift) < height:
                    key = base*n + tag
                    if key in exponents:
                        exponents.remove(key)
                    else:
                        exponents.add(key)

    marks = set()
    for key in exponents:
        n, tag = divmod(key, base)
        if 1 <= n < height and tag < (n+1)//2:
            marks.symmetric_difference_update([n])
    characters = ((1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1))
    sums = [[0]*height for _ in range(3)]
    tau = [0]*height
    for d in labels:
        for n in range(d, height, 2*d):
            tau[n] += 1
            for i, chi in enumerate(characters):
                sums[i][n] += chi[(d % 8)//2]
    for n in labels:
        square = isqrt(n)**2 == n
        assert all(2*pairs[i][n]+square == sums[i][n] for i in range(3))
        assert (n in marks) == (tau[n]//2 % 2)
    squares = sum(isqrt(n)**2 == n for n in labels)
    assert (squares, len(marks)) == (45, 1418)
    print("Odd labels, squares, marks", len(labels), squares, len(marks))


def packed_strip(starts, stride, width, q):
    """Project the common product onto all target positions by square residues."""
    height = stride*(width+1)
    labels = sorted(a+stride*d for a in starts for d in range(1, width+1))
    base = 1 << (len(labels)-1).bit_length()
    buckets = defaultdict(list)
    for x in range(1, isqrt(2*height-1)+1, 2):
        buckets[x*x % q].append(x*x)
    addresses = defaultdict(list)
    for k, j in enumerate(sorted(range(len(starts)), key=starts.__getitem__), 1):
        assert starts[j] % q == 1
        addresses[starts[j]].append((k, j))
    marks = set()
    accepted = rejected = 0
    for shift in square_terms(height):
        tag = bisect_right(labels, -shift)
        if tag == len(labels):
            continue
        for square in buckets.get((1-shift) % q, ()):
            d, start = divmod(square+shift, stride)
            if not 1 <= d <= width:
                continue
            for k, j in addresses.get(start, ()):
                i = (d-1)*len(starts)+k
                assert (tag < i) == (start+stride*d > -shift)
                if tag < i:
                    marks.symmetric_difference_update([j*width+d])
                    accepted += 1
                else:
                    rejected += 1
    return marks, accepted, rejected, base


def strip_check():
    q, wheel, width = 29*31, 2310, 4
    starts = [1+q*c for c in range(wheel) if gcd(1+q*c, wheel) == 1]
    # Keep rank order different from increasing numerical order.
    starts = starts[1::2]+starts[::2]
    stride = q*wheel
    started = process_time()
    marks, accepted, rejected, base = packed_strip(starts, stride, width, q)
    assert (accepted, rejected, base) == (2856, 244, 2048)
    first = third = 0
    for i in range(len(starts)*width, 0, -1):
        bit = int(i in marks)
        first = advance(first ^ bit)
        third = advance(advance(advance(third ^ bit)))
    read = first, third
    elapsed = process_time()-started
    labels = [fmpz(a+stride*d) for a in starts for d in range(1, width+1)]
    started = process_time()
    primes = {i for i, n in enumerate(labels, 1) if n.is_prime()}
    direct = process_time()-started
    expected = {i for i, n in enumerate(labels, 1) if int(n.divisor_sigma(0))//2 % 2}
    assert primes <= marks == expected and read == encode(expected)
    assert (len(primes), len(marks-primes), read) == (626, 22, (4261378, 2567074))
    skipped = {j*width+d for j, a in enumerate(starts)
               if all(pow(a, (p-1)//2, p) != 1 for p in (3, 7, 11))
               for d in range(1, width+1)}
    assert len(skipped) == 240 and len(primes-skipped) == 540
    print("Rows, positions, base, accepted pairs, rejected pairs",
          len(starts), len(labels), base, accepted, rejected)
    print("Primes, extra marks, primes on formerly skipped rows, words",
          len(primes), len(marks-primes), len(primes & skipped), read)
    print("Common read and direct prime checks in CPU ms", 1000*elapsed, 1000*direct)


def field(exponent):
    return power(2, exponent % ORDER)


def geometric(step, first, last):
    value = 0
    for i in range(first, last+1):
        value ^= field(i*step)
    return value


def mask_check():
    """Compare two geometric masks and the running suffix with direct evaluation."""
    starts = [31, 7, 43, 7, 19]
    stride, width, z = 60, 11, 911
    rows = len(starts)
    entries = sorted((a+stride*d, j*width+d)
                     for j, a in enumerate(starts) for d in range(1, width+1))
    base = 1 << (len(entries)-1).bit_length()
    height = stride*(width+1)
    for a in (1, 3):
        direct = 0
        for i, (n, rank) in enumerate(entries, 1):
            direct ^= multiply(field(a*rank-z*base*n), geometric(-z, 0, i-1))
        step = a-z*base*stride
        ordinary = geometric(step, 1, width)
        tilted = geometric(step-z*rows, 1, width)
        grouped = 0
        for k, j in enumerate(sorted(range(rows), key=starts.__getitem__), 1):
            slope = field(a*j*width-z*base*starts[j])
            grouped ^= multiply(slope, ordinary ^ multiply(field(z*(rows-k)), tilted))
        assert multiply(1 ^ field(-z), direct) == grouped
        weights = [field(a*rank-z*n) for n, rank in entries]
        suffix = 0
        for weight in weights:
            suffix ^= weight
        index = 0
        for y in range(1, isqrt((height-1)//2)+1):
            v = 2*y*y
            while index < len(entries) and entries[index][0] <= v:
                suffix ^= weights[index]
                index += 1
            reference = 0
            for j, start in enumerate(starts):
                first = max(1, (v-start)//stride+1)
                reference ^= multiply(field(a*j*width-z*start),
                                      geometric(a-z*stride, first, width))
            assert suffix == reference
    print("Geometric-mask and moving-suffix checks including tied ranks", len(entries))


def positive_obstruction():
    """One CRT class avoiding four positive quadratic forms on affine indices."""
    n = 24_527
    assert fmpz(n).is_prime() and n % 8 == 7
    for b, target, prime in ((1, n, n), (2, 4*n, n), (3, 2*n+1, 5), (5, 3*n-2, 11)):
        assert pow(-b, (prime-1)//2, prime) == prime-1
        assert target % prime == 0 and target % (prime*prime)
        assert all(isqrt(target-b*y*y)**2 != target-b*y*y
                   for y in range(isqrt(target//b)+1))
    print("Prime excluded by all four positive forms", n)


def bounds():
    """Transfer the capped strip result, charging only composite marks."""
    two = arb(2)
    assert (ROWS, T, COUNT, M, TRIALS) == (1100, 5000, 5_500_000, 2**28, 50_000)
    assert COUNT < ORDER and (COUNT-1).bit_length() == 23
    assert N == 332_192_810 and MIN_W == 221_243_946 and HEIGHT == N+44
    # Normalize the pair count by H/q, with q/sqrt(H) below the margin.
    assert BITS == 512 and LEAVES*two**(1-BITS) < two**-492
    margin = two**(UPPER-N//2)
    area = (1/(2*two.sqrt())-margin)*(arb(1)/2-margin)
    assert area*(1-two**-492) > arb(1)/8
    assert (T+1)*two**MIN_W/8 > two**221_243_955
    rate = arb("33.575")*spectral_bound()/M
    _, capped = estimate(ROWS, True, rate, *moments())
    small = TRIALS*T*2*(1+two**-492)/(SMALL_Y*(MIN_W-200)*two.log())
    tail = TRIALS*T*(two**-100 + two**(HEIGHT//2-MIN_W))
    success = capped-small-tail
    assert small < arb("2.127e-8") and tail < two**-72
    assert success > arb("0.50010524591")
    print("Short and long square tails, success lower", small, tail, success)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    ctx.prec = 180
    prefix_check()
    strip_check()
    mask_check()
    positive_obstruction()
    bounds()
