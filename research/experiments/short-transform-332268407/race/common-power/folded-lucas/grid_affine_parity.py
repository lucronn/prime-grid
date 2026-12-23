"""One 79-bit read of an affine line of integers equal to 5 modulo 8."""
from collections import Counter
from ctypes import CDLL, POINTER, c_uint32, c_uint64
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from flint import arb, ctx, fmpz, fq_default_ctx, fq_default_poly_ctx

from grid_affine_depth import (BITS, LEAVES, M as PREVIOUS_WIDTH, MAX_SMALL_CONDUCTOR,
                               N, SHRINK, TWO, W, primary)
from grid_circle_certified import verify
from grid_circle_tracks import solve, unpack
from grid_radial_theta_batch import timed

DEGREE = 26
WIDTH = 1 << DEGREE
FIELD = fq_default_ctx(2, DEGREE, "x")
RING = fq_default_poly_ctx(FIELD)
K_BITS = N - BITS*LEAVES - (4*W).bit_length()


def probability():
    _, gap, low, high, _, accepted, loss = primary()
    # Rescale the position counts. The new step multiplier 4W has the same
    # totient ratio, but possible exceptional gaps now start at 668.
    assert K_BITS == 221_243_920
    assert 4*W*WIDTH < 2**52 and WIDTH*SHRINK == 2**44
    exceptional = MAX_SMALL_CONDUCTOR//(4*W)+1
    assert exceptional == 668
    assert 2*N*(1+TWO**-492)/(K_BITS-45) < arb("3.003")
    low *= arb(WIDTH)/PREVIOUS_WIDTH
    high *= arb(WIDTH)/PREVIOUS_WIDTH
    second = high**2*(1+TWO**-18)*(gap+arb("2.003")*arb("1.234")/exceptional)
    # Count all integers of the form b^e < 3X for e >= 3, ignoring primality.
    false = WIDTH*(N+2)*TWO**(arb(N+2)/3-K_BITS)
    assert false < TWO**-110_512_928
    success = ((3*low-second)/4-false)/accepted-loss
    print("Mean lower, factorial moment upper, success lower",
          low.str(16), second.str(16), success.str(16))
    assert success > arb("0.54727")


def field_element(value):
    return FIELD([(value >> i) & 1 for i in range(DEGREE)])


def moments(indices):
    points = [field_element(i) for i in indices]
    values = [sum((x**k for x in points), FIELD.zero()) for k in (1, 3, 5)]
    return (len(points) % 2, *(unpack(value) for value in values))


def locate(words, width):
    """Recover up to three marks, including position zero, then check the read."""
    sums = [FIELD.zero()]*6
    sums[0] = FIELD(words[0])
    for k, word in zip((1, 3, 5), words[1:], strict=True):
        sums[k] = field_element(word)
    sums[2] = sums[1]**2
    sums[4] = sums[2]**2
    for count in (3, 2, 1):
        if count % 2 != words[0]:
            continue
        coefficients = solve([sums[i:i+count+1] for i in range(count)])
        if coefficients is None:
            continue
        roots = RING(coefficients+[FIELD.one()]).roots()
        labels = sorted(unpack(root) for root, _ in roots)
        if len(labels) != count or labels[-1] >= width:
            return []
        return labels if moments(labels) == words else []
    return []


def compile_reader(directory):
    path = Path(directory)/"affine.so"
    source = Path(__file__).with_suffix(".cpp")
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-Werror", "-shared", "-fPIC", str(source), "-o", str(path)], check=True)
    kernel = CDLL(str(path)).aggregate
    kernel.argtypes = [c_uint64, c_uint64, c_uint64, c_uint32, c_uint32, POINTER(c_uint32)]
    kernel.restype = None
    polynomial = sum(int(bit) << i for i, bit in enumerate(FIELD.modulus().coeffs()))

    def read(first, step, width):
        last = first+(width-1)*step
        if not (0 < width <= WIDTH and 0 < first <= last < 2**62
                and 0 < step < 2**62 and first % 8 == 5 and step % 8 == 0):
            raise ValueError("Expected a 5 mod 8 progression inside the scaled range")
        result = (c_uint32*4)()
        kernel(first, step, last, isqrt(last)//2, polynomial, result)
        return tuple(result)
    return read


def primitive(n):
    """Independent, single-label enumeration of primitive representations."""
    count = 0
    for y in range(1, isqrt(n)//2+1, 2):
        square = n-4*y*y
        x = isqrt(square)
        if x*x == square and gcd(x, y) == 1:
            count += 1
    return count % 2


def proof(first, step, width, q, read):
    indices = locate(read(first, step, width), width)
    if not indices:
        return None
    n = first+indices[0]*step
    return n if verify(n, (q,), 2) else None


def check_reader(read):
    edge = (0, 1, 2, 15, 16, 65537, WIDTH//2, WIDTH-2, WIDTH-1)
    for count in range(4):
        for labels in combinations(edge, count):
            assert locate(moments(labels), WIDTH) == list(labels)
    # 125 is a primitive mark. 45 has only a nonprimitive representation.
    assert primitive(125) and not primitive(45)
    assert read(125, 8, 1) == (1, 0, 0, 0)
    assert read(45, 8, 1) == (0, 0, 0, 0)
    assert not verify(125, (31,), 2)
    rng = Random(2310)
    q = 1009
    stats = Counter()
    for width in (8, 16, 32):
        for _ in range(128):
            a = rng.randrange(300, 600)
            b = rng.randrange(1, 300//width+1)
            first, step = 1+12*q*(1+2*a), 24*q*b
            numbers = [first+i*step for i in range(width)]
            assert numbers[-1] < q**3
            marks = [i for i, n in enumerate(numbers) if primitive(n)]
            primes = [i for i, n in enumerate(numbers) if fmpz(n).is_prime()]
            assert set(primes) <= set(marks)
            assert all(fmpz(numbers[i]).is_perfect_power() for i in set(marks)-set(primes))
            words = read(first, step, width)
            assert words == moments(marks)
            decoded = locate(words, width)
            stats["positions"] += width
            stats["primes"] += len(primes)
            stats["extra marks"] += len(marks)-len(primes)
            if len(marks) <= 3:
                assert decoded == marks
                stats["within capacity"] += 1
            if decoded:
                n = numbers[decoded[0]]
                if verify(n, (q,), 2):
                    assert decoded[0] in primes
                    stats["certified"] += 1
    print("Control totals for 384 lines", dict(stats))


def benchmark(read):
    # Use both sparse samples with at most three hits and much wider lines.
    for q, a, b, width in [(1009, 10_000, 97, 8), (32771, 1 << 22, 1051, 8),
                            (32771, (1 << 22)+1, 1051, 8),
                            (32771, 1 << 22, 1051, 1024), (32771, 1 << 22, 1, 131072)]:
        first, step = 1+4*q*(1+2*a), 8*q*b
        end = first+(width-1)*step
        assert end < q**3 and fmpz(q).is_prime()
        words, ms = timed(lambda: read(first, step, width))
        primes, direct = timed(lambda: [i for i in range(width)
                                      if fmpz(first+i*step).is_prime()])
        # Include prime powers independently by searching bases, not circle points.
        powers = set()
        for exponent in range(3, end.bit_length()+1, 2):
            for base in range(3, int(fmpz(end).root(exponent))+1, 2):
                n = base**exponent
                if n >= first and (n-first) % step == 0 and fmpz(base).is_prime():
                    powers.add((n-first)//step)
        assert words == moments(primes+sorted(powers))
        print("Height bits, width, primes, powers, read ms, all FLINT ms",
              end.bit_length(), width, len(primes), len(powers), ms, direct)
        if len(primes)+len(powers) <= 3:
            def direct_proof():
                for i in range(width):
                    n = first+i*step
                    if fmpz(n).is_prime() and verify(n, (q,), 2):
                        return n
                return None

            found, elapsed = timed(lambda: proof(first, step, width, q, read))
            other, baseline = timed(direct_proof)
            assert found == other
            print("First prime proof, read+decode+proof ms, direct+proof ms",
                  found, elapsed, baseline)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    probability()
    with TemporaryDirectory() as directory:
        reader = compile_reader(directory)
        check_reader(reader)
        benchmark(reader)
