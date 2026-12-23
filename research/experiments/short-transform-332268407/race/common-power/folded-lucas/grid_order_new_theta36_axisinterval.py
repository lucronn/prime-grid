"""Endpoint parity of all marks or all primes on a reduced odd progression."""
import ctypes as ct
from math import gcd, isqrt
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time, process_time_ns

from flint import ctx, fmpz
import numpy as np

from grid_order_new_theta36_axispositive import positive
from grid_strip_holdout import small_primes
from proth_eta_columns import floor_sum
from rational_roots import convergents

RAW, EXACT, SIEVE = range(3)


def upper_block(x, a, step, v, length):
    """Sum floor((x/(a+step*k)-v)/step) for 0 <= k < length."""
    assert x * step * length**3 <= a**3 and a*a <= x
    for u, w in convergents(x, a*a):
        if abs(u*a*a-w*x)*length <= a*a:
            break
    assert 1 <= w <= length and u > 0
    b = w*(x-a*v)//(a*step)
    total = floor_sum(length, w, -u, b+2)
    quadratic = step*step*u
    for layer in (b, b+1, b+2):
        m = w*v + step*layer
        linear = step*(m-a*u)
        disc = linear**2 + 4*quadratic*(a*m-w*x)
        if disc <= 0:
            continue
        radius = isqrt(disc-1)
        lo = max(0, (linear-radius+2*quadratic-1)//(2*quadratic))
        hi = min(length, (linear+radius)//(2*quadratic)+1)
        if hi > lo:
            intercept = layer-u*lo
            total -= floor_sum(hi-lo, w, -u, intercept)
            total += floor_sum(hi-lo, w, -u, intercept-1)
    return total


def strict(x, residue, step, grouped=True):
    """Parity of strict uv <= x in a unit class, u,v positive and u<v."""
    bound = isqrt(x)
    # Block size one or direct summation is cheaper near the cube-root cutoff.
    cutoff = int(fmpz(x*step).root(3))+1 if grouped else bound+1
    total = 0
    for c in range(1, min(step, bound+1), 2):
        if gcd(c, step) != 1:
            continue
        v = residue * pow(c, -1, step) % step
        count = (bound-c)//step+1
        total -= count*((c-v)//step) + count*(count-1)//2
        stop = min(bound+1, 6*cutoff)
        total += sum((x//d-v)//step for d in range(c, stop, step))
        a = stop + (c-stop) % step
        while a <= bound:
            length = min(a//cutoff, (bound-a)//step+1)
            total += upper_block(x, a, step, v, length)
            a += step*length
    return total & 1


def raw(x, residue, step):
    """Add the diagonal convention of the positive series."""
    result = strict(x, residue, step)
    period = step if step % 4 == 0 else 2*step
    bound = isqrt(x)
    for u in range(3, min(period, bound+1), 4):
        if u*u % step == residue:
            result ^= (1+(bound-u)//period) & 1
    return result


def squarefree(limit):
    flags = np.ones(limit+1, dtype=np.uint8)
    flags[0] = 0
    for p in small_primes(isqrt(limit)):
        flags[p*p::p*p] = 0
    return flags


def squarefree_count(n, r, step, table, prefix):
    """Parity of squarefree d <= n equal to r mod step."""
    if n < len(table):
        return int(prefix[(n-r)//step]) if n >= r else 0
    total = 0
    for k in range(1, isqrt(n)+1, 2):
        if table[k] and gcd(k, step) == 1:
            d = r * pow(k*k, -1, step) % step
            total += (n//(k*k)+step-d)//step
    return total & 1


def powers(x, residue, step, split):
    """Parity of prime powers p^e <= x, e >= 1, in the specified class."""
    if x < 3:
        return 0
    cutoff = int(fmpz(x*x).root(7)) if split else isqrt(x)
    height = int(fmpz(x**3).root(7)) if split else cutoff
    table = squarefree(height)
    total = 0
    for d in range(1, cutoff+1, 2):
        if table[d] and gcd(d, step) == 1:
            target = residue * pow(d*d, -1, step) % step
            total ^= strict(x//(d*d), target, step, grouped=split)
    if not split:
        return total

    # For d above cutoff, m in n=d²m is small enough to count by m first.
    limit = x//(cutoff+1)**2
    assert limit <= height and cutoff <= height
    if limit == 0:
        return total
    flags = positive(1, limit)
    for u in range(3, isqrt(limit)+1, 4):
        flags[u*u//2] ^= 1
    for r in range(1, step, 2):
        if gcd(r, step) != 1:
            continue
        m0 = residue * pow(r*r, -1, step) % step
        prefix = np.bitwise_xor.accumulate(table[r::step])
        before = squarefree_count(cutoff, r, step, table, prefix)
        for j in np.flatnonzero(flags[m0//2::step//2]):
            m = m0 + step*int(j)
            total ^= before ^ squarefree_count(isqrt(x//m), r, step, table, prefix)
    return total


def primes(x, residue, step):
    """Exact prime-count parity to x for an odd unit residue mod even step."""
    assert x >= 0 and 0 < residue < step and step % 2 == 0 and gcd(residue, step) == 1
    result = powers(x, residue, step, True)
    # Möbius inversion on the exponent of a prime power, reduced modulo two.
    for k in np.flatnonzero(squarefree(x.bit_length())[2:])+2:
        k = int(k)
        y = int(fmpz(x).root(k))
        for r in range(1, step, 2):
            if pow(r, k, step) == residue:
                result ^= powers(y, r, step, False)
    return result


def build(folder):
    source = Path(__file__).with_suffix(".cpp")
    output = Path(folder)/"interval.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-shared", "-fPIC", str(source), "-o", str(output)], check=True)
    count = ct.CDLL(str(output)).parity_interval
    count.argtypes = [ct.c_int64, ct.c_int64, ct.c_int64, ct.c_int]
    count.restype = ct.c_int64
    return count


def check_blocks():
    rng = Random(2_119_571)
    direct = grouped = rows = 0
    for _ in range(512):
        step = rng.choice((2, 4, 6, 24, 210, 1634))
        x = rng.randrange(1 << 63, 1 << 67)
        v = rng.randrange(1, step, 2)
        a = rng.randrange(isqrt(x)//2, isqrt(x))
        length = min(a//(int(fmpz(x*step).root(3))+1), 1+(isqrt(x)-a)//step)
        t = process_time_ns()
        reference = sum((x//(a+step*k)-v)//step for k in range(length))
        direct += process_time_ns()-t
        t = process_time_ns()
        actual = upper_block(x, a, step, v, length)
        grouped += process_time_ns()-t
        assert actual == reference
        rows += length
    print("512 class blocks, rows, direct and grouped CPU ms", rows, direct/1e6, grouped/1e6)


def check_small(count):
    rng = Random(3_175_497)
    cases = hits = marks = 0
    flags = positive(1, 150_000)
    prime = np.zeros(150_001, dtype=np.uint8)
    prime[list(small_primes(150_000))] = 1
    for step in (2, 4, 6, 8, 10, 24, 60, 210, 326):
        for i in range(60):
            first = 1 if i == 0 else rng.randrange(1, 20000, 2)
            while gcd(first, step) != 1:
                first += 2
            last = first + step * rng.randrange(370)
            residue = first % step
            expected = int(prime[first:last+1:step].sum())
            marked = int(flags[first//2:last//2+1:step//2].sum())
            assert count(first, step, last, SIEVE) == expected
            assert count(first, step, last, EXACT) == expected % 2
            assert count(first, step, last, RAW) == marked % 2
            assert raw(first-1, residue, step) ^ raw(last, residue, step) == marked % 2
            assert primes(first-1, residue, step) ^ primes(last, residue, step) == expected % 2
            cases += 1
            hits += expected
            marks += marked
    print("Small intervals, prime and mark appearances", cases, hits, marks)


def check_large(count):
    rng = Random(88823)
    checks = 0
    for step in (2, 6, 12, 16, 24, 30, 42):
        units = [a for a in range(1, step, 2) if gcd(a, step) == 1]
        for _ in range(6):
            a = rng.choice(units)
            x = rng.randrange(1 << 23, 1 << 34)
            last = x - (x-a) % step
            assert count(a, step, last, EXACT) == primes(last, a, step)
            assert count(a, step, last, RAW) == raw(last, a, step)
            checks += 1
    print("Larger endpoints, both modes", checks)


def locate(count, first, step, last):
    """Starting with an odd population, keep the unique odd half at every split."""
    reads = 1
    while first != last:
        mid = first + ((last-first)//step//2)*step
        parity = count(first, step, mid, EXACT)
        assert parity in (0, 1)
        reads += 1
        if parity:
            last = mid
        else:
            first = mid+step
    assert fmpz(first).is_prime()
    return first, reads


def search(count, first, step, width):
    """Pay for each rejected even interval and each adaptive decision."""
    length = width
    extra = 0
    while length:
        last = first + step*(length-1)
        if count(first, step, last, EXACT):
            prime, reads = locate(count, first, step, last)
            return prime, reads+extra
        length //= 2
        extra += 1
    raise AssertionError("No odd interval in these prefixes")


def direct(first, step, width):
    for i in range(width):
        n = first + step*i
        if fmpz(n).is_prime():
            return n, i+1
    raise AssertionError("No prime in the control")


def benchmarks(count):
    rng = Random(196_547)
    for step, residue, power, width in (
            (24, 13, 27, 1 << 18), (24, 13, 27, 1 << 22),
            (210, 1, 31, 1 << 20), (3254, 1, 31, 1 << 16),
            (20662, 1, 39, 1 << 16)):
        first = (1 << power)//step*step + residue
        last = first+step*(width-1)
        timings = {mode: [] for mode in range(3)}
        output = {}
        for _ in range(5):
            for mode in rng.sample(range(3), 3):
                t = process_time_ns()
                value = count(first, step, last, mode)
                timings[mode].append(process_time_ns()-t)
                assert value >= 0 and output.setdefault(mode, value) == value
        assert output[EXACT] == output[SIEVE] % 2
        print("Step, width, primes, raw, exact, CPU µs (raw, exact, sieve)",
              step, width, output[SIEVE], output[RAW], output[EXACT],
              *(round(median(timings[mode])/1000, 1) for mode in range(3)))
        if step <= 210:
            t = process_time_ns()
            bit = primes(last, residue, step) ^ primes(first-1, residue, step)
            print("Split parity, CPU ms", bit, round((process_time_ns()-t)/1e6, 2))
            assert bit == output[EXACT]
        if width == 1 << 22:
            for name, find in (("Bisection", lambda: search(count, first, step, width)),
                               ("FLINT", lambda: direct(first, step, width))):
                times = []
                for _ in range(7):
                    t = process_time_ns()
                    prime, reads = find()
                    times.append(process_time_ns()-t)
                    assert first <= prime <= last and (prime-first) % step == 0
                    assert fmpz(prime).is_prime()
                print(name, "prime, total reads, CPU µs", prime, reads,
                      round(median(times)/1000, 2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    check_blocks()
    with TemporaryDirectory() as folder:
        counter = build(folder)
        check_small(counter)
        check_large(counter)
        benchmarks(counter)
    print("Python CPU seconds", round(process_time()-start, 3))
