"""Exact prime flags from a shared x² + 1365 y² sweep."""
from math import gcd, isqrt
from statistics import median
from time import process_time

from flint import ctx, fmpz

from grid_affine_depth import N, W


M = 1365
START = 1+2*W
STEP = 4*W
SINGLETON = bytes([0, 1, 0])+bytes(253)


def reduced_forms():
    """Primitive reduced positive forms of discriminant -4M."""
    for a in range(1, isqrt(4*M//3)+1):
        for b in range(1-a, a+1):
            c, remainder = divmod(b*b+4*M, 4*a)
            if remainder or c < a or (a == c and b < 0):
                continue
            if gcd(a, b, c) == 1:
                yield a, b, c


def local_unit(form, modulus):
    a, b, c = form
    return any((a*x*x+b*x*y+c*y*y) % modulus == 1
               for x in range(modulus) for y in range(modulus))


def check_forms():
    forms = list(reduced_forms())
    local = [f for f in forms if all(local_unit(f, p) for p in (4, 3, 5, 7, 13))]
    assert len(forms) == 16 and local == [(1, 0, M)]
    assert START % (4*M) == 1 and START % 8 == 5 and STEP % (8*M) == 0
    assert STEP//M == 28_424 and 2*W//M == 14_212
    assert N//2 == 166_096_405 and M < 2**12
    print("Reduced forms, locally eligible", len(forms), local)


def sweep(start, step, count):
    """Three states per position: empty, one primitive point, rejected."""
    assert start > 1 and start % (4*M) == 1 and start % 8 == 5
    assert count > 0 and step > 0 and step % (8*M) == 0
    base = (start-1)//M
    period = step//M
    top = start+step*(count-1)
    buckets = {}
    for y in range(1, isqrt(top//M)+1):
        key = (base-y*y) % period
        buckets.setdefault(key, []).append(y)

    states = bytearray(count)
    offsets = [r for r in range(1, M) if r*r % M == 1]
    assert len(offsets) == 16
    width = isqrt(top)
    limit = count*period
    for residue in offsets:
        for x in range(residue, width+1, M):
            if x % 4 == 2:
                continue
            u = (x*x-1)//M
            for y in buckets.get(u % period, ()):
                delta = u+y*y-base
                if delta >= limit:
                    break
                if delta < 0:
                    continue
                index = delta//period
                if states[index] or gcd(x, y) > 1:
                    states[index] = 2
                else:
                    states[index] = 1
    return states.translate(SINGLETON)


def check_exceptions():
    """The cubic has a unique primitive point. The singleton is imprimitive."""
    assert fmpz(1381).is_prime()
    for n, expected in [(1381**3, [(16316, 1317), (5524, 1381)]),
                        (704341, [(209, 22)])]:
        points = []
        for y in range(1, isqrt(n//M)+1):
            x = isqrt(n-M*y*y)
            if x*x+M*y*y == n:
                points.append((x, y))
        assert points == expected
        assert sweep(n, STEP, 1) == bytes(1) and not fmpz(n).is_prime()
        print("Rejected label, points, gcds", n, points, [gcd(x, y) for x, y in points])


def compare(count):
    shared, direct = [], []
    for _ in range(3):
        started = process_time()
        flags = sweep(START, STEP, count)
        shared.append(process_time()-started)
        started = process_time()
        reference = bytearray(fmpz(START+STEP*i).is_prime() for i in range(count))
        direct.append(process_time()-started)
        assert flags == reference
    print("Labels, primes, median sweep and FLINT ms, FLINT/sweep",
          count, sum(flags), round(1000*median(shared), 3),
          round(1000*median(direct), 3), round(median(direct)/median(shared), 3))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    check_forms()
    check_exceptions()
    for size in (5000, 200_000, 500_000):
        compare(size)
    print("Single-thread CPU seconds", round(process_time()-started, 3))
