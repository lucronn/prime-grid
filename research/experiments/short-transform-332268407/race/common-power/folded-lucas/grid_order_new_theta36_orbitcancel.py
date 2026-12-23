"""Compare the thin-grid overlap, a single boundary row, and projective symmetries."""
from itertools import permutations
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_order_new_theta36_chunkalt import rectangle


def projective_test(weight):
    """Each frame is sent to infinity, zero and one in that order."""
    p, z = 10009, 1045
    assert fmpz(p).is_prime() and (z*z-z+1) % p == 0
    offsets = [j*pow(z, i, p) % p for j in range(1, weight+1) for i in range(6)]
    points = [(1, 0), (0, 1)] + [(d, 1) for d in offsets]
    allowed = {None, 0, *offsets}

    def bracket(x, y):
        return (x[0]*y[1]-x[1]*y[0]) % p

    def image(x, a, b, c):
        top = bracket(x, b)*bracket(c, a) % p
        bottom = bracket(x, a)*bracket(c, b) % p
        return None if not bottom else top*pow(bottom, -1, p) % p

    frames = list(permutations(points, 3))
    good = sum(all(image(x, *frame) in allowed for x in points) for frame in frames)
    assert good == 12
    print("Weight, frames, symmetries", weight, len(frames), good)


def check_boundary(k, n):
    zeta = (1+3*k+n)//2
    a = np.arange(1, k)
    line = (a+(k-1-a)*zeta) % n
    assert np.array_equal(line, (1-zeta)*(a-2*k) % n)
    return int(np.all(np.gcd(line, n) == 1))


def overlap():
    covered = orbits = 0
    for q in (3, 9):
        for b in range(1, 60):
            k = 2*q*b
            n = 1+3*k*k
            if gcd(b, 30) != 1 or n > 300000 or n % 7 == 0:
                continue
            bit = check_boundary(k, n)
            assert bit == fmpz(n).is_prime()
            zeta = (1+3*k+n)//2
            units = [pow(zeta, j, n) for j in range(6)]
            a, c = rectangle(k)
            reps = (a+zeta*c) % n
            blocked = np.gcd(np.arange(n), n) > 1
            marks = blocked.copy()
            for w in (1, 2):
                for u in units:
                    marks |= np.roll(blocked, w*u)
                assert int(marks[reps].sum()) % 3 == w*bit % 3

            # Enumerate the rotation/inversion orbits at weight two.
            unseen = set(np.flatnonzero(~marks).tolist())
            count = 0
            for x in range(1, n):
                if x not in unseen:
                    continue
                inv = 2*pow(x, -1, n) % n
                orbit = {y*u % n for y in (x, inv) for u in units}
                assert len(orbit) == 12 and orbit <= unseen
                unseen.difference_update(orbit)
                count += 1
            assert not unseen and -count % 3 == bit
            orbits += count
            covered += 1
    print("Labels, unmarked weight-two orbits", covered, orbits)


def common():
    multipliers = [b for b in range(7, 240) if gcd(b, 30) == 1]
    for q in (3, 9, 27, 81):
        ks = [2*q*b for b in multipliers]
        top = isqrt(1+3*ks[-1]**2)
        assert top < 1+3*ks[0]**2
        progression = range(7, top+1, 6)
        common_product = prod(progression)
        hits = 0
        for k in ks:
            n = 1+3*k*k
            bit = check_boundary(k, n)
            assert bit == fmpz(n).is_prime() == (gcd(common_product, n) == 1)
            hits += bit
        print("Q, labels, boundary length sum, progression terms, primes",
              q, len(ks), sum(k-1 for k in ks), len(progression), hits)


def rational_patches():
    y = 150_000_000
    limit = isqrt(y)//2
    phi = list(range(limit+1))
    for p in range(2, limit+1):
        if phi[p] == p:
            for m in range(p, limit+1, p):
                phi[m] -= phi[m]//p
    forced = 0
    for s in range(2, limit+1):
        radius = isqrt((y-(2*s-1)**2)//3)
        forced += phi[s]*((2*radius+1)//s)
    assert 3*3000**2+3200**2 < 6103**2
    assert 3*3200**2 < 5543**2 and (6103+5543)**2 < y
    every_weight = sum(phi[s]*(6001//s) for s in range(2, 1601))
    print("Guaranteed empty, unshifted and all weights", forced, every_weight)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    for w in (1, 2):
        projective_test(w)
    overlap()
    common()
    rational_patches()
    print("CPU seconds", round(process_time()-start, 3))
