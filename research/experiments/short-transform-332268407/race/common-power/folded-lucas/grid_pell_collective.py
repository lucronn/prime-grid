"""Test the collective prime product and build Prouhet switches on screened labels."""
from hashlib import sha256
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly

from grid_parallel_sqjointgoldsanity import primes_through
from grid_pell_six import FIRST, LIMIT, S, SEXTIC, WIDTH, forms, scan, six_roots, value


def u(i):
    return FIRST+10*i


def composites():
    """Certify a reservoir of composites inside the original survivor mask."""
    bound = 1 << 22
    primes = primes_through(bound)
    flags = scan(primes, forms(), S, FIRST, WIDTH, LIMIT)
    assert sha256(flags).hexdigest() == "663022c51ee0e1737164cce8473760364227e404059d6693a6770b729390f4f2"
    eligible = bytearray(bound+1)
    for p in primes:
        if p > LIMIT:
            eligible[p] = 1
    fixed = bytearray(WIDTH)
    for y in range(1, isqrt(bound//11)+1):
        for x in range(1+y%2, isqrt(bound-11*y*y)+1, 2):
            p = x*x+11*y*y
            if not eligible[p]:
                continue
            shift = pow(2, S, p)
            inv = pow(10*shift, -1, p)
            for root in six_roots(p, (x, y)):
                start = (root-shift*FIRST)*inv % p
                assert value((shift*u(start)) % p) % p == 0
                for index in range(start, WIDTH, p):
                    fixed[index] = flags[index]
    print("Previous survivors, new exclusions, remaining, exclusion mask SHA-256",
          flags.count(1), fixed.count(1), flags.count(1)-fixed.count(1), sha256(fixed).hexdigest())
    # Recompute every forbidden class from the sextic itself.
    live = flags.copy()
    for p in primes:
        if p <= LIMIT:
            continue
        for root, _ in nmod_poly(SEXTIC, p).roots():
            start = ((int(root)*pow(2, -S, p)-FIRST)*pow(10, -1, p)) % p
            live[start::p] = bytes(1+(WIDTH-1-start)//p)
    assert live.count(1) == flags.count(1)-fixed.count(1)
    assert not np.any(np.frombuffer(live, dtype=np.uint8) & np.frombuffer(fixed, dtype=np.uint8))
    assert u(WIDTH-1)**2 * flags.count(1) < 1 << 85
    assert sha256(live).hexdigest() == "d407ea9469e910631d4e1d38de4be378966bbdb5cba42e451b156b6327e17c2d"
    print("Independent remaining-mask SHA-256", sha256(live).hexdigest())
    return np.frombuffer(fixed, dtype=np.uint8), live


def rectangles(mask):
    """Grow a contiguous signed interval of sums of disjoint rectangle weights."""
    starts = np.flatnonzero(mask).astype(np.int32)
    anchors = [int(starts[starts % 5 == residue][0]) for residue in range(5)]
    mask[anchors] = 0

    def find(d, e):
        valid = starts[:np.searchsorted(starts, WIDTH-d-e)]
        for offset in (d, e, d+e, 0):
            valid = valid[mask[valid+offset] != 0]
        if not len(valid):
            return None
        start = int(valid[0])
        corners = start, start+d+e, start+d, start+e
        assert len(set(corners)) == 4
        mask[list(corners)] = 0
        return corners

    pool = [find(1, 2), find(1, 3)]
    assert all(pool)
    radius = 3
    target = (u(WIDTH-1)**2-u(0)**2)//200
    while radius < target:
        d = min(isqrt(2*radius+1), WIDTH*2//5)
        while d > 0:
            e = min((2*radius+1)//d, WIDTH*2//5)
            if d != e and (corners := find(d, e)):
                break
            d -= 1
        assert d > 0 and d*e <= 2*radius+1
        pool.append(corners)
        radius += d*e
    print("Anchors, rectangles, range, target", anchors, len(pool), radius, target)
    return anchors, pool


def verify_pool(anchors, pool, fixed):
    seen = set(anchors)
    assert all(fixed[i] and i % 5 == r for r, i in enumerate(anchors))
    signed = {0}
    radius = 0
    for k, corners in enumerate(pool):
        assert all(fixed[i] and i not in seen for i in corners)
        seen.update(corners)
        assert len(seen) == 5+4*(k+1)
        x, y, z, w = map(u, corners)
        weight, rem = divmod(x*x+y*y-z*z-w*w, 200)
        assert x+y == z+w and rem == 0 and weight > 0
        if k < 2:
            signed = {a+sign*weight for a in signed for sign in range(-1, 2)}
            while radius+1 in signed and -radius-1 in signed:
                radius += 1
        else:
            assert weight <= 2*radius+1
            radius += weight
    assert 200*radius >= u(WIDTH-1)**2-u(0)**2
    print("Verified support, maximum labels per side", len(seen), 1+2*len(pool))


def scaled():
    """Compare the collective GCD against exact primality on small blocks."""
    s = 100
    m = 2*s+2
    unit = 1 << m
    low = unit**2
    inputs = list(range(1, 1400, 10))
    assert 12*(11*inputs[-1]**2)**6 < unit
    labels = [value(i << s) for i in inputs]
    begin = process_time()
    prime = [i for i, n in enumerate(labels) if pow(fmpz(5), (n-1)//2, fmpz(n)) == n-1]
    direct = process_time()-begin
    assert prime == [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
    lam = (pow(5, unit//2, 2*low)-1)//(2*unit)
    elapsed = 0
    counts = []
    for start in range(0, len(labels), 5):
        # Shift the partition to include a multiple-hit check.
        indices = [(i+3) % len(labels) for i in range(start, start+5)]
        begin = process_time()
        modulus = fmpz(prod(labels[i] for i in indices))
        x = pow(fmpz(5), unit//2, modulus)
        y = pow(x, unit**2//4, modulus)
        test = fmpz(1)
        for i in indices:
            h = 11*inputs[i]**2
            test = (test*(pow(y, h**3, modulus)+pow(x, h, modulus))) % modulus
        result = int(test.gcd(modulus))
        elapsed += process_time()-begin
        hits = [i for i in indices if i in prime]
        counts.append(len(hits))
        assert result == prod(labels[i] for i in hits)
        assert ((1-result)//unit*pow(11, -1, unit)) % unit == sum(inputs[i]**2 for i in hits)
        total = sum(11*inputs[i]**2 for i in indices)
        assert (modulus-1+unit*total) % low == 0
        test = prod((1+pow(5, (labels[i]-1)//2, 2*low))//2 for i in indices)
        assert (test-1+unit*lam*total) % low == 0
    print("Scaled prime inputs, block counts, direct ms, collective ms",
          [inputs[i] for i in prime], counts, 1000*direct, 1000*elapsed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    begin = process_time()
    mask, live = composites()
    verify_pool(*rectangles(mask.copy()), mask)
    for _ in range(3):
        scaled()
    print("CPU seconds", process_time()-begin)
