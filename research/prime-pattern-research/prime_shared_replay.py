"""Check finite theta corrections, full clips, and actual cyclic preimages."""

from collections import Counter
from math import gcd, isqrt, prod
from sys import argv

from prime_cache_edges import actual_points
from prime_row_forward import indices
from prime_row_origin import crt, guard_check
from prime_row_shared import LENGTH, price, read_bits, rectangle
from prime_shared_inverse import jacobi_index, theta
from primitive import multiply


def bit(value, index):
    return (value >> index) & 1


def trial_prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n)+1))


def guard_prices(path):
    new = next(p for p in range(74183615, 2**27, 6) if trial_prime(p))
    assert new == 74183633 and new % 3 == 2
    price(path, full=True)
    p = next(j for j in range(LENGTH-1, 2*LENGTH//3, -1)
             if j % 3 == 2 and trial_prime(j))
    for length, prime in ((13, 11), (LENGTH, p)):
        last = 2*length-1
        hits = list(range(last, -1, -prime))
        assert len(hits) == 3 and hits[1] >= length > hits[2] > 0
        print("alternative wheel, p, hits", prime, hits)
        if length == 13:
            for z in range(prime):
                step = 3*prime-1
                anchor = z*prime-last*step
                checks = [(anchor+i*step) % (prime*prime) == 0 for i in hits]
                assert checks == [(z+k) % prime == 0 for k in range(3)]
                assert (checks[0] or checks[2]) == (z in (0, prime-2))


def full_clips(guards, slopes):
    wheel = 96*prod(guards)
    start = crt({96: 31, **guards})
    initial = crt({96: 0, **dict.fromkeys(guards, -1)})
    anchors = [start+wheel*i for i in range(8)]
    stats = Counter()
    for delta in slopes:
        step = initial+wheel*delta
        assert step > 2*anchors[-1]
        stride = step//96
        period = 3*stride
        cap = anchors[-1]+2*step
        left, right = theta(period-1)
        full = multiply(left, right)
        upper = (1 << (cap//96+1))-1
        shared = multiply(left & upper, right & upper)
        if len(guards) == 2:
            assert shared == rectangle(cap)
        half = (1 << (period-stride//2+1))-1
        extended = multiply(left & half, right & half)
        corner = multiply(left >> (2*stride), right >> (2*stride))
        for anchor in anchors:
            target = 0
            for i, _, _ in actual_points([anchor+j*step for j in range(3)]):
                target ^= 1 << i
            raw = read_bits(full, anchor, step)
            assert raw < 64 and raw % 8 == target
            if not guard_check(anchor, step, guards):
                stats["rejected"] += 1
                stats["rejected aliases"] += raw != target
                continue
            assert read_bits(shared, anchor, step) == target
            assert read_bits(extended, anchor, step) == target
            r = (anchor-31)//96
            fix = bit(corner, r) ^ bit(corner, r+stride)
            assert raw == target ^ (fix << 5)
            assert (raw % 8) ^ (raw >> 3) ^ (fix << 2) == target
            stats["accepted"] += 1
            stats["full aliases"] += fix
    assert (stats["full aliases"] > 0) == (len(guards) == 2)
    print("full clips", len(guards), dict(stats))


def first_band():
    euler, jacobi = theta(256)
    e = j = 1
    total = 0
    for n in range(1, 129):
        e ^= e << n
        if jacobi_index(n):
            j ^= j << n
        for t in range(1, n+1):
            prefix = (1 << t)-1
            correction = sum(jacobi_index(n+t-h) for h in indices(jacobi & prefix))
            assert bit(e ^ euler, n+t) == (euler & prefix).bit_count() % 2
            assert bit(j ^ jacobi, n+t) == correction % 2
            total += 2
    print("first-band checks", total)


def gaussian_checks():
    row = [1]
    pochhammer = 1
    products = {(3, 1): 1, (16, 11): 1}
    histories = []
    stats = Counter()
    for size in range(1, 33):
        row = [1]+[row[k] ^ (row[k-1] << (size-k)) for k in range(1, size)]+[1]
        if size % 2:
            continue
        n = size//2
        pochhammer ^= pochhammer << n
        for a, b in products:
            for degree in (a*n, a*(n-1)+b, a*n-b):
                products[a, b] ^= products[a, b] << degree
            value = 0
            for j in range(-n, n+1):
                weight = multiply(pochhammer, row[n+j])
                assert (weight ^ 1) & -(weight ^ 1) == 1 << (n-abs(j)+1)
                shift = a*j*(j-1)//2+b*j
                value ^= sum(1 << (a*h+shift) for h in indices(weight))
                stats["weights"] += 1
            assert value == products[a, b]
            stats["identities"] += 1
        histories.append(tuple(products.values()))
    norm = multiply(*theta(300))
    for i, (e, _) in enumerate(histories, 1):
        for j, (_, g) in enumerate(histories, 1):
            x, y = 3*i+1, 16*j+5
            difference = norm ^ multiply(e, g)
            assert difference & -difference == 1 << (min(x, y)+(x == y))
            stats["combined"] += 1
            stats["coincident"] += x == y
    print("Gaussian checks", dict(stats))


def boundary_count(t, n):
    count = 0
    for x in range(1, isqrt(24*(n-1)+1)+1):
        if gcd(x, 6) != 1:
            continue
        u = (x*x-1)//24
        y = isqrt(32*(n-u)+8)
        lo, hi = -((y+3)//16), (y-3)//16
        count += hi-lo+1
        for j in (0, 5, 11):
            skip = 3*(t-j-u) % 16
            count -= (hi-skip)//16-(lo-1-skip)//16
    return count % 2


def half_cut():
    stats = Counter()
    for period in (64, 128, 256, 512):
        norm = multiply(*theta(period-1))
        product = 1
        for h in range(1, period//2+1):
            product ^= product << h
            if jacobi_index(h):
                product ^= product << h
        for t in range(period):
            n = max(0, t-period//2)
            prefix = list(indices(norm & ((1 << n)-1)))
            correction = sum(not jacobi_index(t-h) for h in prefix) % 2
            assert bit(norm ^ product, t) == correction
            if n:
                assert correction == boundary_count(t, n)
                stats["square-root counts"] += 1
            stats["all bits"] += 1
            stats["omission errors"] += correction
            stats["unfiltered errors"] += correction != len(prefix) % 2
    print("half-cut checks", dict(stats))


def orbit():
    step = 595968
    stride = step//96
    period = 3*stride
    anchors = [1279+17952*i for i in range(8)]
    cap = anchors[-1]+2*step
    raw = rectangle(cap)
    cycle = (raw & ((1 << period)-1)) ^ (raw >> period)
    guards = {11: 3, 17: 4}
    stats = Counter()
    for anchor in anchors:
        if not guard_check(anchor, step, guards):
            continue
        r = (anchor-31)//96
        for t in range(1, 32):
            i = (2-t) % 3
            u = r+2*stride-97*t
            assert (64*(u-r-i*stride)) % period == 0
            label = 96*u+31
            assert label <= cap and label+96*period > 2*cap
            hit = bit(cycle, u)
            assert hit == len(actual_points([label])) % 2
            for p, g in guards.items():
                deleted = (t+64*(g-2)) % p == 0
                assert deleted == (label % p == 0)
                stats["guard strikes"] += deleted
            if trial_prime(label):
                assert hit
                stats["primes"] += 1
            stats["sources"] += 1
            stats["ones"] += hit
    for terms in theta(cap//96):
        for q in (1, 4, 16, 64, 256):
            seen = {}
            for shift in (0, 1, 97, 211):
                for h in indices(terms):
                    dest = (q*h+shift) % stride
                    for other, before in seen.get(dest, ()):
                        assert (h-other-(before-shift)*pow(q, -1, 97)) % 97 == 0
                        stats["translated collisions"] += 1
                    seen.setdefault(dest, []).append((h, shift))
    assert stats["primes"] and stats["guard strikes"] and stats["translated collisions"]
    print("cyclic preimages", dict(stats))


if __name__ == "__main__":
    if len(argv) != 2:
        raise SystemExit("pass the compiled prime_row_wheel executable")
    guard_prices(argv[1])
    full_clips({11: 3, 17: 4}, range(18, 34))
    full_clips({11: 3, 17: 4, 23: 5}, range(18, 22))
    first_band()
    gaussian_checks()
    half_cut()
    orbit()
