"""Color support in equivalent Proth computations and exact reduced controls."""
from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import powmod

import grid_affine_word_shifts as grid
from grid_affine_word_orientation import digit_pair


def log2(value):
    return arb(value).log()/arb(2).log()


def floor(value):
    return int(value.floor().unique_fmpz())


def color_cost(base, colors):
    """Conservative negative log of reference mass per native high color."""
    low = base//colors
    assert base % colors == 0 and low >= 16 and low % 2 == 0
    return log2(colors)-log2(arb(1)/2-arb(7)/low)


def budgets():
    rows = sorted(grid.bases())
    assert len(rows) == 81 and all(b % 1024 == 0 for b in rows)
    half_bits = (grid.floor_bits(rows[0])+32)//2
    assert half_bits == 166_102_003
    # The minimum of 8*k - v2(k) on even positive k occurs at k=2.
    assert min(8*(1 << g)-g for g in range(1, 20)) == 15
    margins = []
    for b in rows:
        u = b//(b & -b)
        margin = grid.SIZE*(log2(b)/2-log2(u))+15-6-1
        margins.append((margin, b))
    worst, at = min(margins)
    assert at == 1_045_504 and floor(worst) == 35_515
    halfway = grid.floor_bits(1021)//2+1
    print("Half-log floor, max halfway bits, min odd-part budget, row",
          half_bits, halfway, worst.str(14), at)
    for colors in (2, 4, 8, 16, 256):
        price = color_cost(rows[0], colors)
        early = floor((half_bits-4096-25-1)/price)
        middle = floor((half_bits-halfway-25-1)/price)
        odd = floor(worst/price)
        later = floor((worst-8)/price)
        full = floor(half_bits-25-1-grid.SIZE*price)
        print("Colors, cost, early, middle, odd, eight later, full-image exponent bits",
              colors, price.str(11), early, middle, odd, later, full)
        if colors == 4:
            assert early >= 3*grid.SIZE and middle >= grid.SIZE
        if colors == 8:
            assert early >= 2*grid.SIZE
        if colors == 256:
            assert early >= grid.SIZE


def interval_controls():
    """Check bucket order, the guard and the triangular weight on small grids."""
    checks = 0
    for widths, colors in (((64, 32, 64), 2), ((96, 96), 4), ((128, 256), 8)):
        p = prod(widths)+1
        y = np.arange(p, dtype=np.int64)
        place = 1
        for width in widths:
            low = width//colors
            block = (p-1)//width
            length = block*low
            scale = (p-1)//(place*width)
            radius = block*(low//2-5)
            for color in range(colors):
                t = (scale*y-color*length+scale-1) % p
                active = t < length
                assert np.array_equal(active, (y < p-1) & ((y//place % width)//low == color))
                assert np.array_equal(t[active]//block, y[active]//place % low)
                weights = np.maximum(0, radius-np.abs(t-length//2))
                assert int(weights.sum()) == radius**2
                assert np.all((weights == 0) | ((t//block >= 5) & (t//block < low-5)))
                minima = np.full(low, radius, dtype=np.int64)
                np.minimum.at(minima, t[active]//block, weights[active])
                assert 2*int(minima.sum()) >= (low-12)*radius
                checks += p
            place *= width
    print("Interval and triangle checks", checks)


def native_controls():
    """Enumerate every permitted representation including ties and wrap correction."""
    widths = (64, 32, 64)
    size = prod(widths)
    p = size+1
    shift = sum(prod(widths[:i+1])//2 for i in range(len(widths)))
    limits = [w//2+3*(i == 0) for i, w in enumerate(widths)]
    vectors = np.indices(tuple(2*x+1 for x in limits), dtype=np.int64).reshape(3, -1)
    vectors -= np.array(limits)[:, None]
    places = [prod(widths[:i]) for i in range(len(widths))]
    y = (sum(w*v for w, v in zip(places, vectors, strict=True))+shift) % p
    checked = outside = 0
    for width, place, digits in zip(widths, places, vectors, strict=True):
        low = width//2
        raw = y//place % width
        inside = (y < size) & (raw % low >= 5) & (raw % low < low-5)
        different = raw//low != (digits+width//2)//low
        assert not np.any(inside & different)
        checked += int(inside.sum())
        outside += int(different.sum())
    assert outside > 0
    print("Native vectors, guarded digits, differences beyond guards",
          vectors.shape[1], checked, outside)


def two_digit_controls():
    """Enumerate the field. Check both branches without assuming a Proth target."""
    b = 768
    p = 2*b*b+1
    assert fmpz(p).is_prime()
    t = np.arange(1, p, dtype=np.int64)
    inverse = np.fromiter((pow(i, -1, p) for i in range(1, p)), np.int64, count=p-1)
    assert np.all(t*inverse % p == 1)

    def high_pair(values):
        y = values-1
        return 2*((y % (2*b))//b)+y//(b*b)

    twist = 3*(t*t % p)**2 % p
    a, b_share = t, (3*inverse) % p
    assert np.all(a*b_share % p == 3)
    joint = 4*high_pair(a)+high_pair(b_share)
    assert np.bincount(joint, minlength=16).min() > 0
    words = np.zeros_like(t)
    x = np.ones_like(t)
    for _ in range(3):
        x = x*twist % p
        words = 4*words+high_pair(x)
    counts = np.bincount(words, minlength=64)
    assert len(counts) == 64 and counts.min() > 0
    print("Field, two-share words, three-time twist words, min/max multiplicity",
          p, np.unique(joint).size, len(counts), counts.min(), counts.max())


def actual_proth():
    """Vary only the multiplier of the exponent in a base-three test."""
    size, shift, h, u = 16, 8, 12, 23
    base = u << h
    p = (base**size << shift)+1
    widths = grid.radices(size, base, shift)
    m = 4*gcd(size, shift)
    odd, k = u**size, h*size+shift
    assert p == (odd << k)+1 and odd < 1 << k
    assert fmpz(p).is_prime() and pow(3, (p-1)//2, p) == p-1
    target = sum(v*(base**i << ((i*shift+size-1)//size))
                 for i, v in digit_pair(size, base, shift)) % p
    assert pow(3, (p-1)//m, p) == target
    margin = log2(p)/2-log2(m*odd)-1-size*color_cost(base, 4)
    assert margin > 0

    x = pow(3, odd, p)
    step = pow(x, m, p)
    assert pow(step, (1 << (k-1))//m, p) == p-1
    places = tuple((width, width//2) for width in widths)
    seen = bytearray(1 << size)
    examples = {}
    distinct = 0
    for r in range(1 << 21):
        y = x-1
        code = 0
        for width, cut in places:
            y, digit = divmod(y, width)
            code = 2*code+(digit >= cut)
        if not seen[code]:
            distinct += 1
            seen[code] = 1
            if code in (0, 0xFFFF, 0xAAAA, 0x5555):
                multiplier = 1+m*r
                exact = powmod(3, multiplier*odd, p)
                assert powmod(3, multiplier*((p-1)//m), p) == target
                # Extract directly at each place without repeated division.
                bits = [int(((exact-1)//(base**i << ((i+1)//2))) % width >= cut)
                        for i, (width, cut) in enumerate(places)]
                assert int("".join(map(str, bits)), 2) == code
                examples[f"{code:016b}"] = multiplier
        if r % 4096 == 0 or distinct == len(seen):
            assert powmod(3, (1+m*r)*odd, p) == x
            assert powmod(x, (1 << k)//m, p) == target
        if distinct == len(seen):
            break
        x = x*step % p
    assert all(seen) and r+1 == 833_331
    print("First multipliers by image", sorted(examples.items()))
    print("Proth bits, binary images, variants, last multiplier, four-color margin",
          p.bit_length(), distinct, r+1, 1+m*r, margin.str(10))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    budgets()
    interval_controls()
    native_controls()
    two_digit_controls()
    actual_proth()
    print("CPU seconds", round(process_time()-start, 3))
