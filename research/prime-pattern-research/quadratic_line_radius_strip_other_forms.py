"""Low-seed support, two norm planes and finite prime-loss bounds."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_square_budget import (
    HEIGHT, SLOTS, STRIDE_BITS, constants,
)
from quadratic_line_radius_strip_ternary_line import pairs, positive, trial
from structure import primes_through


def finite_bounds():
    constants()
    level = 22_000_000
    # log2(R/W^(3/2)) > 46,030,805.
    assert 2*166_096_405-3*80_043_733 > 2*46_030_805
    omega = 1_077_870
    assert 2*(level+1)**2 < 2**51
    assert 2*level+omega+74-46_030_805 < -900_000
    assert 4*level+74-2*46_030_805 < -900_000
    assert HEIGHT-22-STRIDE_BITS > 200
    eps = F(1, 2**120)
    lower = level*F(".693147")-4
    cap = SLOTS*30*(1+eps)/lower
    assert cap < F("16.51")
    assert F(332_192_811)*(1+eps)/(level-4/F(".693147")) < F("15.1")
    print("Prime hit cap per unit seed fraction", float(cap))
    axis = F("16.51")/27
    fixed = 1-(1-axis/128)**127
    strides = 1-prod(1-axis/2**j for j in range(1, 5))
    generic = F("16.51")*2/81
    assert max(fixed, strides, generic)+eps < F(1, 2)
    assert F("16.51")/34+eps < F(1, 2)
    assert 15*34*12 < 2**13
    print("Axis t=4 fixed and stride, arbitrary t=5 union",
          float(fixed), float(strides), float(generic))


def norm(k, x, y):
    return x*x-k*x*y+y*y


def chi(k, p):
    modulus = 3 if k else 4
    if modulus % p == 0:
        return 0
    return 1 if p % modulus == 1 else -1


def ideal_sums(k):
    units = 6 if k else 4
    values = Counter(norm(k, x, y) for x in range(-23, 24) for y in range(-23, 24))
    terms = {1: F(1)}
    wheel = F(1)
    for p in primes_through(256):
        avoid = F((p-1)*(p-chi(k, p)), p*p)
        if p <= 7:
            wheel *= avoid
        else:
            terms.update({p*d: v*(1/avoid-1) for d, v in terms.items() if p*d <= 256})
    harmonic = denominator = F(0)
    for n in range(1, 257):
        assert values[n] % units == 0
        harmonic += F(values[n], n*units)
        denominator += terms.get(n, 0)
        assert denominator >= wheel*harmonic


def offset(w):
    if w % 7:
        return 1
    base = w*w//49
    return 1+base*pow(base, -1, 49)


def local(k, w, stats):
    c = offset(w)
    primes = [p for p in primes_through(w) if w % p == 0]
    seeds = [(x, y) for x in range(w) for y in range(w) if (norm(k, x, y)-c) % w == 0]
    expected = w*prod(F(p-chi(k, p), p) for p in primes)
    if k and 3 in primes:
        expected *= 2
    assert len(seeds) == expected
    stats["seeds"] += len(seeds)
    gradients = [(2*x-k*y, 2*y-k*x) for x, y in seeds]
    for (x, y), (u, v) in zip(seeds, gradients):
        assert gcd(u, v, w) == 1
        target = (c-norm(k, x, y))//w
        # Count the second lift coordinate by its linear congruence.
        common = gcd(v, w)
        assert sum(common for i in range(w) if (target-u*i) % common == 0) == w
        stats["lifts"] += w
    bound = isqrt(2*w)
    for x in range(-bound, bound+1):
        for y in range(-bound, bound+1):
            if not 0 < norm(k, x, y) <= w:
                continue
            actual = sum((x*u+y*v) % w == 0 for u, v in gradients)
            base = 2**len(primes)*gcd(x, y, w)
            assert actual <= (3 if k else 1)*base
            stats["vectors"] += 1
            stats["need ramified allowance"] += actual > base
    return len(seeds)


def lines(k, t):
    f = 3**t
    seeds = [(x, y) for x in range(f) for y in range(f) if (norm(k, x, y)-1) % f == 0]

    def covered(slope):
        directions = []
        for u, v in ((1, slope), (1-k*slope, -slope)):
            for _ in range(2+k):
                directions.append((u, v))
                u, v = -v, u-k*v
        return sum(any((u*y-v*x) % f == 0 for u, v in directions) for x, y in seeds)

    axes, other = covered(0), covered(3)
    assert len(seeds) == (4+2*k)*3**(t-1) and axes == 4+2*k
    assert other == (axes if t == 1 else 2*axes)
    print("Plane, conductor, all, axis, slope-three orbit", k, f, len(seeds), axes, other)


def toy(a, p):
    w = 3**((a+1)//2)*p
    height, step = 3**(3*a-1), 8*w*w
    c = offset(w)
    c += w*w*((5-c) % 8)
    start = height//2+1+(c-height//2-1) % step
    stats = Counter()
    examples = {}
    for n in range(start, height, step):
        assert n % 49 == 2 and n % (w*w//49) == 1 and n % 8 == 5
        gaussian, eisenstein = positive(n, 4), positive(n, 12)
        assert gaussian % 2 == eisenstein % 2 == pairs(n) % 2
        prime = trial(n)
        assert not prime or gaussian == eisenstein == 1
        stats["labels"] += 1
        stats["different integer counts"] += gaussian != eisenstein
        stats["false"] += gaussian % 2 and not prime
        if not prime:
            continue
        stats["primes"] += 1
        x, y = next((isqrt(n-y*y), y) for y in range(2, isqrt(n)+1, 4)
                    if isqrt(n-y*y)**2 == n-y*y)
        for t in range(1, 4):
            f = 3**t
            axis = x*y % f == 0
            other = any(u % f == 0 for u in (x-3*y, x+3*y, y-3*x, y+3*x))
            stats[f"axis {f}"] += axis
            stats[f"slope-three {f}"] += other
            if not axis:
                examples.setdefault("axis loss", (n, f, x, y))
            if other and (y-3*x) % f and t > 1:
                examples.setdefault("single orientation loss", (n, f, x, y))
    print("Toy", a, p, dict(stats), examples)


def check_euler(size):
    mask = (1 << size)-1
    bits = 1
    for scale in (1, 4, 8):
        for d in range(scale, size, scale):
            bits = (bits ^ (bits << d)) & mask
    for h in range(size):
        n = 24*h+13
        assert ((bits >> h) & 1) == positive(n, 4) % 2 == positive(n, 12) % 2
    print("Euler coefficients and ones", size, bits.bit_count())


if __name__ == "__main__":
    finite_bounds()
    check_euler(4096)
    for plane in (0, 1):
        ideal_sums(plane)
        counts = Counter()
        sizes = [local(plane, w, counts) for w in (3, 9, 21, 27, 63, 105)]
        print("Norm plane", plane, sizes, dict(counts))
        for exponent in range(1, 6):
            lines(plane, exponent)
    toy(5, 7)
    toy(7, 35)
