"""Miniature scalar contractions for the wheel-filtered radius word."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt
from sys import argv

from flint import arb, ctx, fmpz

from pell import floor_sum
from quadratic_line_middle import divisors
from quadratic_line_radius import X_BITS
from quadratic_line_radius_boxes import in_box
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_orientation import selected
from quadratic_line_radius_ternary import admitted, first_power
from quadratic_line_radius_wheel_trace import POWER, toy_conductor


@cache
def prefix(p):
    values = [0]
    for i in range(p):
        values.append(values[-1] ^ (pow(i, (p-1)//2, p) == p-1))
    return values


def local_bit(start, step, length, p):
    """Nonresidue parity on a finite progression, with zero assigned bit zero."""
    table = prefix(p)
    step %= p
    if not step:
        j = start % p
        return (length % 2)*(table[j+1] ^ table[j])
    j = start*pow(step, -1, p) % p
    cycles, end = divmod(j+length, p)
    parity = table[j] ^ table[end] ^ (cycles % 2)*table[p]
    zeros = (j+length-1)//p-(j-1)//p
    return parity ^ ((length-zeros) % 2)*(table[step+1] ^ table[step])


def masked(line, fixed, primes):
    d, e, p, q, count = line
    # In a fixed chart both orientations occur. Intersect with d < e.
    lo, hi = 0, count
    if fixed:
        if p > q:
            hi = min(hi, (e-d-1)//(p-q)+1)
        elif p < q:
            lo = max(lo, (d-e)//(q-p)+1)
        elif d >= e:
            return 0
    if lo >= hi:
        return 0
    result = (hi-lo) % 2
    for ell in primes:
        result ^= local_bit(d+p*lo, p, hi-lo, ell)
        result ^= local_bit(e+q*lo, q, hi-lo, ell)
    return result


def folded(line, n, h, fixed, primes, stats):
    """Descend just the quadratic digits left on a miniature line segment."""
    d, e, p, q, count = line
    common = gcd(h, d*e-n, d*q+e*p, p*q)
    if common == h:
        stats["terminal progressions"] += 1
        return masked(line, fixed, primes)
    result = 0
    for i in range(min(count, 3)):
        first, second = d+p*i, e+q*i
        if (first*second-n) % (3*common) == 0:
            part = first, second, 3*p, 3*q, (count+2-i)//3
            result ^= folded(part, n, h, fixed, primes, stats)
    return result


def affine_segment(d, e, step, width, height, n, modulus, stats):
    """Two floor sums count an affine chart. Select only its first two ranks."""
    inverse = pow(d, -1, modulus)
    slope = -e*inverse % modulus
    start = (n-d*e)//step*inverse % modulus
    assert (n-d*e) % step == 0 and width > 0 and height > 0

    def length(limit):
        stats["floor sums"] += 2
        return (floor_sum(limit, modulus, slope, start)
                - floor_sum(limit, modulus, slope, start-height))

    def position(rank):
        lo, hi = 0, width
        while hi-lo > 1:
            mid = (lo+hi)//2
            if length(mid) > rank:
                hi = mid
            else:
                lo = mid
        j = (slope*lo+start) % modulus+(rank-length(lo))*modulus
        return lo, j

    count = length(width)
    if not count:
        return None
    i, j = position(0)
    p = q = 0
    if count > 1:
        k, l = position(1)
        p, q = k-i, l-j
        assert 0 <= i+p*(count-1) < width and 0 <= j+q*(count-1) < height
    stats["coarse segments"] += 1
    stats["long segments"] += count > 2
    stats["largest segment"] = max(stats["largest segment"], count)
    return d+step*i, e+step*j, step*p, step*q, count


def rectangles(a, trim):
    for j in range(2*a):
        low, end = 2**j, 2**(2*a-j)
        if not trim:
            yield low, 2*low, end
        else:
            mid = (23*low+15)//16
            yield low, mid, end
            yield mid, 2*low, (23*end+31)//32


def chart_word(n, a, m, h, trim, primes, stats):
    modulus = min(m, h//m)
    step = 8*m
    assert step**2*modulus > 4**a
    rectangles_here = list(rectangles(a, trim))
    word = early = 0
    fixed_count = 0
    for v in range(1, m):
        if not v % 3:
            continue
        w = n*pow(v, -1, m) % m
        if v > w:
            continue
        fixed = v == w
        fixed_count += fixed
        stats["exchange orbits"] += 1
        for sign in (1, -1):
            d0 = v+m*((sign-v)*m % 8)
            e = w+m*((sign-w)*m % 8)
            for low, high, end in rectangles_here:
                d = low+(d0-low) % step
                if d >= high or e >= end:
                    continue
                line = affine_segment(d, e, step, (high-1-d)//step+1, (end-1-e)//step+1,
                                      n, modulus, stats)
                if line is None:
                    continue
                word ^= folded(line, n, h, fixed, primes, stats) << v
                early ^= masked(line, fixed, primes) << v
    assert fixed_count == 2*(n % 3 == 1)
    stats["early bit failures"] += (word ^ early).bit_count() % 2
    return word


def selected_word(n, a, m, h, trim, wheel, stats):
    """Compare with the original selector on all covered integer offsets."""
    selected_charts = third = 0
    for k in range(-((n-1)//(8*h)), (2*4**a-1-n)//(8*h)+1):
        product_value = n+8*h*k
        for d in divisors(product_value):
            e = product_value//d
            if d % 8 not in (1, 7) or d % 8 != e % 8:
                continue
            if not (admitted if trim else in_box)(d, e, a):
                continue
            left, right = int(fmpz(d).jacobi(wheel)), int(fmpz(e).jacobi(wheel))
            assert left*right == (1 if k == 0 else -1)
            if selected(d) and left == right:
                selected_charts ^= 1 << min(d % m, e % m)
            third ^= ((left < 0) ^ (d % 3 == 2))*(1, 2, 3)[8*k % 3]
            stats["alias terms"] += k != 0
    answer = len(divisors(n))//2 % 2
    assert selected_charts.bit_count() % 2 == answer
    if n % 3 == 2:
        assert third == answer
    else:
        stats["wrong third branch"] += third != answer
    return selected_charts


def miniature():
    decoder = Decoder(3)
    stats = Counter()
    for a in (9, 11, 13, 17):
        x = 2**a
        h = first_power(x*x)//9
        wheel = toy_conductor(a, 8*h)
        assert wheel
        primes = [int(p) for p, _ in fmpz(wheel).factor()]
        m = 3
        while 64*m**3 <= x*x:
            m *= 3
        scales = [m]
        if a <= 11:
            scales.append(first_power(isqrt(h-1)))
        print("Height, wheel, chart scales", a, wheel, scales)
        for u in (1, 3, 5):
            last = min(5, isqrt(x-2)//(wheel*u))
            if not last:
                continue
            labels = [(x-1)**2-x*(wheel*u*t)**2 for t in range(1, last+1, 2)]
            expected = decoder.encode(i for i, n in enumerate(labels)
                                      if len(divisors(n))//2 % 2)
            for level, trim in product(scales, (False, True)):
                tagged = 0
                for i, n in enumerate(labels):
                    word = chart_word(n, a, level, h, trim, primes, stats)
                    assert word == selected_word(n, a, level, h, trim, wheel, stats)
                    tagged ^= decoder.tags[i]*(word.bit_count() % 2)
                    stats["chart comparisons"] += 1
                assert tagged == expected
                stats["word comparisons"] += 1
    print("Chart replay", dict(stats))
    assert stats["early bit failures"] and stats["long segments"]


def controls():
    stats = Counter()
    for m in (3, 9, 27):
        units = [i for i in range(m) if i % 3]
        assert {pow(2, j, m) for j in range(len(units))} == set(units)
        for n in (1, 2):
            graph = {(v, n*pow(v, -1, m) % m) for v in units}
            shifts = {(b, c) for b, c in product(range(m), repeat=2)
                      if all(((d+b) % m, (e+c) % m) in graph for d, e in graph)}
            expected = {(b, -n*b % m) for b in range(0, m, m//3)} if m > 3 else {(0, 0)}
            assert shifts == expected
            stats["graphs"] += 1
            for d, e in product(units, repeat=2):
                hits = sum((n*d+e*v*v-2*n*v) % m == 0 for v in range(m))
                assert hits % 2 == ((d*e-n) % m == 0)
                stats["affine identities"] += 1
    for ell in (7, 17, 23):
        for d, step in product(range(ell), repeat=2):
            length = ell+3
            direct = sum(fmpz(d+step*i).jacobi(ell) < 0 for i in range(length))
            assert direct % 2 == local_bit(d, step, length, ell)
            stats["local prefixes"] += 1
    for p, q, h in product((0, 1, 3, 9), (0, 2, 3, 9), (3, 9, 27, 81)):
        for n in range(1, h, 3):
            line = 1, 1, p, q, 17
            direct = sum(((1+p*i)*(1+q*i)-n) % h == 0 for i in range(17))
            assert folded(line, n, h, False, (), stats) == direct % 2
            stats["quadratic tails"] += 1
    mirrored = 1, 73, 72, -72, 2
    assert masked(mirrored, True, ()) == 1 and masked(mirrored, False, ()) == 0
    d, e = 31, 190079
    n = d*e-8*3**12
    assert 0 < n < 4**11 and n % 7 == 2047**2 % 7 and n % 8 == 1
    assert selected(d) and in_box(d, e, 11) and not admitted(d, e, 11)
    assert masked((d, e, 0, 0, 1), False, (7,)) == 0
    # One fewer ternary digit on the first miniature height.
    n = 511**2-512*17**2
    points = [(577+72*i, 41+72*j) for i, j in ((0, 1), (1, 5), (2, 0))]
    assert all((d*e-n) % 81 == 0 and 512 <= d < 1024 and 0 < e < 512 for d, e in points)
    (x, y), (u, v), (r, s) = points
    assert (u-x)*(s-y) != (r-x)*(v-y)
    print("Independent small controls", dict(stats))


def costs():
    with ctx.workprec(128):
        rho = arb(3).log()/arb(2).log()
        r = int(((2*X_BITS-6)/(3*rho)).ceil().unique_fmpz())
        assert 6+3*(r-1)*rho < 2*X_BITS < 6+3*r*rho
        print("Chart exponent and log2 minimum orbit count", r, ((r-1)*rho).str(18))
        for drop in (3, 7):
            height = POWER-1-drop
            assert 2*r < height
            print("Drop, quadratic digits, log2 half-height count",
                  drop, height-2*r, (((height+1)//2-1)*rho).str(18))


def mixed_replay():
    """Use all the low-word precision in the same affine floor sums."""
    stats = Counter()
    for a in (9, 11, 13):
        x = 2**a
        h = first_power(x*x)//9
        wheel = toy_conductor(a, 8*h)
        primes = [int(p) for p, _ in fmpz(wheel).factor()]
        for t in range(1, min(3, isqrt(x-2)//wheel)+1, 2):
            n = (x-1)**2-x*(wheel*t)**2
            for p, trim in product(range(3, 8), (False, True)):
                size = 3*2**p
                while size**3 <= x*x:
                    size *= 3
                assert h % (size >> p)**2 == 0
                word = orbits = 0
                for v in range(1, size):
                    if v % 8 not in (1, 7) or not v % 3:
                        continue
                    w = n*pow(v, -1, size) % size
                    if v > w:
                        continue
                    orbits += 1
                    for low, high, end in rectangles(a, trim):
                        d = low+(v-low) % size
                        if d >= high or w >= end:
                            continue
                        line = affine_segment(d, w, size, (high-1-d)//size+1,
                                              (end-1-w)//size+1, n, size, stats)
                        if line:
                            # All the miniature intervals have at most three offsets.
                            assert 2*x*x < 64*h
                            bit = folded(line, n, h, v == w, (), stats)
                            assert bit == folded(line, n, h, v == w, primes, stats)
                            word ^= bit << v
                assert orbits == size//12+(2 if p == 3 else 4)*(n % 3 == 1)
                assert word == selected_word(n, a, size, h, trim, wheel, stats)
                stats["mixed comparisons"] += 1
    assert (31*190079-(31*190079-8*3**12)) % 64
    print("Mixed replay", dict(stats))
    for left, right in ((9, 18), (729, 1049)):
        counts = [sum(k != 0 and 8*k % 4**p == 0 for k in range(-left, right+1))
                  for p in range(3, 8)]
        assert counts == ([3, 0, 0, 0, 0] if left == 9 else [222, 54, 13, 3, 0])
        print("Surviving nonzero offsets", counts)
    with ctx.workprec(128):
        rho = arb(3).log()/arb(2).log()
        bound = 2*arb(X_BITS)/3
        best = None
        for p in range(3, 513):
            r = int(((bound-p)/rho).ceil().unique_fmpz())
            assert p+(r-1)*rho < bound < p+r*rho
            ratio = (arb(2).log()*(p+r*rho-bound)).exp()
            if best is None or ratio < best[0]:
                best = ratio, p, r
            if p in (3, 16, 64, 128, 512):
                print("Max p, best p and r, ratio", p, best[1], best[2], best[0].str(15))


if __name__ == "__main__":
    ctx.threads = 1
    if argv[1:] == ["--mixed"]:
        mixed_replay()
    else:
        controls()
        miniature()
        costs()
