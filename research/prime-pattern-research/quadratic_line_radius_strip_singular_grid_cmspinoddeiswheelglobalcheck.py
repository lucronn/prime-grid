"""Small-box and exact-price checks for the larger two-prime sieve level."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod

import numpy as np

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor, signed_half
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import K, up
from structure import primes_through


def allowed(x, y, d):
    return (x % 4 == 1) & (y % 2 == 0) & ((x*x-2*y*y-1+d) % (2*d) == 0)


def dyadic():
    stats = Counter()
    for depth in range(3, 9):
        d = 1 << depth
        x, y = np.indices((d, d))
        graph = allowed(x, y, d)
        assert graph.sum() == d//2
        denominator = d//np.gcd(np.gcd(x, y), d)
        for a, b, scale in ((1, 0, 1), (3, 1, 3), (5, 2, 15), (1, 3, 21)):
            transform = allowed(9+scale*(a*x+2*b*y), -6+scale*(b*x+a*y), d)
            assert transform.sum() == d//2
            spectrum = np.fft.fft2(transform)/(d//2)
            assert np.max(abs(spectrum)**2*denominator) <= 8+1e-9
            stats["graph modes"] += spectrum.size
            for lo, other, size in ((-3, 2, 3), (0, 0, d//2+1), (1, 3, d+5)):
                u, v = np.arange(lo, lo+size), np.arange(other, other+size+2)
                left = np.bincount(u % d, minlength=d)
                right = np.bincount(v % d, minlength=d)
                expected = left@transform@right
                terms = spectrum*np.conj(np.fft.fft(left)[:, None]*np.fft.fft(right)[None, :])/(2*d)
                assert abs(terms.sum()-expected) < 1e-8
                no_axes = terms[0, 0]+terms[1:, 1:].sum()
                stats["axis omissions"] += int(abs(no_axes-expected) > 1e-8)
                stats["rectangles"] += 1
    print("Dyadic completion", dict(stats))


def multiply(z, w):
    a, b = z
    c, d = w
    return a*c+2*b*d, a*d+b*c


def norm(z):
    return abs(z[0]**2-2*z[1]**2)


def ideal_check():
    stats = Counter()
    for primes in ((7,), (17,), (7, 17), (7, 23)):
        for signs in product((-1, 0, 1), repeat=len(primes)):
            alpha = (1, 0)
            constraints = []
            for p, sign in zip(primes, signs):
                root = next(i for i in range(p) if i*i % p == 2)
                if sign == 0:
                    gen = p, 0
                else:
                    gen = next((a, b) for a in range(-p, p+1) for b in range(1, p+1)
                               if norm((a, b)) == p and (a+b*root*sign) % p == 0)
                alpha = multiply(alpha, gen)
                constraints.extend((p, direction*root) for direction in (1, -1)
                                   if sign in (0, direction))
            m = prod(primes)
            index = prod(p for p, _ in constraints)
            assert m <= index <= m*m and norm(alpha) == index
            # Choose the smallest coefficient height under multiplication by a unit.
            while True:
                choices = (alpha, multiply(alpha, (1, 1)), multiply(alpha, (-1, 1)))
                small = min(choices, key=lambda z: z[0]**2+2*z[1]**2)
                if small == alpha:
                    break
                alpha = small
            a, b = alpha
            assert norm(alpha) == index and a*a+2*b*b <= 4*index
            for x, y in product(range(-9, 10), repeat=2):
                u, v = x-5, y+7
                direct = all((u+rho*v) % p == 0 for p, rho in constraints)
                coords = multiply((u, v), (a, -b))
                assert direct == all(w % index == 0 for w in coords)
                stats["ideal translations"] += 1
            for u, v in product(range(-4, 5), repeat=2):
                if u or v:
                    x, y = multiply(alpha, (u, v))
                    assert norm((x, y)) % m == 0 and max(x*x, y*y)*2 >= m
                    stats["norm lower"] += 1
    for p in (7, 17, 23):
        rho = next(i for i in range(p) if i*i % p == 2)
        for gap in range(p):
            total = 0
            for x, y in product(range(p), repeat=2):
                hits = [any((x+offset+sign*rho*y) % p == 0 for offset in (0, gap))
                        for sign in (-1, 1)]
                union = sum(hits)-int(all(hits))
                true = any((2*y*y-(x+j)**2) % p == 0 for j in (0, gap))
                assert union == true
                stats["omitted intersection"] += sum(hits) != true
                stats["local unions"] += 1
                total += 1-union
            assert total == (p-2+int(gap == 0))**2
    print("Ideal and local checks", dict(stats))


def descent(row, width, ternary):
    step, origin = 1, 0
    if ternary is not None:
        choices = [v for v in range(3) if v != ternary]
        origin = choices[0] if sum(i % 3 == choices[0] for i in row) % 2 else choices[1]
        step = 3
    while step*step <= 8*width*width:
        if sum(i % (2*step) == origin for i in row) % 2 == 0:
            origin += step
        step *= 2
    selected = [i for i in row if i % step == origin]
    assert len(selected) == 1
    return selected[0]


def rank_check(wheel, q):
    # A shorter lower endpoint 1/4 makes each of four slices an exact multiple of 6M.
    stride = 32*wheel
    size = q*stride
    lower = size//4
    uniform = Counter()
    for a, b in product(range(wheel), repeat=2):
        if gcd(2*b*b-a*a, wheel) != 1:
            continue
        for phase in (2, 4):
            y0 = lower+next(i for i in range(6*wheel)
                            if (lower+i) % 6 == phase and (lower+i) % wheel == b)
            for y in range(y0, size, 6*wheel):
                x0 = next(x for x in range(1, 8*wheel, 4) if x % wheel == a and allowed(x, y, 8))
                for lift in range(4):
                    uniform[y, x0+8*wheel*lift] += 1
    direct = {(y, x) for y in range(lower, size, 2) if y % 3
              for x in range(1, stride, 4)
              if allowed(x, y, 8) and gcd(2*y*y-x*x, wheel) == 1}
    assert set(uniform) == direct and max(uniform.values()) == 1
    slices = Counter(4*(y-lower)//(size-lower) for y, x in uniform)
    assert len(slices) == 4 and len(set(slices.values())) == 1
    return len(uniform)


def physical(wheel, q):
    stride = wheel*(32 if wheel == 1 else 16)
    size = q*stride
    d = 8
    series = factor(size//2)
    limit = size**2
    primes = set(primes_through(limit))
    expected = Counter({p: 1+int(9*p < 2*limit) for p in primes
                        if (p+1) % (2*d) == d and p % 3 == 1 and gcd(p, wheel) == 1})
    actual = Counter()
    stats = Counter()
    width = 1 << (q-1).bit_length()
    for y in range(2*up(2809*size, 32768), size, 2):
        if y % 3 == 0:
            continue
        line = coefficients(series, y)[0]
        for x0 in range(1, stride, 4):
            if not allowed(x0, y, d) or gcd(2*y*y-x0*x0, wheel) > 1:
                continue
            stats["starts"] += 1
            bits = []
            for i in range(-2*width, 2*width):
                x = x0+i*stride
                n = 2*y*y-x*x
                bit = multiplicities(x, y, n)[0] if n > 0 and x % 3 else 0
                direct = signed_half(x, y) if n > 0 else 0
                assert direct == line[(x-1)//4] and bit == direct % 2
                if bit:
                    bits.append(i)
                stats["padded cells"] += 1
                stats["negative marks"] += int(i < 0 and bit)
                if x % 3 and n in primes and (
                    abs(x) < y or (3*abs(x) < 4*y and 9*n < 2*limit)
                    or (3*abs(x) > 4*y and 2*abs(x)*16384 > 3*y*16384-2809*size)
                ):
                    actual[n] += 1
            tag = (x0-1)//4
            folded = Counter()
            for e, count in line.items():
                if (e-tag) % (stride//4) == 0:
                    folded[(e-tag)//(stride//4)] += count
            for level in range(width.bit_length()+2):
                period = 1 << level
                left = Counter(i % period for i in bits)
                right = Counter()
                for slot, count in folded.items():
                    right[slot % period] += count
                assert all(left[j] % 2 == right[j] % 2 for j in range(period))
                stats["tree nodes"] += period
            if len(bits) % 2:
                hole = (-x0*pow(stride, -1, 3)) % 3
                for omit in (None, hole):
                    chosen = descent(bits, q, omit)
                    assert chosen in bits
                    stats["decodes"] += 1
            old = sum(n for e, n in line.items() if (4*e+1-x0) % (size//width) == 0)
            stats["wrong spacing"] += old % 2 != len(bits) % 2
    assert actual == expected, (wheel, q, (actual-expected).most_common(4), (expected-actual).most_common(4))
    stats["credited primes"] += len(actual)
    stats["credited occurrences"] += sum(actual.values())
    return stats


def check_price(q, a, b, level, draws, loss):
    # Compute exact wheel products with rational arithmetic, independent of fixed-point pricing.
    wheel = [p for p in primes_through(65536) if p >= 5 and (p <= 1024 or p % 8 in (1, 7))]
    split = [p for p in wheel if p % 8 in (1, 7)]
    inert = [p for p in wheel if p % 8 not in (1, 7)]
    m = prod(wheel)
    assert len(wheel) == 3352 and m.bit_length() == 47693
    assert q*m > (1 << (47693+17))
    s = F(prod(p-1 for p in split), prod(split))**2
    density = s*F(prod(p*p-1 for p in inert), prod(inert)**2)
    scale = 10**24
    lower = int(density*scale)
    ds = F(int(s*scale), scale)
    count = 0
    for k in range(4096):
        bottom = F(q*(a*4096+(b-a)*k), b*4096)
        top = bottom+F(q*(b-a), b*4096)
        def floor_root(x):
            return isqrt(max(0, int(x)))
        def slots(x):
            return 2*((2*max(0, x)+2)//3)
        boundary = floor_root(2*top**2)+1
        inner = floor_root(2*bottom**2-q*q)
        middle = max(int(bottom), floor_root(2*bottom**2-F(2*q*q, 9)))
        last = max(int(4*bottom/3), int((3*bottom-q*F(a, b))/2))
        available = slots(-int(-top//1)-inner)+slots(-int(-4*top//3)-middle)+slots(boundary-last)
        count += available*(slots(boundary)-1)
    assert count == 79757205608398
    gamma = F(6232, 10000)*F(6931, 10000)/2
    pair = 2*(F(1197660572, 10**9)*F(65537, 65536)/(ds*gamma*(level-40)))**2*F(count, 4096)
    pair += F(1, 2**256)
    first = (1-F(1, 2**256))*3*q*(F(11, 9)-F(2, 2**128))
    first /= 2*(1-F(a, b))*F(lower+1, scale)*(2*K+1)*F(693147181, 10**9)
    false = 12*q*F(354, 10**8)/((1-F(a, b))*F(lower, scale)*(2*K-452)*F(693147180, 10**9))
    false += F(1, 2**80)
    def result(n):
        return 1-(1-first+pair)**n-n*false-loss
    assert result(draws-1) < F(1, 2) <= result(draws)
    mean = F(72323*q, 65536)*(1+F(a, b))/(1+F(175, 1024))
    word_bits = next(w for w in range(30, 40) if mean*draws/((1 << w)-1) < loss)
    for n in (draws-1, draws):
        print("Independent", level, n, float(result(n)), word_bits,
              float(mean*n/((1 << word_bits)-1)))
    assert m.bit_length() == 47693 and len(split) == 3263
    print("Scale ratio, mean upper", float(F(m*q, 2**(47693+18))), float(mean))


if __name__ == "__main__":
    dyadic()
    ideal_check()
    aggregate = Counter()
    for wheel, q in product((1, 5), (3, 5, 6, 7)):
        aggregate.update(physical(wheel, q))
    print("Physical", dict(aggregate))
    print("Ranks", sum(rank_check(m, q) for m, q in product((1, 5, 7), (3, 5, 6, 7))))
    check_price(176000, 2809, 16384, 82820000, 151, F(2, 1000))
    check_price(176000, 2809, 16384, 82820000, 150, F(5, 10000))
    check_price(176000, 2809, 16384, 82800000, 151, F(5, 10000))
    check_price(176000, 2809, 16384, 82800000, 151, F(2, 1000))
