"""Shared-dilation moment price, complete twisted cube and short-support controls."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import comb, gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycoset import eta
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest import SCALE, rates
from structure import primes_through
from theta_decode import Field, short_decode


WIDTH = 1 << 22
Z = 2911941266092489
ORDER = (1 << 28)+1
LARGE = 15790321


def tangent(mean, x, pairs):
    return mean*(2-mean)-2*x*x+(4*x-2)*pairs


def moment_controls():
    # Enumerate all distributions on counts 0..5 with denominator eight.
    laws = []
    for sample in combinations_with_replacement(range(6), 8):
        mean = F(sum(sample), 8)
        if not 0 < mean <= 1:
            continue
        pairs = F(sum(comb(k, 2) for k in sample), 8)
        p0, p1, p2 = (F(sample.count(i), 8) for i in range(3))
        success = 2*p0*(p1+p2)+p1*p1
        for i in range(8):
            x = F(i, 32)
            if 50*x <= 14*mean:
                assert success >= tangent(mean, x, pairs)
        laws.append((mean, pairs, success))
    mixed = different = 0
    for a, b in combinations(laws, 2):
        if a[0] != b[0]:
            continue
        x = (a[1]+b[1])/2
        if 50*x > 14*a[0]:
            continue
        assert (a[2]+b[2])/2 >= tangent(a[0], x, x)
        mixed += 1
        different += a[1] != b[1]
    print("Laws", len(laws), "mixtures", mixed, "unequal pair rates", different)


def price():
    targets = list(range(1 << 19, (1 << 20)+1, 32768))
    targets.extend([1376256, 1 << 21, 1 << 22, 1 << 23])
    survival = SCALE
    count = shift = 0
    lo = hi = 1
    passed = False
    for p in primes_through(1 << 23)+[1+(1 << 23)]:
        while p > targets[0]:
            bound = targets.pop(0)
            _, a, b = rates(bound, count, survival)
            mean, x = WIDTH*a, comb(WIDTH, 2)*b*b
            assert WIDTH*b < 1 and 50*x < 14*mean
            extra = F("1.3e-7")*(2*WIDTH)/bound
            debit = F(".002002") if extra < F(".0000019") else F(".002003")
            floor = tangent(mean, x, x)-debit
            assert lo.bit_length() == hi.bit_length()
            bits = lo.bit_length()+shift
            exponent = (109960000-bits)//2
            if bound >= 1 << 20 or not passed:
                print("B", bound, "bits", bits, "e", exponent, "lambda", float(mean),
                      "pair", float(x), "floor", float(floor))
            passed |= floor >= F(1, 2)
            if not targets:
                return
        survival = survival*(p-1)//p
        count += 1
        if p > 3:
            lo *= p
            hi *= p
            trim = max(0, lo.bit_length()-96)
            lo >>= trim
            hi = (hi+(1 << trim)-1) >> trim
            shift += trim


def tag(field, row, i):
    return field.power(Z, 51*(4*i+1)**2+row)


def streamed_tags(field, width):
    # Positive odd roots 1,3,...,2n-1 have successive square gaps 8,16,...
    value = field.power(Z, 51)
    step = ratio = field.power(Z, 51*8)
    for r in range(1, 2*width, 2):
        signed = r if r % 4 == 1 else -r
        position = (signed-1)//4
        yield (0, position), value
        yield (1, position), field.mul(value, Z)
        value = field.mul(value, ratio)
        ratio = field.mul(ratio, step)


def decode_word(field, width, word):
    if not word:
        return ()
    conjugate = field.power(word, 1 << 28)
    if field.mul(word, conjugate) == 1:
        for address, value in streamed_tags(field, width):
            if value == word:
                return (address,)
        return None
    product = field.mul(word, field.inverse(conjugate))
    found = [address for address, value in streamed_tags(field, width)
             if field.mul(value, word ^ value) == product]
    return tuple(sorted(found)) if len(found) == 2 else None


def field_controls(field):
    assert ORDER == 17*LARGE and ORDER % 3 and LARGE > 2*WIDTH
    assert all(LARGE % p for p in primes_through(isqrt(LARGE)))
    assert field.power(Z, ORDER) == 1
    assert all(field.power(Z, r) != 1 for r in (17, LARGE))
    for half, a in enumerate((3, 257, 33, 265, 513), 23):
        order = (1 << half)+1
        b, rem = divmod(order, a)
        assert rem == 0
        u, v = 2*b+a, 2*b-a
        assert 0 < v < u < 2*WIDTH and (u*u-v*v) == 8*order
    indices = (-WIDTH//2, -WIDTH//2+1, -5, -1, 0, 1, 5, WIDTH//2-2, WIDTH//2-1)
    positions = [(row, i) for row in range(2) for i in indices]
    tags = {tag(field, *position): rank for rank, position in enumerate(positions)}
    assert len(tags) == len(positions)
    checks = 0
    for size in range(3):
        for support in combinations(range(len(positions)), size):
            value = 0
            for rank in support:
                value ^= tag(field, *positions[rank])
            assert short_decode(tags, value) == support
            checks += 1
    print("Field", len(tags), "tags", checks, "short supports")
    streamed = dict(streamed_tags(field, 4))
    assert all(tag(field, *address) == v for address, v in streamed.items())
    tested = 0
    for size in range(3):
        for positions in combinations(sorted(streamed), size):
            value = 0
            for position in positions:
                value ^= streamed[position]
            assert decode_word(field, 4, value) == positions
            tested += 1
    print("Streaming", tested, "short supports")


def cube(field, n):
    # X(v)^3 = X(v)*X(v^2), via the actual bilateral Euler expansion for X.
    cap = 3*(2*n+1)**2
    roots = [r*r for r in range(1, isqrt(cap)+1) if gcd(r, 6) == 1]
    alpha = field.power(Z, 17)
    x = {k: field.power(alpha, k) for k in roots}
    out = Counter()
    for i, a in x.items():
        for j, b in x.items():
            if i+2*j <= cap:
                out[i+2*j] ^= field.mul(a, field.mul(b, b))
    out = {k: v for k, v in out.items() if v}
    assert out == {3*r*r: field.power(alpha, 3*r*r) for r in range(1, 2*n+2, 2)}
    return out


def shared_section(field):
    # D=16, F=2, M=5 and k divisible by eight. The two sampled centers
    # have one common low section modulo 8*6*D*F^2.
    base = 96*512**2+79
    v = 96*4
    period = 8*v
    residue = (base-v) % period
    alpha = field.power(Z, 17)
    centers = [base+5*period*i for i in range(5)]
    assert pow(96*base, 2, 5) == 4
    checks = wrong = 0
    for n in (2, 4, 8):
        start = 512//(4*n)
        w = next(u for u in range(start+1, start+11, 2) if u % 5)
        assert (2*n-1)*2*w <= 512 < (2*n+1)*2*w
        prefix = [(a-v*w*w-residue)//period for a in centers]
        for j, first in enumerate(prefix):
            for k, second in enumerate(prefix):
                actual = direct = dropped = 0
                for row, top in enumerate((first, second)):
                    for position in range(n):
                        triangle = position*(position+1)//2
                        index = top-w*w*triangle
                        number = residue+period*index
                        assert number == centers[(j, k)[row]]-v*w*w*(2*position+1)**2
                        if ordinary(number):
                            weight = field.power(alpha, 3+24*triangle)
                            actual ^= field.mul((1, Z)[row], weight)
                        if ordinary(residue+period*(first-w*w*triangle)):
                            dropped ^= field.mul((1, Z)[row], field.power(alpha, 3+24*triangle))
                    for i in range(-n//2, n//2):
                        if eta(centers[(j, k)[row]]-v*w*w*(4*i+1)**2)//4 % 2:
                            direct ^= tag(field, row, i)
                assert actual == direct
                checks += 1
                wrong += dropped != direct
    print("Shared section", checks, "discarded shift errors", wrong)


def rows(field):
    stats = Counter()
    centers = [96*(512**2+i)+79 for i in range(5)]
    for n in (2, 4, 8):
        scale = 32*(512//(2*n)+1)**2
        twisted = cube(field, n)
        for a in centers:
            for b in centers:
                actual = truth = untagged = untwisted = 0
                for row, center in enumerate((a, b)):
                    row_tag = (1, Z)[row]
                    for k, value in twisted.items():
                        residual = center-scale*k
                        if residual > 0 and eta(residual)//4 % 2:
                            actual ^= field.mul(row_tag, value)
                            untagged ^= value
                            untwisted ^= row_tag
                    for i in range(-n//2, n//2):
                        if ordinary(center-3*scale*(4*i+1)**2):
                            truth ^= tag(field, row, i)
                assert truth == actual
                stats["words"] += 1
                stats["equal centers"] += a == b
                stats["missing row tag"] += untagged != truth
                stats["no twist"] += untwisted != truth
    print("Twisted", dict(stats))


if __name__ == "__main__":
    moment_controls()
    field = Field(56)
    field_controls(field)
    rows(field)
    shared_section(field)
    price()
