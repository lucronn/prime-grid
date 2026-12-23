"""Integer checks for the actual positive-pair count on a centered row."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycheck import positive_pairs, raw_row, universal
from structure import primes_through

UNIT = 1 << 96


def up(a, b):
    return (a+b-1)//b


def area_upper():
    steps = 1 << 16
    squares = sum(isqrt(max(2*i*i-steps*steps, 0)) for i in range(steps))
    upper = 1-F(2*squares, steps*steps)
    print("Area upper", upper, float(upper))
    assert upper < F(62330, 100000)
    return upper


def split_primes(lower, upper, small):
    for begin in range(lower, upper, 32768):
        end = min(begin+32768, upper)
        flags = bytearray([1])*(end-begin)
        for p in small:
            if p*p >= end:
                break
            start = max(p*p-begin, -begin % p)
            if start < len(flags):
                flags[start::p] = bytes(1+(len(flags)-1-start)//p)
        for r in (1, 7):
            for i in range((r-begin) % 8, len(flags), 8):
                if flags[i]:
                    yield begin+i


def wheel_bounds():
    area = F(20928507, 33554432)
    clipped = area_upper()
    small = primes_through(isqrt(1 << 23))
    inert = [p for p in small if 3 < p <= 1024 and p % 8 in (3, 5)]
    assert len(inert) == 89
    survival = UNIT
    for p in inert:
        survival = up(survival*(p*p-1), p*p)
    loss = 0
    for w in range(16, 24):
        start = 5 if w == 16 else 1 << (w-1)
        for p in split_primes(start, 1 << w, small):
            sign = 1 if p % 3 == 1 else -1
            survival = up(survival*(p-sign)**2, p*p)
            if w > 16:
                loss += up(UNIT*(p**4-((p-1)*(p-sign))**2), p**4)
        lam = F(loss, UNIT)
        assert lam < F(2, 5)
        correction = lam**9/(factorial(9)*(1-lam))
        volume = F(3141593, 10**6)**2/(6*F(1414213, 10**6))
        price = volume*F(survival, UNIT)*(1+correction)*(1+F(6745555, 10**11))
        full = price*(1+F(15, 1 << 20))+F(1, 1 << 40)
        upper = price*(clipped+F(9, 1 << 20))/area+F(1, 1 << 40)
        assert upper < 1
        print("Wheel", w, "local", float(F(survival, UNIT)), "loss", float(lam),
              "relative error", float(correction), "full and clipped", float(full), float(upper))


def normalized(stats):
    series = universal(512)
    rows = {h: raw_row(series, h) for h in range(1, 256, 2)}
    for h in rows:
        for t in range(1-4*(h//8+1), h//2+1, 4):
            n = h*h-2*t*t
            if 2*abs(t) >= h or n % 16 != 15 or n % 3 != 1:
                continue
            stats["centered"] += 1
            for r, z in positive_pairs(n, 1, 6):
                c = gcd(h, t, z)
                assert r % c == 0
                hh, tt = h//c, t//c
                if tt % 4 == 3:
                    tt = -tt
                terms = rows[hh][tt]
                hits = [item for item in terms if abs(item[0]*item[3]-item[1]*item[2]) == z//c]
                assert len(hits) == 1
                assert abs(hits[0][1]**2+3*hits[0][3]**2-hh) == r//c
                assert (hh*hh-2*tt*tt)*c**2 == n
                stats["primitive copies"] += 1
                stats["scaled"] += c > 1
                stats["other digit"] += c*c % 16 == 9
                stats["other chart"] += hh % 4 == 3
    assert stats["scaled"] > stats["other digit"] > 0


def norm(a, b, f, g):
    h = (b*b+2*a*a+3*g*g+6*f*f)//2
    return 2*(a*b+3*f*g)**2-h*h


def coordinates(u, v, y, w, chart):
    return (u, v-u, -w, y+w) if chart == 0 else (v, u+v, y, y-w)


def invert(a, b, f, g, chart):
    return (a, b+a, g+f, -f) if chart == 0 else (b-a, a, f, f-g)


def transport(stats):
    period = 16
    modulus = 8*period
    for c in (5, 7):
        lam = pow(c if c % 4 == 1 else -c, -1, modulus)
        q = 0 if lam % 8 == 1 else 2
        p = next(r for r in range(1, modulus, 4) if (r*r+3*q*q-lam) % modulus == 0)
        for chart, eps, delta in product(range(2), repeat=3):
            initial = (1, (2*eps-3*q) % 4, 1, (2*delta-q) % 4)
            before, after = set(), set()
            for i, j, k in product(range(period), repeat=3):
                u, v, y = 1+4*i, 2*eps+4*j, 1+4*k
                last = 0
                for bit in range(4):
                    z = coordinates(u, v, y, 2*delta+4*last, chart)
                    last += ((norm(*z)-1)//8+period//2) & (1 << bit)
                a, b, f, g = coordinates(u, v, y, 2*delta+4*last, chart)
                assert (norm(a, b, f, g)-1+4*period) % modulus == 0
                new = (p*a-3*q*f, p*b-3*q*g, q*a+p*f, q*b+p*g)
                out = invert(*new, chart)
                assert all((x-y0) % 4 == 0 for x, y0 in zip(out, initial))
                assert (norm(*new)*c*c-1+4*period) % modulus == 0
                before.add((i, j, k))
                after.add(tuple(((x-y0)//4) % period for x, y0 in zip(out[:3], initial)))
                stats["wrong transport"] += (norm(p*a, p*b, p*f, p*g)*c*c-1+4*period) % modulus != 0
                stats["transport"] += 1
            assert before == after
    assert stats["wrong transport"]


def tails(stats):
    d = [1]*2049
    for p in primes_through(2048):
        for m in range(p, 2049, p):
            e, v = 0, m
            while v % p == 0:
                e += 1
                v //= p
            d[m] *= comb(15+e, e)
    for n in range(1, 2049):
        low = [v for v in range(1, isqrt(n)+1) if n % v == 0]
        tau = 2*len(low)-int(low[-1]**2 == n)
        assert tau*tau <= 4*sum(d[v] for v in low)
        stats["divisor checks"] += 1
    for size in range(1, 15):
        weights = [F(1, 32+i) for i in range(size)]
        poly = [F(1)]
        full = F(1)
        for loss in weights:
            full *= 1-loss
            poly.append(F(0))
            for t in range(len(poly)-1, 0, -1):
                poly[t] -= loss*poly[t-1]
        difference = sum(poly[:9])-full
        assert 0 <= difference <= sum(weights)**9/factorial(9)
        stats["sieve checks"] += 1


if __name__ == "__main__":
    stats = Counter()
    normalized(stats)
    transport(stats)
    tails(stats)
    print(dict(stats))
    wheel_bounds()
