"""Local wheel sections, finite conic counts and cyclic parity controls."""

from collections import Counter, defaultdict
from math import gcd

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import multiplicities
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up
from structure import primes_through


def character(value, p):
    residue = pow(value, (p-1)//2, p)
    assert residue
    return 1 if residue == 1 else -1


def components(p):
    return (p, p) if p % 8 in (1, 7) else (p*p,)


def local(q, p, sign):
    def chi(n):
        return 1 if q == p*p else character(n, p)

    solutions = q-chi(-3)
    endpoints = 2*int(sign == 1)+2*int(sign == chi(3))
    assert (solutions+endpoints) % 4 == 0
    return solutions, (solutions+endpoints)//4


def predict(primes, x, y):
    pairs = sections = 1
    # c=2(1+sqrt(2))(x+y sqrt(2)).
    a, b = 2*(x+2*y), 2*(x+y)
    for p in primes:
        fields = components(p)
        if len(fields) == 1:
            signs = [character(a*a-2*b*b, p)]
        else:
            signs = [character(a+b*t, p) for t in range(p) if t*t % p == 2]
        for q, sign in zip(fields, signs, strict=True):
            count, distinct = local(q, p, sign)
            pairs *= count
            sections *= distinct
    return pairs, sections


def conics(modulus, primes):
    squares = Counter()
    for a in range(modulus):
        for b in range(modulus):
            l = (a*a+b*b) % modulus
            w = (b*b+2*a*b-a*a) % modulus
            squares[l, w] += 1
    inverse = pow(3, -1, modulus)
    stats = Counter()
    for x in range(modulus):
        for y in range(modulus):
            if gcd(2*y*y-x*x, modulus) != 1:
                continue
            pairs = sections = 0
            for (l, w), count in squares.items():
                right = squares[(2*y-l)*inverse % modulus, (w-2*x)*inverse % modulus]
                pairs += count*right
                sections += int(right > 0)
            assert predict(primes, x, y) == (pairs, sections)
            stats["targets"] += 1
            fields = sum(len(components(p)) for p in primes)
            stats["plain division"] += pairs != (4**fields)*sections
    print("Wheel", modulus, dict(stats))
    return stats


def production():
    wheel = [p for p in primes_through(65536) if p >= 5 and (p <= 1024 or p%8 in (1, 7))]
    raw = low = high = 1
    fields = 0
    for p in wheel:
        for q in components(p):
            count, least = local(q, p, -1)
            _, most = local(q, p, 1)
            raw *= count
            low *= least
            high *= most
            fields += 1
    assert low < high < raw
    print("Wheel count, fields, bit lengths of raw / minimum / maximum",
          len(wheel), fields, raw.bit_length(), low.bit_length(), high.bit_length())


def levels(values, width):
    """Full binary lifting tree including zero nodes, most refined level first."""
    tree = []
    while width:
        row = [0]*width
        for i in values:
            row[i % width] ^= 1
        tree.extend(row)
        width //= 2
    return tree


def check(wheel, k, d, s):
    size, q = wheel << k, 1 << s
    stride = size//q
    series = factor(size//2-1)
    sections = defaultdict(lambda: defaultdict(list))
    for degree, terms in series.items():
        for address, _ in terms:
            sections[degree % wheel, address % wheel][degree].append(address)
    inverse = pow(3, -1, wheel)
    stats = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if not y % 3:
            continue
        alpha = y//2-1
        line, wrong, _ = coefficients(series, y)
        for x0 in range(1, stride, 4):
            n = 2*y*y-x0*x0
            if (n+1) % (2 << d) != 1 << d or gcd(n, wheel) != 1:
                continue
            beta = (x0-1)//4
            actual = []
            for (l, w), left in sections.items():
                key = ((alpha-l)*inverse % wheel, (w-beta)*inverse % wheel)
                right = sections.get(key)
                if not right:
                    continue
                for degree, values in left.items():
                    other, remainder = divmod(alpha-degree, 3)
                    if remainder:
                        continue
                    for v in values:
                        for t in right.get(other, ()):
                            gap = v-3*t-beta
                            assert gap % wheel == 0
                            if gap % (stride//(4*wheel)) == 0:
                                actual.append(gap//(stride//4))
            direct = []
            for i in range(-2*q, 2*q):
                x = x0+i*stride
                n = 2*y*y-x*x
                if n > 0 and x % 3 and multiplicities(x, y, n)[0]:
                    direct.append(i)
            expected = levels(direct, 4*q)
            assert levels(actual, 4*q) == expected
            stats["starts"] += 1
            stats["nodes"] += len(expected)
            if expected[-1]:
                stats["odd roots"] += 1
            for name, counts, step in (("no wheel", line, stride//(4*wheel)),
                                       ("wrong sign", wrong, stride//4)):
                observed = [(v-beta)//step for v, c in counts.items()
                            if c % 2 and (v-beta) % step == 0]
                if name == "no wheel":
                    # Without the odd projection the retained index is M*i.
                    inverse_index = pow(wheel, -1, 4*q)
                    observed = [i*inverse_index for i in observed]
                stats[name] += levels(observed, 4*q) != expected
    assert stats["no wheel"] and stats["wrong sign"]
    print("Root and child checks", (wheel, k, d, s), dict(stats))


def box(a, b):
    return a*a+b*b, b*b+2*a*b-a*a


def exponents(a, b):
    radius, address = box(a, b)
    return (radius-1)//4, (address+1)//8


def witnesses(wheel, h):
    from math import asin, cos, pi, sin, sqrt

    length = wheel << h
    period = 4*length
    k = 2*(h+wheel.bit_length()+25)-wheel.bit_length()
    size = wheel << k
    stride = size >> 16
    minima = {}
    for a in range(1-period//2, period//2, 4):
        for b in range(-period//2, period//2, 2):
            u, v = exponents(a, b)
            key = u % length, v % length
            if key not in minima or u < minima[key][0]:
                minima[key] = (u, [])
            if u == minima[key][0]:
                minima[key][1].append((v, a, b))

    def nearby(data, radius, address):
        theta = (pi/4+asin(address/(sqrt(2)*radius)))/2
        _, a, b = data[1][0]
        a += period*round((sqrt(radius)*cos(theta)-a)/period)
        b += period*round((sqrt(radius)*sin(theta)-b)/period)
        assert a % 4 == 1 and b % 2 == 0
        return box(a, b)

    odd = {(u % wheel, v % wheel) for u, v in minima}
    dyadic = [(u, v) for u in range(1 << h) for v in range(1 << h)]
    inverse = pow(3, -1, length)
    tests = 0
    for pos in (3, 5):
        y = size//pos
        while y % 2 or y % 3 == 0:
            y += 1
        x = 1+4*(stride//(4*pos))
        while (2*y*y-x*x+1) % 16 != 8 or gcd(2*y*y-x*x, wheel) > 1 or x % 3 == 0:
            x += 4
        assert 0 < x < stride and 175*size <= 1024*y < 1024*size
        alpha, beta = y//2-1, (x-1)//4
        matches = sorted((u, v) for u, v in odd
                         if ((alpha-u)*inverse % wheel, (v-beta)*inverse % wheel) in odd)
        assert matches
        for i, (u, v) in enumerate(matches):
            for du, dv in (dyadic if i == 0 else [dyadic[i % len(dyadic)]]):
                j, t = u+du*wheel, v+dv*wheel
                first = minima[j, t]
                second = minima[(alpha-j)*inverse % length, (t-beta)*inverse % length]
                assert first[0]+3*second[0] <= alpha
                product = Counter(a-3*b for a, _, _ in first[1] for b, _, _ in second[1])
                support = [a for a, count in product.items() if count % 2]
                assert support and len({a % (stride//4) for a in support}) == len(support)
                target = y-(1 << (k+wheel.bit_length()-19))
                l1, w1 = nearby(first, target, x)
                l2, w2 = nearby(second, target/3, -x/3)
                actual_y, actual_x = (l1+3*l2)//2, (w1-3*w2)//2
                assert (actual_y-y) % (2*length) == 0 and (actual_x-x) % (4*length) == 0
                assert 0 < y-actual_y < stride and abs(actual_x-x) < stride
                tests += 1
    print("Leading products and real witnesses", wheel, h, tests)


if __name__ == "__main__":
    for wheel in (5, 7, 35):
        for h in (1, 2):
            witnesses(wheel, h)
    total = Counter()
    for prime in (5, 7, 11, 13, 17, 19):
        total.update(conics(prime, [prime]))
    total.update(conics(35, [5, 7]))
    assert total["plain division"]
    print("All local controls", dict(total))
    production()
    for args in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        check(*args)
