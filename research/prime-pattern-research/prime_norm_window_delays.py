"""Paired real shells, delayed finite differences and a two-strip decoder."""

from collections import Counter
from itertools import product
from math import cos, gcd, isqrt, log, pi, sin, sqrt
from random import Random

from prime_norm_window_floors import strip_line
from prime_norm_window_joint import even_root
from prime_norm_window_radix import roots
from prime_norm_window_secant_lines import dyadic_line
from prime_norm_window_strips import R, b, f


def hits_on_line(a, linear, constant, count, modulus, stats):
    """Roots of a*j^2+linear*j+constant = 0 mod modulus on [0,count)."""
    assert count > 0 and a > 0
    if count == 1:
        return [0] if constant % modulus == 0 else []
    width = a*(count-1)**2
    assert width*(count-1) < modulus
    length, first, residual, step, change = strip_line(-constant, -linear, modulus, count, width+1)
    stats["second strips"] += 1
    stats["second points"] += length
    if not length:
        return []
    if length == 1:
        return [first] if a*first**2 == residual else []
    stats["second lines"] += 1
    lead = a*step**2
    middle = 2*a*first*step-change
    disc = middle**2-4*lead*(a*first**2-residual)
    if disc < 0:
        return []
    radius = isqrt(disc)
    if radius**2 != disc:
        return []
    return sorted(first+step*(numerator//(2*lead))
                  for numerator in {-middle-radius, -middle+radius}
                  if 0 <= numerator < 2*lead*length and numerator % (2*lead) == 0)


def chart(scale, target, stride, n, base, spacing, height, sign, stats):
    """All signed sites on a supplied lifted interval; sign zero folds both branches."""
    square = spacing**2
    assert (sign in (-1, 1) or (sign == 0 and spacing == 1))
    assert scale//128 <= base <= base+spacing*(height-1) < scale//64
    assert 3636*scale**2 <= (target << 18) and ((target+n*stride) << 18) <= 3648*scale**2
    assert stride % square == 0 and height >= spacing
    assert 1024*height**3 <= scale and 128*height*n*stride <= scale*square
    assert 32*square*height**3 <= stride
    origin = even_root(target-b(base), square)//2 if spacing > 1 else 0
    slope = -spacing*(18*base-2)*pow(4*origin+1, -1, square) % square
    units = 64*height

    def endpoint(j):
        disc = 1+8*(target-b(base+spacing*j))
        root = isqrt(units**2*disc)
        if sign == 0:
            return (root-units)//2
        return (root-units*sign*(1+4*(origin+slope*j)))//(4*square)

    left, right = endpoint(0), endpoint(height)
    den, intercept, gradient = units*height, height*left, right-left
    width = 8*height
    count, j, residue, dj, dr = strip_line(intercept+width, gradient, den, height, width+1)
    stats["supplied"] += 1
    stats["envelope"] += count
    stats["max line"] = max(stats["max line"], count)
    if not count:
        return []
    y = (intercept+width+gradient*j-residue)//den
    dy = (gradient*dj-dr)//den
    v, dv = base+spacing*j, spacing*dj
    if sign:
        u, du = origin+slope*j+sign*square*y, slope*dj+sign*square*dy
        a = 2*du*du+9*dv*dv
        linear = (4*u+1)*du+(18*v-2)*dv
        constant = f(u)+b(v)-target
        modulus = stride
    else:
        u, du = y, dy
        a = du*du+18*dv*dv
        linear = (2*u+1)*du+(36*v-4)*dv
        constant = u*(u+1)+2*(b(v)-target)
        modulus = 2*stride
    if count == 1:
        choices = [0] if constant % modulus == 0 else []
    else:
        assert abs(du) <= 3*dv
        choices = hits_on_line(a, linear, constant, count, modulus, stats)
    sites = []
    for z in choices:
        rank = (a*z*z+linear*z+constant)//modulus
        if not 0 <= rank < n:
            stats["exterior"] += 1
            continue
        x, w = u+du*z, v+dv*z
        if sign == 0:
            x = x//2 if x % 2 == 0 else -(x+1)//2
        assert f(x)+b(w) == target+rank*stride
        sites.append((x, w, rank))
    return sites


def direct(base, spacing, height, target, stride, n):
    found = []
    for j in range(height):
        v = base+spacing*j
        for i in range(n):
            value = target+i*stride-b(v)
            lo, hi = roots(f, value)
            for x in (lo, hi):
                if f(x) == value:
                    found.append((x, v, i))
    return sorted(found)


def decoder_checks():
    stats = Counter()
    rng = Random(272)

    def check(scale, target, stride, n, base, spacing, height):
        expected = direct(base, spacing, height, target, stride, n)
        signed = [point for sign in (-1, 1)
                  for point in chart(scale, target, stride, n, base, spacing, height, sign, stats)]
        assert sorted(signed) == expected
        if spacing == 1:
            assert sorted(chart(scale, target, stride, n, base, 1, height, 0, stats)) == expected
            stats["folded"] += 1
        stats["cases"] += 1
        stats["exact"] += len(expected)
        stats["multiple"] += len(expected) >= 2
        stats["negative"] += sum(x < 0 for x, _, _ in expected)
        stats["upper rank"] += sum(i+1 == n for _, _, i in expected)
        for mask in (0, (1 << n)-1, 1, 1 << (n-1), rng.randrange(1 << n)):
            assert (sum((mask >> i) & 1 for _, _, i in expected) % 2 ==
                    sum((mask >> i) & 1 for _, _, i in signed) % 2)
            stats["masks"] += 1

    for power, shift in ((3, 0), (5, 0), (6, 3), (7, 5), (8, 8)):
        h, spacing = 1 << power, 1 << shift
        n, scale = 8, 1 << (17+4*power)
        stride = 40*h**3*spacing**2
        for trial in range(48):
            base = rng.randrange(scale//128, scale//64-h*spacing)
            v = base+spacing*rng.choice((0, h-1, rng.randrange(h)))
            target = scale**2//72
            if trial % 4:
                x = roots(f, target-b(v))[trial % 2]
                target = f(x)+b(v)-rng.choice((0, n-1, rng.randrange(n)))*stride
            check(scale, target, stride, n, base, spacing, h)
        if spacing in (8, 32):
            for residue in range(spacing):
                base = scale//64-h*spacing+residue
                v = base+spacing*(h-1)
                x = roots(f, scale**2//72-b(v))[residue % 2]
                target = f(x)+b(v)-(n-1)*stride
                check(scale, target, stride, n, base, spacing, h)
                stats["last blocks"] += 1
    # A genuine short line with two different rank hits, plus an exterior hit.
    scale, h, stride = 1 << 36, 16, 163846
    v = isqrt(scale*scale//(72*171))
    x = (72*v+142-stride)//8
    assert f(x-2)+b(v+4)-f(x)-b(v) == stride
    for offset in (0, -stride, stride, -7*stride):
        check(scale, f(x)+b(v)+offset, stride, 8, v, 1, h)
    assert all(stats[k] for k in ("multiple", "negative", "exterior", "second lines", "upper rank"))
    print("two strips", dict(stats))


def line_checks():
    stats = Counter()
    rng = Random(288)
    for bits in (14, 19, 28):
        for _ in range(200):
            dx, dv = rng.randrange(-4, 5), rng.randrange(1, 5)
            if gcd(dx, dv) != 1:
                continue
            x, v = rng.randrange(-5000, 5000), rng.randrange(-5000, 5000)
            a = 2*dx*dx+9*dv*dv
            linear = dx*(4*x+1)+dv*(18*v-2)
            size = 2
            while a*size**3 < 1 << bits and size < 64:
                size += 1
            j = rng.choice((0, size-1, rng.randrange(size)))
            target = f(x+dx*j)+b(v+dv*j) + rng.randrange(2)*(45 << bits)
            constant = f(x)+b(v)-target
            for factor in (1, 45):
                modulus = factor << bits
                exact = [k for k in range(size)
                         if (f(x+dx*k)+b(v+dv*k)-target) % modulus == 0]
                assert hits_on_line(a, linear, constant, size, modulus, stats) == exact
                stats["lost carry"] += [k for k in range(size) if a*k*k == -linear*k-constant] != exact
                stats["omitted edge"] += j == size-1
                if factor == 1:
                    assert sorted(dyadic_line(x, v, dx, dv, target, bits, 0, size)) == exact
                    stats["dyadic"] += 1
    for m in range(2, 26):
        exact = [k for k in range(2*m+1) if k*k % m == 0]
        assert len(exact) > 2
        stats["overfill"] += 1
    assert stats["lost carry"] and stats["omitted edge"]
    print("line controls", dict(stats))


def paired_rows(scale, levels, stride, n):
    start, stop = scale//128, scale//64
    table = {}
    for s in levels:
        for i, shift in product(range(n), (0, 1)):
            low = s+i*stride+shift
            bits = []
            for v in range(start, stop):
                threshold = low-b(v)
                lo, hi = roots(f, threshold-1)
                top = roots(f, threshold-1+stride)
                count = top[1]-top[0]-hi+lo
                assert 0 <= count <= 1
                j = (isqrt(1+8*(threshold-1))-1)//2+1
                assert (threshold <= j*(j+1)//2 < threshold+stride) == count
                bits.append(count)
            table[s, i, shift] = bits
    return table


def transformed(bits, sign, delay):
    return [bits[(sign*j+delay) % len(bits)] for j in range(len(bits))]


def delay_checks():
    stats = Counter()
    rng = Random(272)
    for scale, divisor in ((1 << 15, 4096), (1 << 17, 4096), (1 << 17, 256)):
        stride, n = scale//divisor, 8
        base = scale**2//72
        v0 = scale//128+1
        x = roots(f, base-b(v0))[1]
        base = f(x)+b(v0)-3*stride
        levels = [base, base+scale**2//2**18]
        table = paired_rows(scale, levels, stride, n)
        size = scale//128
        for s in levels:
            exact = direct(size, 1, size, s, stride, n)
            for mask in (0, 3, 12, 85, 240, 255):
                edge, weight = [0]*size, 0
                for i in range(n):
                    weight ^= (mask >> i) & 1
                    if weight:
                        edge = [u ^ v ^ w for u, v, w in
                                zip(edge, table[s, i, 0], table[s, i, 1])]
                assert not weight
                selected = [0]*size
                for _, v, i in exact:
                    selected[v-size] ^= (mask >> i) & 1
                assert edge == selected
                stats["aligned"] += 1
                for sign, delay in product((-1, 1), (0, 1, size//2, size-1)):
                    shifted = transformed(edge, sign, delay)
                    assert sum(shifted) == sum(edge)
                    stats["reindexed"] += 1
                # Reflection about the origin has a different wrap from list reversal.
                stats["wrong reflection"] += transformed(edge, -1, 0) != edge[::-1]
            source = table[s, 0, 0]
            stats["identical hits"] += sum(source)
            for other in levels:
                for sign, step in product((-1, 1), (0, 1, 2, 13, size//2, size-1)):
                    raw = table[other, 0, 0]
                    other_row = transformed(raw, sign, step)
                    total = sum(x*y for x, y in zip(source, other_row))
                    if s == other and sign == 1 and step == 0:
                        assert total == sum(source)
                        continue
                    stats["distinct"] += 1
                    stats["joint"] += total
                    stats["maximum"] = max(stats["maximum"], total)
        for _ in range(60):
            rows = []
            for _ in range(4):
                s, i = rng.choice(levels), rng.randrange(n)
                first, second = table[s, i, 0], table[s, i, 1]
                sign, step = rng.choice((-1, 1)), rng.randrange(size)
                coeff = rng.choice((-1, 1))
                rows.append((coeff, first, transformed(first, sign, step)))
                rows.append((-coeff, second, transformed(second, sign, step+1)))
            aligned = [sum(coeff*first[i] for coeff, first, _ in rows) for i in range(size)]
            delayed = [sum(coeff*last[i] for coeff, _, last in rows) for i in range(size)]
            assert sum(aligned) == sum(delayed)
            stats["changed words"] += any((a-b) % 2 for a, b in zip(aligned, delayed))
            stats["signed"] += 1
        first = table[base, 0, 0]
        second = table[base, 0, 1]
        # One permutation on a suffix keeps aligned terms on the prefix.
        mid = size//2
        for k in range(1, 17):
            moved = second[:mid]+transformed(second[mid:], -1, k)
            assert sum(moved) == sum(second)
            assert moved[:mid] == second[:mid]
            stats["partial"] += sum(a ^ b for a, b in zip(first, moved)) != sum(
                a ^ b for a, b in zip(first, second))
    print("delays", dict(stats))
    assert all(stats[k] for k in ("wrong reflection", "partial", "changed words", "identical hits", "joint"))


def fejer(x, length):
    if x == 0:
        return float(length)
    return sin(pi*length*x)**2/(length*sin(pi*x)**2)


def phase_checks():
    stats = Counter()
    for h in (4, 16, 64):
        for i in range(-96, 97):
            x = i/(32*h)
            direct = 1+2*sum((1-k/h)*cos(2*pi*k*x) for k in range(1, h))
            assert abs(fejer(x, h)-direct) < 1e-10
            if 2*h*abs(x) <= 1:
                assert direct > h/3
            stats["kernels"] += 1
    for t1, t2 in product((3636, 3640, 3647), repeat=2):
        c, d = t1/2**17, t2/2**17
        for i, j in product(range(8, 16), range(-15, 16)):
            if abs(j) < 8:
                continue
            z, y = i/1024, j/1024
            u, v = c-18*z*z, d-18*y*y
            beta = y-z
            log_derivative = 54*(y/v-z/u)
            bracket = c-d+beta*(c/z+18*y)
            assert abs(54*z*bracket/(u*v)-log_derivative) < 1e-10
            assert 100 < 18*c/u**1.5 < 160
            assert 54*z/(u*v) > 400
            size = abs(c-d)+abs(beta)
            if size:
                if 16*abs(beta) <= size:
                    assert 2*abs(bracket) >= size
                else:
                    assert abs(beta*(18-c/z**2)) > 5*size
            stats["derivatives"] += 1
    print("phases", dict(stats))


def physical():
    # Strict brackets for log2 K from the wheel replay. Use thousandths of a bit.
    low, high = 159249934161, 159249934162
    ranks = 15

    def cap(s):
        return min((R-10)//3, R+2*s-ranks-7-(high+999)//1000,
                   (low-5000-2000*s)//3000)

    crossing = (4*low-3000*(R-ranks-7)-5000)//8000
    optimum = max((cap(s), s) for s in range(crossing-3, crossing+4))
    assert cap(0) == 6846447 and optimum[0] == 41524093
    assert cap(crossing-3) < optimum[0] and cap(crossing+3) < optimum[0]
    print("unlifted, optimum, blocks per arc", cap(0), optimum, R-7-optimum[0])
    h = 6846400
    assert (h+21-R)*1000+high < 0
    assert 2*R-110730963-low//1000 < 62212000
    assert h+10+94212000-120000000 < -18000000
    assert h+12+120000000-R < -38000000
    assert 2*h+4-15999900 < -2000000
    assert 4*(1+h*log(2)) < 2**25
    assert 2*(R-low//1000)+20 < 14000000
    joint = R+33-2*h
    exponent = 6846280
    assert joint+exponent < low//1000-9
    assert 56*4*256*32768 < 2**31
    print("pair exponent, union exponent, surviving exponent", joint, joint+exponent, low//1000-9)


if __name__ == "__main__":
    line_checks()
    decoder_checks()
    delay_checks()
    phase_checks()
    physical()
