"""Exact signed norm counts by one lattice line per monotone arc block."""

from collections import Counter
from itertools import product
from fractions import Fraction as F
from math import floor, isqrt
from random import Random

from flint import fmpz

from prime_norm_half_jump import first, positive, second
from prime_norm_window_floors import clip, quadratic_clip, shape, strip_line, tangent


def inverse(a, c, limit):
    """Last nonnegative z with a*z*z+c*z <= limit, or -1."""
    if limit < 0:
        return -1
    return (isqrt(c*c + 4*a*limit) - c) // (2*a)


def inequality(a, b, c, count):
    if a:
        return len(quadratic_clip(a, b, c, 0, count))
    if b < 0:
        return inequality(0, -b, c + (count - 1)*b, count)
    if b == 0:
        return count if c <= 0 else 0
    return max(0, min(count, 1 + (-c)//b))


def arc_line(k, slope, normal, n, height, width):
    """0 <= k-slope*x+normal*y <= width, with y in [0,height]."""
    lo = max(0, 1 + (k-normal)//slope)
    stop = min(n, 1 + (k+normal*height)//slope)
    if stop <= lo:
        return 0, 0, 0, 0, 0
    hits, x, residue, dx, dr = strip_line(k-slope*lo, -slope, normal, stop-lo, width+1)
    if not hits:
        return 0, 0, 0, 0, 0
    x += lo
    y, rem = divmod(residue-k+slope*x, normal)
    dy, step_rem = divmod(dr+slope*dx, normal)
    assert rem == step_rem == 0
    return hits, x, y, dx, dy


def prefixes(line, k, slope, normal, a, major):
    """Counts on the line below the curve at target and target-1."""
    hits, x, y, dx, dy = line
    quadratic = a*dx**2 + major*dy**2
    linear = 2*(a*x*dx + major*y*dy) + slope*dx - normal*dy
    constant = a*x*x + major*y*y - k + slope*x - normal*y
    return (inequality(quadratic, linear, constant, hits),
            inequality(quadratic, linear, constant+1, hits))


def finite_progression(f, sign, left, right, offset, step, count, target, stats):
    """Two clipped quadratic sums give the cumulative count with count AP terms."""
    domain = range(left, right+1) if sign > 0 else range(-right, 1-left)

    def cumulative(limit):
        return tangent(f, limit, step, clip(f, limit, domain), stats)

    return cumulative(target-offset) - cumulative(target-offset-count*step)


def audit_block(line, f, g, su, sv, start, top, k, slope, normal, n, height, width,
                target, stats):
    a, _ = shape(f)
    major, _ = shape(g)
    actual = [(x, y) for x in range(n) for y in range(height+1)
              if 0 <= k - slope*x + normal*y <= width]
    hits, x, y, dx, dy = line
    assert actual == [(x+i*dx, y+i*dy) for i in range(hits)]
    assert slope % 2 == normal % 2 == 1
    true = prefixes(line, k, slope, normal, a, major)
    free = prefixes(line, k, slope, normal, 0, major)
    other = prefixes(line, k, slope, normal, a, 0)
    stats["lines"] += hits > 1
    stats["linear clips"] += hits > 1 and dy == 0
    stats["spurious"] += hits - (true[0]-true[1])
    stats["free wrong"] += (free[0]-free[1]) != (true[0]-true[1])
    stats["normal wrong"] += (other[0]-other[1]) != (true[0]-true[1])
    for level in (0, 1):
        exact_count = free_count = normal_count = 0
        for i, j in product(range(n), range(height+1)):
            r = k - slope*i + normal*j - level
            exact = f(su*(start+i)) + g(sv*(top-j)) <= target-level
            assert exact == (r >= a*i*i + major*j*j)
            exact_count += exact
            free_count += r >= major*j*j
            normal_count += r >= a*i*i
            stats["tied"] += r == a*i*i + major*j*j
        assert free[level] - true[level] == free_count - exact_count
        assert other[level] - true[level] == normal_count - exact_count
        assert free_count == finite_progression(
            g, sv, top-height, top, f(su*start), slope, n, target-level, stats)
        assert normal_count == finite_progression(
            f, su, start, start+n-1, g(sv*top)-normal*height, normal, height+1,
            target-level, stats)
        stats["finite progressions"] += 2
        stats["loss"] += free_count + normal_count - 2*exact_count
    stats["wrong strict"] += true[0] != true[1]
    stats["interior cancellation"] += min(free[0]-true[0], free[1]-true[1])


def norm(target, stats, audit=False):
    if target < 2:
        return int(target in (0, 1))
    answer = 0
    for f, g, cap in ((first, second, target//2), (second, first, (target-1)//2)):
        a, c = shape(f)
        major, unit = shape(g)
        derivative = isqrt(2*major*target)
        length = 1 + int(fmpz((derivative - 1)//(3*a)).root(3))
        for su in (1, -1):
            stop = inverse(a, su*c, cap) + 1
            for start in range(int(su < 0), stop, length):
                n = min(length, stop-start)
                left, right = f(su*start), f(su*(start+n-1))
                slope = 2*a*start + su*c
                for sv in (1, -1):
                    stats["tiles"] += 1
                    lower = max(int(sv < 0), 1+inverse(major, sv*unit, target-right-1))
                    top = inverse(major, sv*unit, target-left)
                    if top < lower:
                        stats["empty tiles"] += 1
                        continue
                    normal = 2*major*top + sv*unit
                    height = top - lower
                    width = a*(n-1)**2 + major*height**2
                    k = target - left - g(sv*top)
                    assert 0 <= k < normal + major
                    assert width <= 3*a*(n-1)**2 and (n-1)*width < normal
                    line = arc_line(k, slope, normal, n, height, width)
                    before, after = prefixes(line, k, slope, normal, a, major)
                    answer += before - after
                    if audit:
                        audit_block(line, f, g, su, sv, start, top, k, slope, normal, n,
                                    height, width, target, stats)
    return answer


def brute(limit):
    values = Counter()
    for r in clip(first, limit, range(-isqrt(limit)-1, isqrt(limit)+2)):
        for s in clip(second, limit-first(r), range(-isqrt(limit)-1, isqrt(limit)+2)):
            values[first(r)+second(s)] += 1
    return values


def small():
    stats = Counter()
    counts = brute(4096)
    ref = positive(32*4096+31)
    for target in range(4097):
        value = norm(target, stats, target % 13 == 0)
        assert value == counts[target]
        stats["targets"] += 1
        stats["multiple"] += value > 1
        if target % 3 == 0:
            assert value == ref[32*target+31]
            stats["positive"] += 1
    rng = Random(229)
    for bound in (70, 140, 320, 680):
        for _ in range(12):
            target = first(rng.randrange(-bound, bound)) + second(rng.randrange(-bound, bound))
            actual = norm(target, stats, True)
            direct = 0
            for t in clip(second, target, range(-2*bound, 2*bound+1)):
                root = isqrt(1+8*(target-second(t)))
                direct += root*root == 1+8*(target-second(t))
            assert actual == direct and actual > 0
            stats["planted"] += 1
    assert all(stats[key] for key in ("lines", "free wrong", "normal wrong",
                                      "interior cancellation", "wrong strict", "multiple"))
    print("arcs", dict(stats))


def windows():
    stats = Counter()
    counts = brute(150000)
    rng = Random(2291)
    for odd, h in product((3, 15, 105), (1, 2, 3)):
        scale = odd << h
        origin = next(x for x in range(4500, 4500+scale*2) if (x+1) % (1 << h) == 0
                      and x % 3 == 0 and all((32*x+31) % p for p in (3, 5, 7) if odd % p == 0))
        for _ in range(6):
            raw = rng.randrange(16)
            targets = [origin + scale*(raw+16*j) for j in range(8)]
            actual = [norm(t, stats) % 2 for t in targets]
            direct = [counts[t] % 2 for t in targets]
            assert actual == direct
            assert next((j for j, x in enumerate(actual) if x), None) == next(
                (j for j, t in enumerate(targets) if counts[t] % 2), None)
            stats["addresses"] += len(targets)
            stats["blank"] += not any(actual)
            stats["windows"] += 1
    print("windows", dict(stats))


def triangles():
    stats = Counter()
    for a, p0, mult, sign in ((2, 17, 99, 1), (2, 17, 97, -1),
                               (24, 1, 177, 1), (24, 1, 159, -1)):
        g, f = (first, second) if a == 2 else (second, first)
        b, c = shape(f)
        for n in (1, 3, 11, 32):
            p = p0 + 576*n
            q = 2*p+1
            slope = p*q*(p+1)//6
            derivative = sign*(mult*slope+a*(p+q*(p+1)))
            v, rem = divmod(derivative-shape(g)[1], 2*a)
            u, rest = divmod(slope-c, 2*b)
            assert rem == rest == 0
            target = g(v) + f(u) + 6*slope
            assert target % 6 == 3
            sites = [(0, 6), (-sign*p, 6+mult*p+6*a), (-sign*q, 6+mult*q+12*a)]
            assert abs(sites[1][0]*(sites[2][1]-6)-sites[2][0]*(sites[1][1]-6)) == 6*a
            for x, y in sites:
                assert f(u+y)*2 < target
                assert g(v+x)+f(u)+slope*y == target
                assert g(v+x)+f(u+y) == target+b*y*y
                stats["removed"] += 1
            stats["triangles"] += 1
    print("enlarged", dict(stats))


def character(value, prime):
    residue = pow(value, (prime-1)//2, prime)
    return -1 if residue == prime-1 else residue


def factors(prime, target, f):
    number = 32*target+31
    if prime == 3:
        assert number % 3 == 1
        return F(2), F(2, 3) if f == first else F(2)
    true = 1 - F(character(-3, prime), prime)
    tangent_factor = 1 + F(character(number*(3 if f == first else 1), prime), prime)
    return true, tangent_factor


def modular():
    stats = Counter()
    for p, power in product((3, 5, 7, 11, 13), (1, 2)):
        q = p**power
        for f, g in ((first, second), (second, first)):
            a, c = shape(f)
            values = Counter(g(x) % q for x in range(q))
            counts = Counter((f(x)+(2*a*x+c)*y) % q for x in range(q) for y in range(q))
            for target in range(q):
                if (32*target+31) % p == 0 or (p == 3 and target % 3):
                    continue
                true, linear = factors(p, target, f)
                assert sum(values[(target-f(x)) % q] for x in range(q)) == q*true
                assert sum(n*values[(target-y) % q] for y, n in counts.items()) == q*q*linear
                stats["local targets"] += 1
    for odd, h, length in product((3, 15, 45), (1, 2), (16, 64)):
        if length < odd:
            continue
        modulus = odd << h
        for (f, g), sign in product(((first, second), (second, first)), (-1, 1)):
            a, c = shape(f)
            normals = Counter(g(r) % modulus for r in range(-17, modulus-17))
            true, linear = factors(3, 0, f)
            if odd % 5 == 0:
                at_five, tangent_five = factors(5, 0, f)
                true *= at_five
                linear *= tangent_five
            raw = tangent_hits = common = 0
            for i in range(odd):
                start = sign*(length*i + 7)
                block = 0
                for x in range(length):
                    exact = normals[-f(start+sign*x) % modulus]
                    raw += exact
                    block += exact
                    tangent_hits += normals[-(f(start)+sign*(2*a*start+c)*x) % modulus]
                    common += exact if x == 0 else 0
                assert block <= (length + odd)*true
                stats["blocks"] += 1
            assert raw == length*odd*true and common == odd*true, (
                f.__name__, sign, odd, h, length, raw, common, true)
            assert abs(tangent_hits - length*odd*linear) <= odd**2*linear
            stats["tiles"] += 1
            stats["unequal"] += tangent_hits != length*odd*linear
    print("local and tile counts", dict(stats))


def forced():
    stats = Counter()
    reference = positive(32*5000+31)
    for target in range(3, 5000, 3):
        if (32*target+31) % 5 != 2:
            continue
        stats["labels"] += 1
        stats["true marks"] += reference[32*target+31] % 2
        stats["primes"] += bool(fmpz(32*target+31).is_prime())
        for f, g, prime in ((first, second, 3), (second, first, 5)):
            a, c = shape(f)
            assert (4*a+c) % prime == 0
            assert all((target-f(2)-g(z)) % prime for z in range(prime))
            stats["forced blanks"] += 1
    assert stats["true marks"]
    print("forced", dict(stats))


def check_slope(start, free_sign, normal_sign, target, scale):
    slope = 48*start + free_sign*9
    discriminant = 1+8*(target-second(free_sign*start))
    for q in range(1, scale+1):
        # First Dirichlet approximation to the absolute value of the derivative.
        numerator = q*slope
        p = isqrt(numerator*numerator//discriminant)
        if 4*numerator**2 > (2*p+1)**2*discriminant:
            p += 1
        square = (scale*numerator)**2
        if (scale*p-1)**2*discriminant <= square <= (scale*p+1)**2*discriminant:
            break
    else:
        raise AssertionError("Dirichlet approximation missing")
    if q*4096 < scale:
        return False
    # Round the root upwards before choosing the point just below 1-2/scale.
    den = 1 << 80
    root = F(isqrt(discriminant*den*den)+1-normal_sign*den, 4*den)
    j = (floor(q*(1-F(2, scale)-root)) * pow(-p, -1, q)) % q
    t = start+j
    r = 1 + inverse(2, normal_sign, target-second(free_sign*t))
    gap = first(normal_sign*r)+second(free_sign*t)-target
    assert 0 < gap < 66400*scale**2 < 24*(64*scale+j)**2
    normal_top = inverse(2, normal_sign, target-second(free_sign*(start-512*scale)))
    assert normal_top-r > 370*scale
    assert gap < 2*(normal_top-r)**2
    d = 1+8*(target-second(free_sign*t))
    z = scale*(4*r+normal_sign)
    assert (z-4*4141)**2 <= d*scale**2 <= (z-4)**2
    return True


def slopes():
    stats = Counter()
    rng = Random(2292)
    for b, ratio, su, sv in product((13, 14), (1, 2, 7), (-1, 1), (-1, 1)):
        scale = 1 << b
        size = ratio * scale**3
        for target in (size**2//4, size**2//2-1, rng.randrange(size**2//4, size**2//2)):
            start = rng.randrange(size//32+512*scale, size//16-scale)
            stats["hits"] += check_slope(start, su, sv, target, scale)
            stats["origins"] += 1
    assert stats["hits"]
    print("near misses", dict(stats))


def physical():
    m = 166096402
    block = 55365465
    b = m//3
    assert 3*block+7 == m and 3*b <= m < 3*b+3
    assert b > 60 and m-b > 60
    assert F(1, 2*4096)+F(5, 4096**2*2**60) < F(1, 8000)
    assert F(1, 32)-F(1, 8000)-F(513, 65536)-F(514, 2**60) > F(1, 64)
    assert 2*4141*8 < 58**2*20 and 8300*8 < 24*64**2
    assert 66400 < 2*370**2 and F(74, 100)*512-2 > 370
    assert F(1, 64*120) > F(1, 8192)
    assert block-55151334 > 214000 and block < 110944625
    assert 166096420-461 == m-443
    assert m+396+166096420-463 == 332192840-85
    # Area bound uses pi < 22/7 and sqrt(48) > 6.92.
    endpoint_cap = F(22, 7)/F("6.92") * F(62, 3) * (1+F(1, 2**280))
    assert endpoint_cap < F("9.39")
    single = m+block+5-(332192840-85)
    total = single+26+67
    assert 2*F(62, 3)*(1+F(1, 2**280)) < 42
    angular = block-m+6
    print("physical", "tiles upper exponent", m-block+2, "arcs lower", m-b-13, m-b-16,
          "endpoint cap", float(endpoint_cap), "block exponents", single, total,
          "angular", angular, angular+26+67)


if __name__ == "__main__":
    small()
    windows()
    triangles()
    modular()
    forced()
    slopes()
    physical()
