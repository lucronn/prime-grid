"""Check the difference restriction in Z[(1+sqrt(-7))/2] using integers."""

from math import gcd, isqrt
from time import process_time


def even_root(level):
    """Image of pi modulo pi^level, expressed as a residue modulo 2^level."""
    root = 0
    for bit in range(1, level):
        if (root*root - root + 2) >> bit & 1:
            root += 1 << bit
    assert root % 4 == 2 and (root*root - root + 2) % (1 << level) == 0
    return root


def ray(a, norm, level, root):
    """Lift the unique middle coordinate v and return the prescribed unit."""
    assert a % 2 and norm % 2 == 0
    v = 1
    for bit in range(1, level):
        if (a*a + a*v + 2*v*v - norm) >> bit & 1:
            v += 1 << bit
    modulus = 1 << level
    unit = (a + root*v) % modulus
    conjugate = (a + (1-root)*v) % modulus
    assert unit % 2 and unit*conjugate % modulus == norm % modulus
    return unit


def check_rank():
    n, a = 1 + (29 << 93), 13725
    total = 0
    for level in range(5, 15):
        modulus = 1 << level
        root = even_root(level)
        square_to_ray = {}
        odd = set()
        for w in range(modulus):
            norm = (n + 7*a*a)//8 - 2*w*w
            unit = ray(a, norm, level, root)
            key = min(unit, modulus-unit)
            square = w*w % (modulus//4)
            assert square_to_ray.setdefault(square, key) == key
            if w % 2:
                odd.add(unit)
            total += 1
        assert len(square_to_ray) == len(set(square_to_ray.values())) == modulus//24 + 2
        assert len(odd) == modulus//32 and len({u % 32 for u in odd}) == 1
    print("Local entries, final rank and odd-w rank", total, len(square_to_ray), len(odd))


def by_ray(n, a, level):
    """Enumerate (u,v) up to sign, then use the ray to choose the orientation."""
    modulus = 1 << level
    root = even_root(level)
    target = (n + 7*a*a)//8
    points = set()
    for w in range(1, isqrt(target//2)+1):
        if w % 3 == 0:
            continue
        norm = target - 2*w*w
        wanted = ray(a, norm, level, root)
        for v in range(1, isqrt(4*norm//7)+1, 2):
            square = 4*norm - 7*v*v
            r = isqrt(square)
            if r*r != square:
                continue
            for u in (-r, r):
                lead = (u-v)//2
                if lead % 2 == 0:
                    continue
                residue = (lead + root*v) % modulus
                if residue not in (wanted, modulus-wanted):
                    continue
                sign = 1 if residue == wanted else -1
                x = sign*(lead + 4*v)
                assert (sign*lead-a) % modulus == 0
                if x % 3:
                    points.add((sign*lead, x, w))
    return points


def by_difference(n, a, level):
    """Independent circle scan at each permitted signed difference."""
    modulus = 1 << level
    radius = n + 7*a*a
    bound = isqrt(radius//7)
    points = set()
    for lead in range((a+bound) % modulus-bound, bound+1, modulus):
        residual = radius - 7*lead*lead
        for w in range(1, isqrt(residual)//4+1):
            square = residual - 16*w*w
            x = isqrt(square)
            if x*x == square and x % 3 and w % 3:
                if (x-a) % 4:
                    x = -x
                points.add((lead, x, w))
    return points


def check_points():
    total = hits = off_center = 0
    for level in (6, 7, 8):
        for a in range(21, 1 << (level-1), 24):
            for exponent in (9, 11, 13, 15):
                n = 1 + (29 << exponent)
                points = by_ray(n, a, level)
                assert points == by_difference(n, a, level)
                hits += len(points)
                off_center += sum(lead != a for lead, _, _ in points)
                total += 1
    assert 0 < off_center < hits
    print("Small comparisons, points, noncentral points", total, hits, off_center)


def check_known_prime():
    """Recover the control by a base-11 Proth proof and Gaussian gcd."""
    level, a = 44, 13725
    modulus = 1 << level
    n = 1 + (29 << 93)
    sqrt_minus_one = pow(11, (n-1)//4, n)
    assert 29 < 1 << 93 and sqrt_minus_one**2 % n == n-1
    x, y = n, 0
    real, imag = sqrt_minus_one, 1
    while real or imag:
        norm = real*real + imag*imag
        q = (x*real + y*imag + norm//2)//norm
        r = (y*real - x*imag + norm//2)//norm
        x, y, real, imag = real, imag, x-q*real+r*imag, y-q*imag-r*real
    if x % 2 == 0:
        x, y = y, x
    if x % 4 != a % 4:
        x = -x
    y = abs(y)
    assert (x, y) == (525975762176665, 102720916647412)
    assert x*x+y*y == n and x % 4 == a % 4 and y % 4 == 0 and x*y % 3
    u, v, w = (x+7*a)//4, (x-a)//4, y//4
    norm = (n + 7*a*a)//8 - 2*w*w
    assert u % 2 and v % 2 and u-v == 2*a and u+7*v == 2*x
    assert u*u + 7*v*v == 4*norm
    root = even_root(level)
    unit = ray(a, norm, level, root)
    assert unit == (a + root*v) % modulus

    # Find an inert prime to exact exponent one on each surviving noncentral row.
    bound = isqrt((n+7*a*a)//7)
    witnesses = []
    for lead in range((a+bound) % modulus-bound, bound+1, modulus):
        if lead == a or lead % 3:
            continue
        residual = n + 7*(a*a-lead*lead)
        p = next(p for p in range(3, 1500, 4)
                 if residual % p == 0 and residual % (p*p)
                 and all(p % k for k in range(2, isqrt(p)+1)))
        witnesses.append(((lead-a)//modulus, p))
    assert len(witnesses) == 6
    print("Prime control, ray and off-center witnesses", unit, witnesses)


def check_isometries():
    """Enumerate rows at j=9 after only the linear three-point congruences."""
    modulus, a = 512, 13725
    max_denominator = modulus*modulus//64 + 7
    step = modulus//16
    bound = isqrt(max_denominator**2//7)//step
    rows = set()
    for i in range(-bound, bound+1):
        for k in range(-bound, bound+1):
            b, c = i*step, k*step
            if not (b or c) or (8*b+4*c) % modulus or (8*b-4*c) % modulus:
                continue
            # Delta=t-f has one residue because a is odd.
            delta = b*pow(a, -1, modulus) % modulus or modulus
            for diff in range(delta, 2*max_denominator, modulus):
                total, rem = divmod(7*(b*b+c*c), diff)
                if rem or (diff+total) % 2:
                    continue
                t, f = (total+diff)//2, (total-diff)//2
                if t <= max_denominator and gcd(b, c, f, t) == 1:
                    rows.add((b, c, f, t))
    z = modulus//8
    assert rows == {(0, sign*2*z, 7-z*z, 7+z*z) for sign in (-1, 1)}
    for level in range(9, 15):
        modulus = 1 << level
        z = modulus//8
        t, f = 7+z*z, 7-z*z
        assert gcd(2*z, f, t) == 1 and f*f+28*z*z == t*t
        for w in range(modulus//4):
            assert (f*4*w - 14*z*a) % 4 == 0
            assert (2*z*4*w + f*a - t*a) % modulus == 0
    print("Sharp rows at level nine", sorted(rows))


if __name__ == "__main__":
    started = process_time()
    check_rank()
    check_points()
    check_known_prime()
    check_isometries()
    print("CPU seconds", round(process_time()-started, 5))
