"""Stream square-and-triangle hits jointly by lifting a short dyadic prefix."""

from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz


def root(z, length):
    """Unique x mod 2^length with x=1 mod 4 and x²+8z²=1 mod 2^(length+1)."""
    target = length-2
    value = z & 1
    bits = 1
    while bits < target:
        bits = min(2*bits, target)
        modulus = 1 << bits
        error = value-2*value*value-z*z
        value = (value-error*pow(1-4*value, -1, modulus)) % modulus
    return (1-4*value) % (1 << length)


def basis(modulus, slope):
    """Gauss reduction with a positively oriented output basis."""
    x, y, u, v = modulus, 0, slope, 1
    while True:
        n = x*x+y*y
        if n > u*u+v*v:
            x, y, u, v = u, v, x, y
            n = x*x+y*y
        dot = x*u+y*v
        if 2*abs(dot) <= n:
            if x*v-y*u < 0:
                u, v = -u, -v
            return x, y, u, v
        step = (dot+n//2)//n
        u -= step*x
        v -= step*y


def ceiling(a, b):
    return -((-a)//b)


def box(modulus, slope, intercept, height):
    """All (X,T) in [-2H,2H) × [0,H) with X=slope*T+intercept mod modulus."""
    x, y, u, v = basis(modulus, slope)
    lower_x = -2*height
    upper_x = 2*height-1
    first = min(0, x*(height-1))+min(-y*lower_x, -y*upper_x)+y*intercept
    last = max(0, x*(height-1))+max(-y*lower_x, -y*upper_x)+y*intercept
    for line in range(ceiling(first, modulus), last//modulus+1):
        left, bottom = intercept+line*u, line*v
        if x == 0:
            if not lower_x <= left <= upper_x:
                continue
        elif x > 0:
            start, end = ceiling(lower_x-left, x), (upper_x-left)//x
        else:
            start, end = ceiling(upper_x-left, x), (lower_x-left)//x
        if y == 0:
            if not 0 <= bottom < height:
                continue
        else:
            if y > 0:
                lo, hi = ceiling(-bottom, y), (height-1-bottom)//y
            else:
                lo, hi = ceiling(height-1-bottom, y), (-bottom)//y
            if x:
                start, end = max(start, lo), min(end, hi)
            else:
                start, end = lo, hi
        for t in range(start, end+1):
            yield left+t*x, bottom+t*y


def parameters(r, last):
    bits = (58*last*last).bit_length()
    b = (bits+1)//2
    length = min(r+3, (2*r+2*b+8)//3)
    return b, length


def solve(r, first, count, collect=None):
    """One stream computes the parity and all 17 marked bits of the interval."""
    assert r >= 1 and first > 0 and first % 6 == 1 and count >= 1
    last = first+6*(count-1)
    b, length = parameters(r, last)
    d = 1 << length
    modulus = d//2
    height = 1 << (r+b-length)
    base = 1+(40 << (2*r))
    scale = 232 << (2*r)
    seen = hits = answer = 0
    for z in range(d):
        x0 = root(z, length)
        c = (x0*x0+8*z*z-base)//(2*d)
        inverse = pow(x0, -1, modulus)
        slope, intercept = -8*z*inverse % modulus, -c*inverse % modulus
        for x_high, a_high in box(modulus, slope, intercept, height):
            seen += 1
            x = x0+d*x_high
            a = z+d*a_high
            if not a:
                continue
            square, rem = divmod(x*x+8*a*a-1, scale)
            if rem:
                continue
            s = isqrt(square)
            if s*s != square or not first <= s <= last or (s-first) % 6:
                continue
            hits += 1
            answer ^= (1 << 17) | (((29*s*s-5)//8) % (1 << 17))
            if collect is not None:
                collect.append((s, abs(x), a))
    assert seen <= d+16*height*height
    return answer, hits, seen, d


def compare(r, first, count):
    found = []
    start = process_time()
    got, hits, seen, classes = solve(r, first, count, found)
    split = process_time()
    literal = []
    trials = 0
    for s in range(first, first+6*count, 6):
        k = 29*(s << r)**2
        n = 8*k+1
        trials += isqrt(k)
        for a in range(1, isqrt(k)+1):
            y = n-8*a*a
            x = isqrt(y)
            if x*x == y:
                literal.append((s, x, a))
    finish = process_time()
    expected = 0
    for s in range(first, first+6*count, 6):
        n = 1+232*(s << r)**2
        if prod(int(e)+1 for _, e in fmpz(n).factor())//2 % 2:
            expected ^= (1 << 17) | (((29*s*s-5)//8) % (1 << 17))
    assert got == expected and sorted(found) == sorted(literal)
    print("r, first, count, classes, candidates, trials, hits, packed, CPU lift / direct",
          r, first, count, classes, seen, trials, hits, got, split-start, finish-split)


def controls():
    checked = 0
    for m in (4, 8, 16, 32, 64):
        for h in (1, 2, 4, 8):
            for a in range(m):
                bias = (a*a+3*a+1) % m
                expected = {(x, t) for x in range(-2*h, 2*h) for t in range(h)
                            if (x-a*t-bias) % m == 0}
                assert set(box(m, a, bias, h)) == expected
                checked += 1
    for length in range(4, 13):
        d = 1 << length
        ratios = set()
        for z in range(d):
            x = root(z, length)
            assert x % 4 == 1 and (x*x+8*z*z-1) % (2*d) == 0
            ratios.add(z*pow(x, -1, d) % d)
        assert len(ratios) == d
    print("Checked boxes and complete ratio permutations", checked, 9)


def target():
    r = 166_096_402
    last = 3073+6*((1 << 26)-1)
    b, length = parameters(r, last)
    high = r+b-length
    assert b == 32 and length <= r+3
    assert length-1 >= 2*high+5 and high >= 1
    assert 4*232*last*last < 9 << 64
    assert 2*r-62 > r+34
    print("Target b, low bits, high bits, m/H²", b, length, high, 1 << (length-1-2*high))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    for r, first, count in ((5, 1, 8), (7, 1, 8), (9, 1, 2), (10, 1, 2),
                            (11, 1, 3), (10, 7, 3), (12, 1, 3), (11, 1, 8),
                            (12, 1, 8), (10, 1, 16)):
        compare(r, first, count)
    target()
    print("Internal CPU", process_time()-start)
