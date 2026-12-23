"""Signed norm transfers, shared modular sections and direct finite controls."""

from fractions import Fraction as F
from math import isqrt


def sign(value):
    return 1 if value % 2 == 0 else -1


def counts(limit):
    minus, gaussian, real, triangular, wrong = ([0]*(limit+1) for _ in range(5))
    for x in range(1, isqrt(2*limit)+1, 2):
        for b in range(1, isqrt(limit//8)+1):
            for c, row in ((8, minus), (16, gaussian)):
                n = x*x+c*b*b
                if n <= limit:
                    row[n] += sign(b)
            if x > 4*b:
                n = x*x-8*b*b
                if n <= limit:
                    real[n] += sign(x//2+b)
                    wrong[n] += sign(b)
    for m in range(1, isqrt(limit)//2+1):
        for k in range(m):
            n = 2*(2*m+1)**2-(2*k+1)**2
            if n <= limit:
                triangular[n] += sign(m)
    return minus, gaussian, real, triangular, wrong


def norm_checks():
    minus, gaussian, real, triangular, wrong = counts(65536)
    for start in (1, 32769):
        total = bad = unsigned = nonzero = 0
        for n in range(start, start+32768, 8):
            if isqrt(n)**2 == n:
                continue
            assert minus[n] == real[n] == triangular[n] == sign(n//8)*gaussian[n]
            total += 1
            bad += wrong[n] != minus[n]
            unsigned += gaussian[n] != minus[n]
            nonzero += bool(minus[n])
        assert bad and unsigned
        print("Range start, norms, nonzero, missing real and Gaussian signs",
              start, total, nonzero, bad, unsigned)
    assert minus[25] == 0 and gaussian[25] == -1
    assert 2*3**2-1 == 17 and 2*5**2-3**2 == 41


def endpoint_checks():
    width = 64
    tests = wrong = 0
    for h in (160, 640, 1792):
        stride = 3*h//16
        first = h//16
        last = first+stride*(width-1)
        assert first < stride and h % 3 == 1
        values = [0]*(last+1)
        radius = isqrt(last)+1
        for j in range(-radius, radius+1):
            origin = 12*j*j+j
            if origin > last:
                continue
            for a in range(-radius, radius+1):
                t = origin+a*(3*a+1)//2
                if t <= last:
                    values[t] += sign(a)
        labels = []
        for i in range(width):
            n = 1+h*(1+3*i)
            labels.append(sum(sign(b) for b in range(1, isqrt(n//16)+1)
                              if isqrt(n-16*b*b)**2 == n-16*b*b))
        assert values[first::stride] == labels
        for depth in (1, 2):
            for j in range(stride, last+1):
                values[j] += values[j-stride]
            for j, t in enumerate(range(first, last+1, stride)):
                expected = sum((j-i+1)**(depth-1)*labels[i] for i in range(j+1))
                assert values[t] == expected
                wrong += values[t] != sum((j-i)**(depth-1)*labels[i] for i in range(j+1))
                tests += 1
    assert wrong
    print("Endpoint comparisons and missing unit errors", tests, wrong)


def root(value, bits):
    """Choose one modulo four, lifted to a square root modulo 2^bits."""
    assert value % 8 == 1
    x = 1
    for j in range(3, bits):
        if (x*x-value) & (1 << j):
            x += 1 << (j-1)
    return x


def direct(h, n, x_bound, bits):
    out = set()
    period = 1 << (bits-1)
    for i in range(n):
        for b in range(1, x_bound//4+1):
            target = 1+h*(1+3*i)-16*b*b
            x = root(target, bits)
            for a in range((x+x_bound) % period-x_bound, x_bound, period):
                assert (a*a-target) % (2*period) == 0
                out.add((a, b, i))
    return out


def shared(h, n, x_bound, r, bits, secant=True):
    """Toy traversal of the three-dimensional section, no large solver required."""
    d = 1 << r
    period = 1 << (bits-1)
    out = set()
    for low in range(d//2+1):
        x0 = root(1-16*low*low, bits)
        inverse = pow(x0, -1, period)
        base = x0+h//2*inverse
        slope = -(16*d*low+8*d*d*secant)*inverse
        step = 3*h//2*inverse
        for j in range(-x_bound//(4*d), x_bound//(4*d)+1):
            b = low+d*j
            if not 0 < abs(b) <= x_bound//4 or b < 0 and low in (0, d//2):
                continue
            for i in range(n):
                x = (base+slope*j+step*i+x_bound) % period-x_bound
                for a in range(x, x_bound, period):
                    key = (a, abs(b), i)
                    assert key not in out
                    out.add(key)
    return out


def section_checks():
    controls = secants = extra = passed = signs = 0
    for r in (3, 4, 5):
        s, n, bits = r+4, 3, 2*r+5
        x_bound = 1 << (r+6)
        factor = 5 << s
        start = 1 if factor % 3 == 1 else 5
        period = 1 << (bits-s-1)
        total = partial = 0
        for j in range(period):
            h = factor*(start+6*j)
            assert 1+h*(3*n-2) < x_bound**2
            exact = direct(h, n, x_bound, bits)
            hits = shared(h, n, x_bound, r, bits)
            assert hits == exact
            total += len(hits)
            if j < period-3:
                partial += len(hits)
            secants += len(hits ^ shared(h, n, x_bound, r, bits, False))
            finer = shared(h, n, x_bound, r, bits+1)
            expected = {(x, b, i) for x, b, i in hits
                        if (x*x+16*b*b-1-h*(1+3*i)) % (1 << (bits+1)) == 0}
            extra += len(finer ^ expected)
            labels = [0]*n
            for x, b, i in hits:
                if x*x+16*b*b == 1+h*(1+3*i):
                    labels[i] += sign(b)
                    passed += 1
            for i, value in enumerate(labels):
                norm = 1+h*(1+3*i)
                direct_sum = sum(sign(b) for b in range(1, isqrt(norm//8)+1)
                                 if isqrt(norm-8*b*b)**2 == norm-8*b*b)
                assert direct_sum == value
                signs += 1
            if j == 0 and r == 3:
                literal = {(x, b, i) for i in range(n) for x in range(1-x_bound, x_bound, 4)
                           for b in range(1, x_bound//4+1)
                           if (x*x+16*b*b-1-h*(1+3*i)) % (1 << bits) == 0}
                assert literal == hits
            controls += 1
        mean = F(n*x_bound*x_bound, 1 << bits)
        assert total == period*mean and partial <= (period-3+period)*mean
        print("Section, full count, incomplete count and full-cycle mean", r, total, partial, mean)
    assert secants and extra and passed
    print("Starts, exact hits, signed values, missing secants and over-lifts",
          controls, passed, signs, secants, extra)


def price():
    height, size, s, starts = 166_096_418, 23, 112_000_000, 171_700_000
    for width, r in ((0, 110_730_944), (size, 110_730_952)):
        assert r+4 <= s and s+25 < 2*r+5
        assert 2*r+4-s-starts < -62_000_000
        assert s+25 < height
        power = 2*height+width-5-2*r
        assert all(2**(r-1-power)+1 <= 2**(r+j-1-power)+2**(-2*j) for j in (-1, 1))
        print("Rank bits, log2 leading sections and reports", width, r-1, power)
    print("Separate to joint leading count ratio", round(2**17/3, 5))


if __name__ == "__main__":
    norm_checks()
    endpoint_checks()
    section_checks()
    price()
