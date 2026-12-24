"""Independent unit-weight census using embedding cones and fourth-root orbits."""

from array import array
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import fmpz


M = 1 << 22
HEIGHT = 833_544_587_590
RADIUS = 1_087_000
FIELDS = [q for q in range(810_024_961, 1_103_626_242, 1 << 19) if fmpz(q).is_prime()]
Q = prod(FIELDS[-11:])


def directions():
    """Orient the larger coordinate first, then apply the exact Hasse constraint."""
    # v/r >= HEIGHT/RADIUS^2 gives minor/major <= difference/total.
    difference = RADIUS**2-HEIGHT
    total = RADIUS**2+HEIGHT
    least = isqrt(isqrt(HEIGHT//4))+1
    for dominant in range(1, RADIUS//least+1):
        limit = (difference*dominant)**2
        positive = isqrt(limit//(2*total**2))
        negative = isqrt(2*limit//total**2)
        for norm_sign, end in ((1, positive), (-1, negative)):
            for minor in range(1, end+1):
                if gcd(dominant, minor) != 1:
                    continue
                a, b = (dominant, minor) if norm_sign == 1 else (minor, dominant)
                g = norm_sign*(a*a-2*b*b)
                delta = 2 if a % 2 == 0 else 1
                stride = 2//delta
                first = max(isqrt((HEIGHT-1)//g), isqrt(g)//delta)+1
                first += (-first) % stride
                if first*a >= RADIUS or (RADIUS-first*a)**2 <= 2*(first*b)**2:
                    continue
                assert g*first**2 >= HEIGHT and g < (delta*first)**2 and first*a % 2 == 0
                yield a, b, g, first, stride


def cutoff(leading, radius, unit, width, planes):
    """Use a floating estimate only to propose an exact integer bracket."""
    scale = (1000*width)**2*leading
    debit = 1000*unit*planes*(M//2)

    def accepted(s):
        t = s**8
        remaining = 995*Q-debit*(2*radius*t+1)
        return remaining > 0 and scale*t**4 < remaining**2

    estimate = int(((995*Q)**2/scale)**(1/32))
    while not accepted(estimate):
        estimate -= 1
    while accepted(estimate+1):
        estimate += 1
    return estimate


def census():
    # The squared guard uses the constant coefficient of
    # (a+b sqrt2)^32 times (3-2 sqrt2)^k.
    assert (1000*5413)**2*RADIUS**32 > 2*(995*Q)**2*34
    records = array("I")
    for a, b, g, first, stride in directions():
        c, d = a, b
        for step in range(1, 6):
            c, d = c*c+2*d*d, 2*c*d
            if step == 3:
                radius = c+2*d
        guards = ((c, 1), (3*c-4*d, 3), (17*c-24*d, 7))
        simple = [cutoff(t, radius, unit, 5413, 1) for t, unit in guards]
        if max(simple) < first:
            continue
        paired = [cutoff(t, radius, unit, 7695, 2) for t, unit in guards]
        assert all(l <= r for l, r in zip(paired, simple, strict=True))
        records.extend((a, b, g, first, stride, *simple, *paired))
    rows = np.frombuffer(records, dtype=np.uint32).reshape(-1, 11)
    a, b, norm, start, step = rows[:, :5].T
    lengths = (rows[:, 5:8].max(axis=1)-start)//step+1
    index = np.repeat(np.arange(len(rows), dtype=np.int32), lengths)
    origin = np.cumsum(lengths, dtype=np.uint32)-lengths
    offset = np.arange(len(index), dtype=np.uint32)-origin[index]
    scalar = start[index]+offset*step[index]
    assert scalar.max() < 8*M
    print("Directions, rows, largest scalar", len(rows), len(index), scalar.max())
    return a.astype(np.uint64), b.astype(np.uint64), norm, rows[:, 5:], index, scalar


def mul(x, y, q):
    # Up to 38 bits per operand. Each final summand fits in 60 bits.
    assert q < 2**38
    if q < 2**32:
        return x*y % q
    hi = x*(y >> 22) % q
    return ((hi << 22) + x*(y & ((1 << 22)-1))) % q


def power(x, degree, q):
    result = x
    for bit in bin(degree)[3:]:
        result = mul(result, result, q)
        if bit == "1":
            result = mul(result, x, q)
    return result


def primitive_root8(q):
    for x in range(2, q):
        z = pow(x, (q-1)//8, q)
        if pow(z, 4, q) == q-1:
            return z
    raise AssertionError(q)


def fold(x, i, q):
    """Representative modulo {1, -1, i, -i}, plus the rotated value."""
    rotated = mul(x, np.uint64(i), q)
    return np.minimum(np.minimum(x, q-x), np.minimum(rotated, q-rotated)), rotated


def direct_norm(x, y, q):
    """Two signed norm tests using just repeated quadratic squaring."""
    for _ in range(22):
        x, y = (x*x+2*y*y) % q, (2*x*y) % q
    h = (x*x-2*y*y) % q
    return tuple(((1+sign*2*y)**2+(h-sign*2*y)**2) % q != 0 for sign in (-1, 1))


def screen(a, b, index, scalar, lower=25, upper=36):
    """Return the surviving sign masks for one half-open bit window."""
    assert 25 <= lower < upper <= 38
    # Write t=(a+epsilon*rho*b)^m and v=z*s^(-m). A hit requires t/v
    # in {1,-i} for sign -epsilon and {-1,i} for sign epsilon, i=z^2.
    # Fold both sides before joining so each row needs one comparison.
    scales = np.arange(int(scalar.max())+1, dtype=np.uint64)
    live = np.ones((2, len(index)), dtype=bool)
    sample_ids = np.linspace(0, len(index)-1, 79, dtype=int)
    inputs = [(int(a[index[j]])*int(scalar[j]), int(b[index[j]])*int(scalar[j]))
              for j in sample_ids]
    direct = np.ones((2, len(inputs)), dtype=bool)
    primes = [q for q in range(2**lower+1, 2**upper, 8*M) if fmpz(q).is_prime()]
    if (lower, upper) == (25, 36):
        assert len(primes) == 167
    print("Window, progression primes", lower, upper, len(primes))
    for q in primes:
        z = primitive_root8(q)
        i = z*z % q
        rho = (z+pow(z, -1, q)) % q
        assert rho*rho % q == 2
        v = mul(power(scales, q-1-M, q), np.uint64(z), q)
        small, rotated = fold(v, i, q)
        for side, r in enumerate((rho, q-rho)):
            t = power((a+r*b) % q, M, q)
            match, _ = fold(t, i, q)
            for lo in range(0, len(index), 1 << 17):
                block = slice(lo, lo+(1 << 17))
                hits = np.flatnonzero(match[index[block]] == small[scalar[block]])+lo
                if len(hits):
                    h, s = t[index[hits]], scalar[hits]
                    first = (h == v[s]) | (h == q-rotated[s])
                    opposite = (h == q-v[s]) | (h == rotated[s])
                    assert np.all(first ^ opposite)
                    live[side, hits[first]] = False
                    live[1-side, hits[opposite]] = False
        direct &= np.array([direct_norm(x, y, q) for x, y in inputs]).T
        assert np.array_equal(direct, live[:, sample_ids])
    print("Direct two-sign comparisons", len(inputs)*len(primes)*2)
    return live


def report(norm, limits, index, scalar, live):
    height = scalar.astype(np.uint64)**2*norm[index]
    assert height.min() >= HEIGHT and height.max() < 992960**2
    both = live.all(axis=0)
    either = live.any(axis=0)
    for mode, begin in (("independent", 0), ("coupled", 3)):
        active = np.zeros(len(index), dtype=bool)
        for k in range(3):
            active |= scalar <= limits[:, begin+k][index]
            minus, plus = (np.count_nonzero(mask & active) for mask in live)
            pairs = np.count_nonzero(active & both)
            heights = height[active & either]
            heights.sort()
            unique = 1+np.count_nonzero(heights[1:] != heights[:-1])
            print(mode, k, "raw, minus, plus, live, pairs, heights",
                  2*np.count_nonzero(active), minus, plus, minus+plus, pairs, unique)


def main():
    start = process_time()
    a, b, norm, limits, index, scalar = census()
    print("Census CPU seconds", round(process_time()-start, 4))
    live = screen(a, b, index, scalar)
    print("Through screen CPU seconds", round(process_time()-start, 4))
    report(norm, limits, index, scalar, live)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with checks enabled")
    main()
