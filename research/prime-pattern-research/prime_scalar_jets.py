"""Taylor rank of late reflected pairs at both actual field phases."""

from collections import Counter
from fractions import Fraction as F
from math import gcd

from prime_cache_rank import binary_rank
from prime_row_shared import LENGTH
from prime_scalar_bands import deep_progression
from theta_decode import Field


def physical():
    d = 111070071
    minimum_half = (d+1)//2
    for exponent in (55535000, 55535013):
        assert minimum_half-5 >= exponent
        width = 42*F(1, 2**(minimum_half-exponent-4))
        assert width+F(1, 2**18)+F(1, 2**100) < F(1, 10000)
        assert d-exponent > 100 and F(1, 14400)+F(1, 2**98) < F(1, 10000)
        print("precision exponent and upper width", exponent, float(width))


def controls():
    field = Field(21)
    alpha = field.generator()
    stats = Counter()
    for w in (65, 66, 127, 128, 129):
        s, anchor, h, r, e, start, step = deep_progression(64, w)
        assert gcd(anchor*(anchor+1), LENGTH) == 1
        assert s % (h*32*LENGTH) == s % (r*32*LENGTH) == 0
        points = []
        quotients = []
        jump = (anchor+1)*step*pow(h, -1, LENGTH) % LENGTH
        assert gcd(jump, LENGTH) == 1
        ratio = field.power(alpha, jump)
        for i in range(42*32):
            j = start+i*step
            n, v = 1+j*(s//h), anchor+j*(s//h)-e*(s//r)
            c, rem = divmod(n*v-anchor, s)
            assert not rem and 0 < n < s and 0 < v < s and n+v > s
            assert 10000*(c+s-n-v) > 2499*s and n % 4 == 1
            assert (n-1) % (32*LENGTH) == (v-anchor) % (32*LENGTH) == 0
            if not i:
                point = field.power(alpha, c)
            else:
                assert (c-quotients[-1]) % LENGTH == jump
                point = field.mul(point, ratio)
            if i % 127 == 0:
                assert point == field.power(alpha, c)
            cube = field.mul(field.mul(point, point), point)
            points.append(point | (cube << 21))
            quotients.append(c)
        for size in (2, 4, 8, 16, 32):
            # Distinct 42-bit fields occupy disjoint slots in the integer
            # product. A common invertible root prefactor preserves rank.
            masks = [sum(1 << (42*j) for j in range(size) if j & a == j)
                     for a in range(size)]
            residues = [c % size for c in quotients[:42*size]]
            assert set(Counter(residues).values()) == {42}
            rows = [value*masks[a] for value, a in zip(points, residues)]
            assert binary_rank(rows) == 42*size
            assert binary_rank(rows[::2]) == 21*size
            stats["panel ranks"] += 1
            stats["Taylor vectors"] += len(rows)
            stats["half ranks"] += 1
        stats["distinct pairs tested"] += len(points)
    print("depth replay", dict(stats))


if __name__ == "__main__":
    physical()
    controls()
