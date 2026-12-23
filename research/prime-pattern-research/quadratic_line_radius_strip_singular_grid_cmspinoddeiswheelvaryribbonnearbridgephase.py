"""Shared residues, one tilted geometric series, and exact clipping at the input height."""

from collections import Counter
from functools import reduce
from math import gcd, prod
from operator import xor
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband import K
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge import sums
from quadratic_line_radius_strip_riesel import mark
from quadratic_line_radius_strip_ternary_line import pairs
from structure import primes_through
from theta_decode import Field


def phases(primes, y, stats):
    p = prod(primes)
    nums = [pow(y, -1, r) for r in primes]
    hi = sums([p//r*v for v, r in zip(nums, primes)])
    lo = sums([p//r for r in primes])
    shifts = sums([y*v//r for v, r in zip(nums, primes)])
    c = 1+hi[-1]//p
    assert lo[-1] < p and c <= len(primes) and gcd(c, p) == 1
    assert len(set(shifts)) == len(shifts) and y > p
    assert all((y*h-l) == p*s for h, l, s in zip(hi, lo, shifts))
    field = Field(8)
    z = field.generator(17)
    rng = Random(7286+y)
    tags = [field.power(z, i) for i in range(len(hi))]
    # For larger panels the marker is an independent test function of the index.
    tape = {s: rng.randrange(2) for s in shifts}
    expected = reduce(xor, (t*tape[s] for t, s in zip(tags, shifts)), 0)
    actual = 0
    for i, l in enumerate(lo):
        matches = [h for h in range(l*pow(y, -1, p) % p, c*p, p) if h % c == hi[i] % c]
        assert matches == [hi[i]]
        s, rem = divmod(y*matches[0]-l, p)
        assert not rem and s == shifts[i]
        actual ^= tags[i]*tape[s]
        stats["register reads"] += 1
    assert actual == expected
    stats[f"period {c}"] += 1
    if c > 1:
        assert 0 < (c-1)*p <= hi[-1] and (c-1)*y not in shifts
        stats["short collisions"] += 1
    if len(primes) <= 3:
        # Literal low factors carry their own high residue as a second variable.
        mask = {(0, 0): 1}
        for j in range(len(primes)):
            k = 1 << j
            old = tuple(mask.items())
            for (l, phase), tag in old:
                key = (l+lo[k], (phase+hi[k]) % c)
                mask[key] = mask.get(key, 0) ^ field.mul(tag, tags[k])
        assert len(mask) == len(hi)
        wrong = direct = 0
        for h in range(c*p):
            for (l, phase), tag in mask.items():
                if (y*h-l) % p:
                    continue
                s = (y*h-l)//p
                if h % c == phase:
                    assert s in tape
                    direct ^= tag*tape[s]
                if h % c == (phase+1) % c:
                    wrong += s not in tape
        assert direct == expected
        stats["misaligned extra"] += wrong
        stats["literal pairs"] += c*p*len(mask)

    for factor in (64, 2**512+1):
        length = factor*p
        stride = factor*y+1
        if gcd(stride, length) != 1:
            stats["rejected grids"] += 1
            continue
        offsets = [factor*l+h for l, h in zip(lo, hi)]
        assert max(offsets) < length
        step = 24
        wheel_ok = gcd(step, length) == 1
        if factor == 64:
            assert not wheel_ok
            stats["wheel failures"] += 1
        else:
            assert wheel_ok
        for a in (0, 3, 96*y):
            word = oracle = 0
            for i, u in enumerate(offsets):
                # Solve for the nonnegative exponent of the geometric denominator.
                q0 = (hi[-1]-u*pow(stride, -1, length)) % length
                assert q0 == hi[-1]-hi[i]
                top = length*a+stride*hi[-1]
                ix, rem = divmod(top-u-stride*q0, length)
                assert not rem and ix == a+shifts[i]
                stats["tilted reads"] += 1
                stats["extra lift"] += ix >= stride
                if factor != 64:
                    target = length*(7+step*a)+step*stride*hi[-1]
                    n, rem = divmod(target-step*(u+stride*q0), length)
                    assert not rem and n == 7+step*(a+shifts[i])
                    assert n < step*stride
                    stats["one lift"] += 1
                    if len(primes) == 2 and a < 4:
                        word ^= tags[i]*mark(n)
                        oracle ^= tags[i]*(pairs(7+step*(a+shifts[i])) % 2)
            assert word == oracle
    return c


def controls():
    stats = Counter()
    for count in range(2, 7):
        primes = (11, 17, 23, 29, 41, 47)[:count]
        for bits in range(prod(primes).bit_length(), prod(primes).bit_length()+6):
            phases(primes, 1 << bits, stats)
    assert stats["period 1"] and stats["period 2"] and stats["period 3"]
    assert stats["misaligned extra"] and stats["extra lift"] and stats["one lift"]
    # If c and P share a prime, equality of both residues has extra lifts.
    p, c = 5*7*11, 5
    assert [h for h in range(c*p) if h % p == h % c == 0] == [j*p for j in range(c)]
    print("controls", dict(stats))


def physical():
    factor = 2**512+1
    assert all(factor % p for p in primes_through(1129))
    assert 1025 == 25*41
    assert K-457+512+K+180 == 2*K+235
    assert K+180+514 < 102*2**21
    assert 24*2**21 < 2**26
    assert 24*103+513 == 2985
    assert 2*K+2986 == 332195794
    print("stretch bits at most", 2985, "target bits at most", 2*K+2986)


if __name__ == "__main__":
    controls()
    physical()
