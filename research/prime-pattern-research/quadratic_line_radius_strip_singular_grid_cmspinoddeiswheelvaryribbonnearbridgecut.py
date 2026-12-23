"""Forced positions in the high polynomial, including arbitrary inactive entries."""

from collections import Counter, defaultdict
from functools import lru_cache
from math import gcd, prod
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnear import eisenstein
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband import D_BITS, H, K
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge import binary_rank, sums
from quadratic_line_radius_strip_riesel import mark
from theta_decode import Field


@lru_cache(None)
def primitive(v):
    return sum(gcd(x, y) == 1 for x, y in eisenstein(7+24*v)) % 2


def responses(shifts):
    rows = {name: [] for name in ("arbitrary", "ordinary", "primitive", "periodic")}
    rng = Random(4601)
    tape = [rng.randrange(2) for _ in range(max(shifts)+64)]
    for a in range(64):
        row = dict.fromkeys(rows, 0)
        for i, s in enumerate(shifts):
            v = a+s
            row["arbitrary"] |= tape[v] << i
            row["ordinary"] |= mark(7+24*v) << i
            row["primitive"] |= primitive(v) << i
            row["periodic"] |= (v % 2) << i
        for name in rows:
            rows[name].append(row[name])
    for name, data in rows.items():
        if name != "periodic":
            # The completed response matrix has only one live column per high choice.
            assert all(any(row >> i & 1 for row in data) for i in range(len(shifts)))
    return {name: binary_rank(data) for name, data in rows.items()}


def panel(primes, y, seed):
    rng = Random(seed)
    field = Field(8)
    z = field.generator(17)
    p = prod(primes)
    length = 1 << (p.bit_length()-1)
    nums = [pow(y, -1, r) for r in primes]
    high = [(p//r)*v for r, v in zip(primes, nums)]
    low = [p//r for r in primes]
    indices = sums(high)
    shifts = sums([y*v//r for v, r in zip(nums, primes)])
    assert sum(low) < length and y > p
    tags = {h: field.power(z, i) for i, h in enumerate(indices)}
    assert len(tags) == len(set(shifts)) == 8
    active = [h*y % p < length for h in range(sum(high)+1)]
    coeffs = [tags.get(h, 0) if flag else rng.randrange(256) for h, flag in enumerate(active)]
    first = min(high)
    j = high.index(first)
    unit = low[j]
    assert 2*unit <= length and first >= unit
    buckets = defaultdict(list)
    for s in range(unit):
        buckets[(s*y % p)//unit].append(s)
    minor = max(buckets.values(), key=len)
    assert len(minor)*primes[j] >= unit
    for a in minor:
        for b in minor:
            h = first-a+b
            assert 0 <= h <= sum(high) and active[h]
            if b < a:
                assert coeffs[h] == 0
            if a == b:
                assert coeffs[h] == tags[first]

    # The second line of (2) has a different binary section than the first.
    d = 7
    dyadic = 1 << (d+1)
    wheel = 3
    step = dyadic*wheel
    base = (1 << d)-1
    section = dyadic*y
    stats = Counter()
    for a in (0, 1, 8, 15, 31):
        top, c = divmod(p*(base+step*a), section)
        actual = direct = 0
        for h, weight in enumerate(coeffs):
            if not weight:
                continue
            v = c+section*(top+wheel*h)
            u = v*pow(step, -1, p) % p
            assert (u < length) == active[h]
            stats["address checks"] += 1
            if u < length and v >= step*u:
                label, rem = divmod(v-step*u, p)
                assert not rem
                if mark(label):
                    actual ^= weight
        for i, s in enumerate(shifts):
            if mark(base+step*(a+s)):
                direct ^= field.power(z, i)
        assert actual == direct
    print("grid, size, active, minor, checks, shift ranks", primes, len(active),
          sum(active), len(minor), stats["address checks"], responses(shifts))


def sizes():
    assert 23*102-103 == 2243
    assert D_BITS+1+K+180 == 332190942
    assert H-(D_BITS+1+K+180)+24*103 == 4338
    assert 24*103+121 == 2593
    assert 24 < 2**5 and 185 < 218


if __name__ == "__main__":
    sizes()
    panel((5, 11, 17), 2048, 7201)
    panel((7, 11, 13), 4096, 7202)
    panel((11, 17, 23), 8192, 7203)
