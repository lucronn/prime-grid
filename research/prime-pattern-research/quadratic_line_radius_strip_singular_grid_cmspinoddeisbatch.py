"""Pool the high addresses and stratify the heights of the full signed shell."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn import (
    draw_valid, integer_solve, minus, mul, plant, plus, quotient,
    reconstruct, scale, system, wedge, weighted_sum,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import (
    D_BITS, K, LEVEL, SLICES, TINY, W, crossing, miss_upper, multipliers,
    pair_coefficient, up,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import (
    CAP, TARGET, bitmap, coefficients, coordinates, descend, envelope, factor,
    full, mean_upper, plan, tuple_counts,
)


def band_slots(s, b, j, phase):
    bands = 1 << b
    den = 4*bands*SLICES
    top = (1 << s)*(bands*SLICES + 3*(j*SLICES+phase+1))
    radius = up(isqrt(2*top*top)+1, den)
    return 2*up(2*radius, 3)


@lru_cache(None)
def moments(s, b):
    assert 1 <= b <= 8 and max(7, b+2) <= s <= min(20, 24-b)
    bands = 1 << b
    assert 9*(1 << (2*s)) < 1 << 45
    first, _, false, late, exceptions = full(s)
    linear = square = 0
    for phase in range(SLICES):
        count = sum(band_slots(s, b, j, phase) for j in range(bands))
        linear += count
        square += count*count
    second = pair_coefficient()*(multipliers()[2]*square+26*(4*bands-1)*linear)/SLICES + TINY
    return bands*first, second, bands*false, bands*late, bands*exceptions


def parity(s, b):
    first, second, false, _, exceptional = moments(s, b)
    bad = false+exceptional
    result = crossing(first-second-bad, bad, TARGET)
    if result:
        draws, floor = result
        return draws+s+b+2, s, b, draws, floor


def explicit(s, b, fraction=F(1)):
    first, second, false, late, exceptional = moments(s, b)
    r = 1+int(second/first)
    hit = (2*r*first-second)/(r*(r+1))
    prime_upper = 2*(1 << (s+b))*envelope()[1]/((2*K-128)*F(693147180, 10**9))
    marks = prime_upper+(1 << b)*TINY+false+exceptional
    emissions = mean_upper(s+b)*fraction
    loss = late+exceptional+emissions/CAP+marks/(1 << 17)

    def credit(n):
        return 1-miss_upper(hit, n)-F(2, 1000)-n*loss

    low, high = 0, 1
    while credit(high) < F(1, 2):
        high *= 2
        assert high <= 1 << 20
    assert hit*(miss_upper(hit, high)-F(2*high, 1 << 64)) > loss
    while high-low > 1:
        n = (high+low)//2
        if credit(n) >= F(1, 2):
            high = n
        else:
            low = n
    assert credit(low)+F(2*high, 1 << 64) < F(1, 2)
    return high, s, b, r, credit(high), hit, high*emissions, high*marks


def prices():
    area = 2*W-24-12
    omega = (1 << 19)+(2*W+2)//20
    assert 6+F(2*LEVEL+27*(24**2-1)+26+omega-area, 2) < -70_000
    grid = [(s, b) for b in range(1, 9) for s in range(max(7, b+2), min(20, 24-b)+1)]
    scalar = sorted(p for s, b in grid if (p := parity(s, b)))
    bitmaps = sorted((explicit(s, b) for s, b in grid), key=lambda p: (p[0], -p[4]))
    strike = min((explicit(s, b, F(125676993, 10**9)) for s, b in grid),
                 key=lambda p: (p[0], -p[4]))
    for p in scalar[:5]:
        print("Parity calls, s, b, fresh grids, floor", *p[:-1], float(p[-1]))
    for p in bitmaps[:5]:
        print("Bitmap calls, s, b, r, floor, hit, emissions, late", *p[:4], *map(float, p[4:]))
    print("Strike calls, s, b, r, floor, hit, emissions, late", *strike[:4], *map(float, strike[4:]))
    for index, (calls, s, b, *rest) in enumerate((scalar[0], bitmaps[0], strike)):
        print("Moments", s, b, *map(float, moments(s, b)))
        print("Random bits", (calls if index else rest[0])*(2*K-D_BITS-s-b-2))
        for size in (s, s+b):
            if index == 2:
                continue
            if index:
                print("Independent bitmap width, calls", size, bitmap(size)[0])
            else:
                plain = plan(size, 1)
                print("Independent parity width, calls", size, plain[0]+plain[2])
        screen = bool(index)*F(52, 10**6)*6542*(1 << 17)
        print("Seconds per call", *(float((days*86400-screen)/calls)
                                    for days in (F(18070372, 100000), F(20384772, 100000))))


def split_controls():
    cases = Counter()
    for p in (7, 17, 23, 31, 41):
        rho = next(t for t in range(p) if (t*t-2) % p == 0)
        live = [sum(1 << x for x in range(p) if (x*x-2*y*y) % p) for y in range(p)]
        for dy in range(p):
            total = 0
            for dx in range(p):
                count = 0
                for y in range(p):
                    shifted = live[(y+dy) % p]
                    count += (live[y] & ((shifted >> dx) | (shifted << (p-dx)))).bit_count()
                coincident = sum((dx+t*dy) % p == 0 for t in (-rho, rho))
                assert count == (p-1)**coincident*(p-2)**(2-coincident)
                assert count*p**(2-coincident) <= (p-1)**(4-coincident)
                if coincident == 1:
                    assert count*p**2 > (p-1)**4
                total += F(p, p-1)**coincident
                cases[coincident] += 1
            assert total <= p-1+F(p, p-1)**2
    print("Complete split shifts by coincidences", dict(cases))


def tiny(k, d, s, b):
    t, modulus, q, bands = 1 << k, 1 << d, 1 << s, 1 << b
    step, stride = 3*t//(4*bands), t//q
    assert step % (3*modulus) == stride % modulus == 0
    series, direct = factor(t//2-1), tuple_counts(t)
    counts = {y: coefficients(series, y)[0] for y in range(t//4, t, 2) if y % 3}
    folded = Counter()
    for y, row in counts.items():
        for power, weight in row.items():
            folded[(y//2-1) % (step//2), power % (stride//4)] += weight
    starts = set()
    stats = Counter()
    for base in range(t//4, t//4+step, 2):
        if base % 3 == 0:
            continue
        for address in range(1, stride, 4):
            if (2*base*base-address*address+1) % (2*modulus) != modulus:
                continue
            stats["grids"] += 1
            weights = {}
            phase = (base-t//4)*SLICES//step
            for j in range(bands):
                y = base+step*j
                assert y in counts and (y, address) not in starts
                starts.add((y, address))
                selected = 0
                for i in range(-2*q, 2*q):
                    x = address+stride*i
                    n = 2*y*y-x*x
                    if n <= 0:
                        continue
                    assert (n+1) % (2*modulus) == modulus
                    weight = counts[y][(x-1)//4]
                    assert weight*12 == direct[x, y]
                    if x % 3 == 0:
                        assert weight == 0
                        continue
                    selected += 1
                    tag = j+bands*(i % (4*q))
                    assert tag not in weights
                    weights[tag] = weight
                    stats["slots"] += 1
                    stats["hits"] += weight
                assert selected <= band_slots(s, b, j, phase)
            folded_key = (base//2-1) % (step//2), (address-1)//4
            assert sum(weights.values()) == folded[folded_key]
            if sum(weights.values()) % 2:
                tag = descend(weights, s+b+2)
                slot, row = divmod(tag, bands)
                slot -= (slot >= 2*q)*4*q
                x, y = address+slot*stride, base+step*row
                assert counts[y][(x-1)//4] % 2
                stats["descents"] += 1
    assert len(starts) == t*t//(4*modulus*q)
    print("Complete grid", k, len(starts), dict(stats))


def check_plant(point, k, d, l, s, b, stats, compare):
    t, mod, q, bands = 1 << k, 1 << l, 1 << s, 1 << b
    step, stride = 3*t//(4*bands), t//q
    x, y, _ = coordinates(point)
    j, phase = divmod(y-t//4, step)
    base = t//4+phase
    i, address = divmod(x, stride)
    r = tuple(a % mod for a in point)
    w, u, v, det, cols, rhs = system(r, address, base, mod, stride)
    square = mul(det, det)
    shift = step//mod**2
    cols.append(mul(square, (-shift, -shift)))
    eta = quotient(minus(point, w), mod)
    z, h = quotient(wedge(eta, v), mod), quotient(wedge(u, eta), mod)
    true = z+h+mul(z, z)+mul(z, h)+mul(h, h)+(i, j)
    assert weighted_sum(cols, true) == rhs
    radius = (isqrt(2*(t-1))+max(map(abs, w)))//mod
    size = max(1, 16*radius*max(map(abs, u+v))//mod)
    assert 2*max(map(abs, true[:4])) <= size and max(map(abs, true[4:10])) <= size**2

    def valid(answer, addr, height, rows_count):
        if answer is None:
            return None
        candidate = reconstruct(w, u, v, det, mod, answer)
        if candidate is None or not draw_valid(candidate, k, d):
            return None
        xx, yy, _ = coordinates(candidate)
        row, rem = divmod(yy-height, step)
        if (rem or row < 0 or row >= rows_count or xx % stride != addr
                or tuple(a % mod for a in candidate) != r):
            return None
        return candidate

    shifted_base = base+step//2 if phase < step//2 else base-step//2
    for key, addr, height in (("true", address, base), ("phase", address, shifted_base),
                              ("address", address ^ (stride//2), base)):
        assert height % 3 and (2*height*height-addr*addr+1) % (2 << d) == 1 << d
        target = plus(rhs, mul(square, quotient((height-base, addr-address+height-base), mod**2)))
        solution = integer_solve(cols, target, size, q, bands)
        answer, certain = solution if solution else (None, True)
        actual = valid(answer, addr, height, bands)
        if key == "true":
            stats["recoveries"] += int(actual == point)
            if certain:
                assert actual == point
        elif certain:
            assert actual is None
        stats["certified "+key] += certain
    if compare:
        for row in range(bands):
            target = minus(rhs, scale(row, cols[-1]))
            answer = integer_solve(cols[:-1], target, size, q)
            result, certain = answer if answer else (None, True)
            witness = valid(result, address, base+row*step, 1)
            if certain:
                assert witness == (point if row == j else None)
            stats["separate rows"] += 1
            stats["separate certified"] += certain


def plants():
    rng = Random(401237)
    for k in (384, 768, 1536):
        h = round(k*D_BITS/(2*K))
        gap = 2*round(k*2_819_000/(2*K))
        groups = {True: [], False: []}
        while min(map(len, groups.values())) < 2:
            point = plant(rng, k, h)
            group = groups[coordinates(point)[0] > 0]
            if len(group) < 2:
                group.append(point)
        for width in (gap, 2*gap):
            stats = Counter()
            for group in groups.values():
                for point, (s, b) in zip(group, ((14, 3), (17, 5))):
                    check_plant(point, k, 2*h, k//3-width, s, b, stats,
                                compare=(k == 384 and b == 3 and width == gap))
            print("Joint plants", k, 2*h, k//3-width, dict(stats))


def proof_counts():
    l = K//3 - 2_819_000
    p = (K-3*l)//2+500
    assert 2*l <= D_BITS < K-24
    assert (2**5+1)**2*12 < 128**2
    assert 2**10-1 < 32**2
    assert 4*14+6*18+15+14+24 < 300
    pair = 12*p+4301-l
    true = 3*l+15*p+5807-(2*K-D_BITS-24-2)+12
    print("Uniform low pair exponent and actual hit exponent", pair, true)
    assert pair == -1_925_581 and true == -16_155


if __name__ == "__main__":
    proof_counts()
    split_controls()
    tiny(7, 4, 3, 1)
    tiny(8, 3, 4, 2)
    plants()
    prices()
