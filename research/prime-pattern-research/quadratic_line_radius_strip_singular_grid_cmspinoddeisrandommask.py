"""One-bit projections and deletion costs for the joint signed shell."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from operator import xor
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch import (
    D_BITS, K, TARGET, coefficients, crossing, descend, factor, moments, parity,
    tuple_counts, up,
)
from structure import primes_through
from theta_decode import Field, powers


FIELD_BITS = 50
RETRIES = 6
SMALL_PRIMES = tuple(primes_through(65536))
DAYS = (F(18070372, 100000), F(20384772, 100000))


def projected(field, a, c, u):
    return field.mul(c, field.power(a, u)) & 1


def support_check(bits, width):
    field = Field(bits)
    size = 1 << bits
    roots = Counter()
    for a in range(size):
        odd = sum(field.mul(c, a) & 1 for c in range(size))
        assert odd == (size//2 if a else 0)
        images = [0]
        for power in powers(field, a, width):
            images += [element ^ power for element in images]
        for support, image in enumerate(images):
            if support and not image:
                roots[support] += 1
    affine_blind = 0
    for support in range(1, 1 << width):
        assert roots[support] <= support.bit_length()-1
        tags = [u for u in range(width) if support >> u & 1]
        affine_blind += (len(tags) % 2 == 0 and reduce(xor, tags) == 0)
    assert affine_blind and roots[1] == 0
    print("Field bits, width, supports, maximum roots, affine blind",
          bits, width, (1 << width)-1, max(roots.values()), affine_blind)


def grid_check(k, d, s, b, rng):
    t, modulus, q, bands = 1 << k, 1 << d, 1 << s, 1 << b
    step, stride = 3*t//(4*bands), t//q
    depth = s+b+2
    series, direct = factor(t//2-1), tuple_counts(t)
    rows = {y: coefficients(series, y)[0] for y in range(t//4, t, 2) if y % 3}
    stats = Counter()
    field = Field(8)
    size = 1 << field.degree
    table = [[field.mul(c, a) for c in range(size)] for a in range(size)]

    def query(a, c, live, label):
        stream = c
        masked = {}
        for tag in range(1 << depth):
            if stream & 1 and tag in live:
                masked[tag] = integer[tag]
            stream = table[a][stream]
        actual = {u for u in live if direct_odd[u] and projected(field, a, c, u)}
        assert actual == {u for u, w in masked.items() if w % 2}
        stats["queries "+label] += 1
        if len(actual) % 2 == 0:
            return None
        decoded = descend(masked, depth)
        assert decoded in actual
        stats["descents "+label] += 1
        return decoded

    for base in range(t//4, t//4+step, 2):
        if not base % 3:
            continue
        for address in range(1, stride, 4):
            if (2*base*base-address*address+1) % (2*modulus) != modulus:
                continue
            stats["grids"] += 1
            integer, direct_odd, struck = {}, {}, set()
            for j in range(bands):
                y = base+step*j
                for i in range(-2*q, 2*q):
                    x = address+stride*i
                    n = 2*y*y-x*x
                    if n <= 0 or not x % 3:
                        continue
                    tag = j+bands*(i % (4*q))
                    integer[tag] = rows[y][(x-1)//4]
                    assert 12*integer[tag] == direct[x, y]
                    direct_odd[tag] = direct[x, y]//12 % 2
                    if any(n > p and n % p == 0 for p in (5, 7)):
                        struck.add(tag)
            stats["tags"] += len(integer)
            for _ in range(16):
                a, c = rng.randrange(size), rng.randrange(size)
                live = set(integer)
                hit = query(a, c, live, "full")
                query(a, c, live-struck, "screen")
                while hit in struck:
                    live.remove(hit)
                    stats["deleted"] += 1
                    for attempt in range(RETRIES):
                        hit = query(rng.randrange(size), rng.randrange(size), live, "retry")
                        if hit is not None:
                            break
    print("Grid", k, dict(stats))


def fold_check(k, d, s, b):
    t, modulus, q, bands = 1 << k, 1 << d, 1 << s, 1 << b
    height, address = 3*t//(8*bands), t//(4*q)
    series, field = factor(t//2-1), Field(8)
    rows = {y: coefficients(series, y)[0] for y in range(t//4, t, 2) if y % 3}
    odd = [(y//2-t//8, v) for y, row in rows.items() for v, count in row.items()
           if count % 2 and (2*y*y-(4*v+1)**2+1) % (2*modulus) == modulus]
    grids = [(y, x) for y in range(t//4, t//4+2*height, 2) if y % 3
             for x in range(1, 4*address, 4) if (2*y*y-x*x+1) % (2*modulus) == modulus]
    stats = Counter()
    for a in (0, 1, 103):
        power = powers(field, a, 4*q*bands+1)
        expected = Counter()
        for y, x in grids:
            actual = wrong = 0
            for j in range(bands):
                for i in range(-2*q, 2*q):
                    if rows[y+j*2*height][(x-1)//4+i*address] % 2:
                        tag = j+bands*(i % (4*q))
                        actual ^= power[tag]
                        if a:
                            wrong ^= field.power(a, j+bands*i)
                        for level in range(s+b+3):
                            expected[y, x, level, tag % (1 << level)] ^= power[tag]
            if a:
                stats["signed mismatch"] += wrong != actual
        for level in range(s+b+3):
            h = min(level, b)
            r = level-h
            folded = Counter()
            for u, v in odd:
                row, ur = divmod(u, height << h)
                col, vr = divmod(v % t, address << r)
                folded[ur, vr] ^= field.mul(power[row << h], power[bands*col << r])
            for y, x in grids:
                for prefix in range(1 << level):
                    i, j = divmod(prefix, bands)
                    key = (y//2-t//8+j*height, (x-1)//4+i*address)
                    result = field.mul(power[prefix], folded[key])
                    assert result == expected[y, x, level, prefix]
                    stats["coefficients"] += 1
    assert stats["signed mismatch"]
    print("Twisted folds", k, dict(stats))


def strike_seconds(s, b):
    # Two long reductions per odd prime, two residue runs per band.
    scale = 10**9
    odd = SMALL_PRIMES[1:]
    harmonic = sum(up(2*scale, p) for p in odd)
    count = up((1 << (s+b+2))*harmonic, scale) + 2*len(odd)*(1 << b)
    return F(2*52000*len(odd)+10*32768+50*count, scale)


def plans(s, b, mode):
    first, second, false, late, exceptional = moments(s, b)
    r = 1+int(second/first)
    hit = (2*r*first-second)/(r*(r+1))
    depth = s+b+2
    rho = F(1, 2) if mode == "table" else (1-F((1 << depth)-1, 1 << FIELD_BITS))/2
    bad = ((false if mode == "plain" else late)+exceptional)/2
    good = rho*hit-bad
    if mode == "retry":
        good -= (1-rho)**RETRIES*false/2
    for cap in (range(1, 33) if mode == "retry" else (1,)):
        penalty = false/(2*cap) if mode == "retry" else 0
        result = crossing(good-penalty, bad+penalty, TARGET)
        if not result:
            continue
        draws, floor = result
        calls = draws + depth + (cap-1)*(depth+RETRIES)
        yield calls, -floor, s, b, draws, cap, r, hit, rho, good, bad


def prices():
    grid = [(s, b) for b in range(1, 9) for s in range(max(7, b+2), min(20, 24-b)+1)]
    unweighted = min(p for s, b in grid if (p := parity(s, b)))
    print("Unweighted", *unweighted[:-1], float(unweighted[-1]))
    for mode in ("plain", "screen", "table", "retry"):
        row = min(p for s, b in grid for p in plans(s, b, mode))
        calls, negative, s, b, draws, cap, r, hit, rho, good, bad = row
        depth = s+b+2
        seeds = draws+(cap-1)*RETRIES
        bits = draws*(2*K-D_BITS-depth)+seeds*((1 << depth) if mode == "table" else 2*FIELD_BITS)
        screen = (draws*strike_seconds(s, b) if mode in ("screen", "table")
                  else cap*F(52, 10**6)*len(SMALL_PRIMES))
        print(mode, "calls, s,b, draws, cap, r, floor, hit, rho, good, bad",
              calls, s, b, draws, cap, r, *map(float, (-negative, hit, rho, good, bad)))
        print("Moments", *map(float, moments(s, b)))
        print("Seeds, random bits, screen seconds, remaining seconds/call",
              seeds, bits, float(screen), *(float((days*86400-screen)/calls) for days in DAYS))
        if mode in ("screen", "retry"):
            assert calls < 1500 and -negative > F(1, 2)


if __name__ == "__main__":
    production = Field(FIELD_BITS)
    assert projected(production, 0, 1, 0) and not projected(production, 0, 1, 1)
    support_check(4, 4)
    support_check(8, 8)
    rng = Random(8675309)
    grid_check(7, 4, 3, 1, rng)
    grid_check(8, 3, 4, 2, rng)
    fold_check(7, 4, 3, 1)
    fold_check(8, 3, 4, 2)
    prices()
