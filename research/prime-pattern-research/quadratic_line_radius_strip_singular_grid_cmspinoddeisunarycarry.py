"""One shared product in the low-index quotient with a cyclic high variable."""

from collections import Counter
from math import isqrt
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeisternary import triangular_product
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids, physical
from theta_decode import Field, powers


def unary(scale, length, low):
    terms = []
    for i in range(isqrt(2*length)+1):
        m = scale*i*(i+1)//2
        if m >= length:
            break
        terms.append(divmod(m, low))
    return terms


def folded(a, b, length, low):
    left = unary(a, length, low)
    right = unary(b, length, low)
    exact = [0]*low
    broken = [0]*low
    for u, r in left:
        for v, s in right:
            carry, index = divmod(r+s, low)
            exact[index] ^= 1 << (u+v+carry)
            broken[index] ^= 1 << (u+v)
    # A separate reference uses the original unwrapped triangular product.
    direct = triangular_product(length, a, b)
    for m, bit in enumerate(direct):
        h, r = divmod(m, low)
        assert exact[r] >> h & 1 == bit
    buckets = [max(Counter(r for _, r in terms).values()) for terms in (left, right)]
    return exact, broken, buckets


def word(batch, size, q, data, tags, stats):
    unit = size//(4*q)
    low = 2*unit*unit
    period = 2*q*q
    rank = result = short = dropped = unmasked = 0
    exact, broken, _ = data
    for x0, y0 in batch:
        for y in (y0, y0+3*size//8):
            for origin in (x0-size, x0):
                real = [j for j in range(q) if max(size*size//8, y*y+1) <=
                        2*y*y-(origin+4*unit*j)**2 < size*size]
                if not real:
                    continue
                first, last = real[0], real[-1]
                for j in range(q):
                    address = (2*y*y-origin*origin-7)//8-unit*origin*j
                    top, r = divmod(address, low)
                    k = (top-j*j) % period
                    tag = tags[(rank+j-first) % len(tags)]
                    if exact[r] >> k & 1:
                        unmasked ^= tag
                    if not first <= j <= last:
                        continue
                    assert top-j*j == k < q*q
                    stats["selected"] += 1
                    stats["high aliases"] += exact[r] >> (k+q*q) & 1
                    if exact[r] >> k & 1:
                        result ^= tag
                    if (exact[r] ^ (exact[r] >> (q*q))) >> k & 1:
                        short ^= tag
                    if broken[r] >> k & 1:
                        dropped ^= tag
                rank += len(real)
    return result, short, dropped, unmasked


def check(wheel, k, d, s):
    q, size = 1 << s, wheel << k
    low = 2*(size//(4*q))**2
    length = size*size//8
    assert length == low*q*q
    inputs = list(grids(size, q, d, wheel))
    tables = [folded(a, b, length, low) for a, b in ((1, 6), (4, 3))]
    field = Field(8)
    tags = powers(field, field.generator(85), 85)
    stats = Counter()
    for i in range(0, len(inputs), 2):
        batch = [inputs[i], inputs[(i+1) % len(inputs)]]
        _, answer = physical(batch, size, q, tags, stats)
        for data in tables:
            result, short, dropped, unmasked = word(batch, size, q, data, tags, stats)
            assert result == answer
            stats["words"] += 1
            stats["short"] += short != answer
            stats["dropped"] += dropped != answer
            stats["unmasked"] += unmasked != answer
    print("Shape, max bucket sizes, direct coefficients", (wheel, k, d, s),
          [data[2] for data in tables], 2*length, dict(stats))
    return stats


def invert(r, scale, low, length, bits):
    """Return an occupied high quotient, lifting one bit at a time."""
    two_part = scale & -scale
    if r % two_part:
        return None
    modulus = 1 << (bits-1)
    assert low % (two_part*modulus) == 0
    v = r//two_part * pow(scale//two_part, -1, modulus) % modulus
    square = 8*v+1
    root = 1
    for b in range(3, bits+2):
        if (root*root-square) >> b & 1:
            root += 1 << (b-1)
    assert (root*root-square) % (1 << (bits+2)) == 0
    root = min(root, (1 << (bits+1))-root)
    n = (root-1)//2
    m = scale*n*(n+1)//2
    if m >= length or m % low != r:
        return None
    return m//low


def singleton():
    size = 5 << 13
    low, length = 2*(size//16)**2, size*size//8
    rng = Random(3751)
    checked = changes = occupied = 0
    for scale in (1, 3, 4, 6):
        terms = unary(scale, length, low)
        lookup = {r: h for h, r in terms}
        assert len(lookup) == len(terms)
        occupied += len(terms)
        for h, r in terms[::127]:
            assert invert(r, scale, low, length, 16) == h
            changed = r ^ (1 << 18)
            assert changed < low and changed not in lookup
            assert invert(changed, scale, low, length, 16) is None
            changes += 1
        for _ in range(256):
            r = rng.randrange(low)
            assert invert(r, scale, low, length, 16) == lookup.get(r)
            checked += 1
    print("Singleton terms, occupied and altered pairs, random checks", occupied, changes, checked)


if __name__ == "__main__":
    singleton()
    total = Counter()
    for parameters in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        total.update(check(*parameters))
    assert all(total[name] for name in ("short", "dropped", "unmasked"))
