"""Joint shifted sections, isolated primes and the finite moment bounds."""

from cmath import exp
from collections import Counter
from itertools import product
from math import gcd, isqrt, log, pi

from quadratic_line_radius_strip_singular_grid_cmspinoddeisternary import triangular_product
from structure import primes_through
from theta_decode import Field, powers


def starts(wheel):
    t = 64*wheel
    stride, height = t//4, 3*t//8
    for y in range(t//4, t//4+height, 2):
        if not y % 3:
            continue
        for x in range(1, stride, 4):
            n = 2*y*y-x*x
            if (n+1) % 16 == 8 and gcd(n, wheel) == 1:
                yield x, y


def slots(t, start):
    """Return norm, active status and the exact plus two altered shifts."""
    x, y = start
    stride, height = t//4, 3*t//8
    j = stride//4
    base = (2*y*y-x*x-7)//8
    translation = 3*(y+3*j)
    for row in (0, 1):
        for i in range(-4, 4):
            u, v = x+i*stride, y+row*height
            n = 2*v*v-u*u
            if abs(u) >= v or not t*t//8 <= n < t*t:
                continue
            m = base+j*(row*translation-x*i-2*j*i*i)
            assert n == 8*m+7
            yield n, u % 3 != 0, m, m-row*j*translation, m+2*j*j*i*i


def square_pairs(t):
    parity = bytearray(t*t//8)
    for v in range(1, isqrt(t*t//6)+1, 2):
        for u in range(1, isqrt(t*t-6*v*v)+1, 2):
            parity[(u*u+6*v*v-7)//8] ^= 1
    return parity


def section(slots, tags, binary, step, column):
    result = [0]*((len(binary)-1)//step+1)
    for slot, tag in zip(slots, tags):
        m = slot[column]
        for k in range(max(0, (m-len(binary))//step+1), min(m//step+1, len(result))):
            if binary[m-k*step]:
                result[k] ^= tag
    return result


def check_wheel(wheel, tags):
    t = 64*wheel
    direct = square_pairs(t)
    product_bits = triangular_product(len(direct), 1, 6)
    assert direct == product_bits
    primes = set(primes_through(t*t))
    grids = list(starts(wheel))
    stats = Counter()
    assert len(grids) % 2 == 0
    for k in range(0, len(grids), 2):
        batch = [s for grid in grids[k:k+2] for s in slots(t, grid)]
        assert len(batch) <= len(tags)
        active = sorted(((n, tags[r]) for r, (n, live, *_) in enumerate(batch) if live),
                        reverse=True)
        largest, tag = active[0]
        gap = largest-active[1][0]
        stats["slots"] += len(batch)
        stats["holes"] += len(batch)-len(active)
        for step in (3*t//16, 6*t//16):
            expected = [0]*((len(direct)-1)//step+1)
            for rank, (n, *_) in enumerate(batch):
                for offset in range(0, n, 8*step):
                    if direct[(n-offset-7)//8]:
                        expected[offset//(8*step)] ^= tags[rank]
            actual = section(batch, tags, product_bits, step, 2)
            assert expected == actual
            stats["sections"] += 1
            stats["coefficients"] += len(actual)
            stats["wrong height"] += section(batch, tags, product_bits, step, 3) != actual
            stats["linear only"] += section(batch, tags, product_bits, step, 4) != actual
            for prime in range(largest % (8*step), gap, 8*step):
                if prime in primes:
                    assert actual[(largest-prime)//(8*step)] == tag
                    stats["isolated primes"] += 1
    assert stats["wrong height"] and stats["linear only"] and stats["isolated primes"]
    print("Wheel", wheel, dict(stats))


def character_moment(wheel):
    modulus, cutoff = 24*wheel, 4096
    indices = list(product(range(2), range(2), range(2), range(wheel-1)))
    generator = 2 if wheel == 5 else 3
    residues = {(3**a*5**b % 8, 2**c % 3, pow(generator, d, wheel)): (a, b, c, d)
                for a, b, c, d in indices}
    sums = dict.fromkeys(indices, 0.0)
    for p in primes_through(cutoff):
        if gcd(p, modulus) == 1:
            key = residues[p % 8, p % 3, p % wheel]
            sums[key] += log(p)*(p/cutoff)**2*(1-p/cutoff)
    main = cutoff/12
    variance = sum((s-main/len(indices))**2 for s in sums.values())
    energy = 0
    for a, b, c, d in indices:
        value = sum(s*(-1)**(a*i+b*j+c*k)*exp(2j*pi*d*l/(wheel-1))
                    for (i, j, k, l), s in sums.items())
        if a == b == c == d == 0:
            value -= main
        energy += abs(value)**2
    relative = abs(energy/len(indices)-variance)/variance
    print("Modulus, characters, Parseval relative error", modulus, len(indices), relative)
    assert relative < 1e-10


def divisor_moment():
    limit = 4096
    tau = [0]*(limit+1)
    lower_sum = [0]*(limit+1)
    for d in range(1, limit+1):
        for n in range(d, limit+1, d):
            tau[n] += 1
    for d in range(1, limit+1):
        for n in range(d, limit+1, d):
            if d**8 <= n**5:
                lower_sum[n] += tau[d]**4
    assert all(tau[n]**2 <= 64*lower_sum[n] for n in range(1, limit+1))
    print("Divisor inequalities", limit)


def production():
    k, d, wheel_bits = 166490646, 111490646, 47693
    depth = 2*k-d-2000-wheel_bits-5
    modulus_bits = depth+wheel_bits+5
    support_bits = 2*k-2-660-modulus_bits-33
    # Cauchy, including the grid population and the 681 draws.
    risk_twice = 2*(10+17+8)+455+1+220+660+d+modulus_bits-(2*k-2)
    assert 681*2*2**15 < 2**26 and 2*26+2+14-330 < -260
    assert 5*(2*k) < 8*(2*k-2-d)
    assert 1+2*k*.694 < 2**28 and 7+16*28 == 455
    assert risk_twice <= -2*290 and support_bits == d+1305
    assert depth-d+3 > 109000000
    print("Depth, extra bits, support bits, twice log2 failure bound",
          depth, depth-d+3, support_bits, risk_twice)


if __name__ == "__main__":
    production()
    divisor_moment()
    field = Field(8)
    tags = powers(field, field.generator(85), 85)
    for wheel in (5, 7):
        character_moment(wheel)
        check_wheel(wheel, tags)
