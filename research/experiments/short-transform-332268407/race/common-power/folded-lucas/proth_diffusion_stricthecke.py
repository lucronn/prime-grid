"""Check weighted fourth sections and equal-residue witnesses on both cutoff sides."""

from math import gcd, isqrt
from time import process_time

from flint import ctx

from proth_diffusion_unfold import HEIGHTS, L, triangle


def weighted_theta(a, period, size):
    """Each coefficient is a vector of the signed-index residue counts modulo two."""
    result = [0]*size
    radius = isqrt(4*size)+a+1
    maximum = 4*size-1+a*a//4
    for b in range(1, maximum//(16*a)+1):
        for j in range(1-b, b+1):
            shift = 256*(b*b-j*j)+16*a*j
            if shift > maximum:
                continue
            for ell in range(-radius, radius+1):
                degree = ell*ell+a*ell+shift
                if degree < 4*size and degree % 4 == 0:
                    assert degree >= 0
                    result[degree//4] ^= 1 << ((ell+16*j) % period)
    return result


def weighted_unfold(a, period, size):
    """Separate the central shift from all nonzero signed shifts."""
    central = [0]*size
    other = [0]*size
    for n in range(1, (4*size-1)//a+1):
        for sign, first in ((1, a), (-1, 32-a)):
            label = 1 << ((sign*n) % period)
            for nd in range(n*first, 4*size, 32*n):
                if (n*n+nd) % 4:
                    continue
                radius = isqrt(4*size-1-nd)
                for b in range(-((radius-n)//16), (n+radius)//16+1):
                    degree = ((n-16*b)**2+nd)//4
                    row = other if b else central
                    row[degree] ^= label
    return central, other


def divisor_sides(a, period, size):
    result = [0]*size
    for m in range(1, size):
        for sign in (1, -1):
            for v in range((4*m+sign*a) % 32, (size-1)//m+1, 32):
                label = 4*sign*m if v > 4*m else -sign*v
                result[m*v] ^= 1 << (label % period)
    return result


def reflection_orbits(a, period):
    """Close each active residue under every fixed-j reflection."""
    active = {n for n in range(period) if n*(n+a) % 4 == 0}
    count = 0
    while active:
        seed = min(active)
        orbit = {seed}
        pending = [seed]
        while pending:
            n = pending.pop()
            for j in range(max(1, period//32)):
                partner = (32*j-n-a) % period
                if partner not in orbit:
                    orbit.add(partner)
                    pending.append(partner)
        modulus = min(period, 32)
        residues = {seed % modulus, (-seed-a) % modulus}
        assert orbit == {n for n in range(period) if n % modulus in residues}
        active -= orbit
        count += 1
    return count


def check_sections(size=1024, period=128):
    even_labels = sum(1 << n for n in range(0, period, 2))
    for a in range(1, 16, 2):
        central, other = weighted_unfold(a, period, size)
        assert weighted_theta(a, period, size) == other
        assert divisor_sides(a, period, size) == central
        strict_triangle = sum(((row & even_labels).bit_count() % 2) << degree
                              for degree, row in enumerate(other))
        assert triangle(4, a, 1, size) == strict_triangle
        counts = [reflection_orbits(a, 1 << b) for b in range(4, 9)]
        assert counts == [4, 8, 8, 8, 8]
    print("Weighted coefficient bits per identity", 8*size*period)
    print("Reflection orbit counts for periods 16 through 256", counts)


def auxiliary_divisor(c, residue, modulus):
    """Find p in the given odd class with a unit square root of c modulo p."""
    sign = 1 if residue % 4 == 1 else -1
    y = 4 if (sign*residue) % 8 == 1 else 2
    if sign < 0:
        while y <= 4*modulus:
            y *= 3
    square = sign*residue+c*y*y
    assert square % 8 == 1
    root = 1
    step = 8
    while step < modulus:
        if (root*root-square) % (2*step):
            root += step//2
        step *= 2
    x = next(root+j*modulus for j in (1, 2, 3)
             if gcd(root+j*modulus, 3*c) == 1)
    p = sign*(x*x-c*y*y)
    assert 1 < p < 1024*modulus**2 and p % modulus == residue
    z = x*pow(y, -1, p) % p
    assert gcd(z, p) == 1 and (z*z-c) % p == 0
    return p, z


def combined_root(c, p, z, r, w):
    """Lift across common prime powers before using the coprime CRT."""
    while (overlap := gcd(p, r)) > 1:
        digit = ((c-z*z)//p)*pow(2*z, -1, overlap) % overlap
        z += p*digit
        p *= overlap
        r //= overlap
    return z+p*(((w-z)*pow(p, -1, r)) % r)


def witness(c, half, modulus, i0, m0, v0, materialize):
    bits = modulus.bit_length()-1
    assert half >= 6*bits+21
    scale = gcd(i0, modulus)
    odd = i0//scale if i0 else 1
    unit = -odd*odd*pow(v0, -1, modulus) % modulus
    assert scale*scale*unit % modulus == m0
    p, z = auxiliary_divisor(c, unit, modulus)
    r, w = auxiliary_divisor(c, v0, modulus)
    root = combined_root(c, p, z, r, w)
    assert (root*root-c) % (p*r) == 0
    scaled = pow(2, half-(scale.bit_length()-1), p*r)*root % (p*r)
    j = odd+modulus*((scaled-odd)*pow(modulus, -1, p*r) % (p*r))
    i = scale*j
    base = scale*scale*p
    assert i % modulus == i0 and i < scale*p*r*modulus
    assert i.bit_length() < half
    check_mod = base*r*modulus
    assert (c*pow(2, 2*half, check_mod)-i*i-base*r) % check_mod == 0
    if materialize:
        target = c << (2*half)
        factor, remainder = divmod(target-i*i, base*r)
        assert remainder == 0 and factor % modulus == 1
        for m, v, strict in ((base, r*factor, True), (base*factor, r, False)):
            assert i*i+m*v == target and min(i, m, v) > 0
            assert (m % modulus, v % modulus) == (m0, v0)
            assert (v-4*m) % 32 in (1, 31) and (v > 4*m) == strict


def check_witnesses():
    half = (L+1)//2
    assert 2*half == 166_096_402
    print("Guaranteed bits at the four heights", (half-21)//6)
    for bits in (5, 6, 7, 12, 32, 128):
        modulus = 1 << bits
        count = 0
        indices = range(modulus) if bits <= 7 else (0, 1, 2, 3, modulus//2, modulus-1)
        for i in indices:
            for v in range(1, modulus if bits <= 7 else 32, 2):
                m = -i*i*pow(v, -1, modulus) % modulus
                if (v-4*m) % 32 not in (1, 31):
                    continue
                for c in HEIGHTS:
                    witness(c, 6*bits+21, modulus, i, m, v, True)
                    witness(c, half, modulus, i, m, v, False)
                    count += 1
        print("Bits and classes across the four heights", bits, count)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_sections()
    check_witnesses()
    print("CPU seconds", round(process_time()-start, 4))
