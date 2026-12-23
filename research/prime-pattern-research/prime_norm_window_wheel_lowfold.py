"""Weighted low-bit squares, exact folded lifts, and local kernel checks."""

from collections import Counter
from itertools import product
from math import gcd
from random import Random

from prime_norm_window_wheel_narrowfold import MAX_U, R, limit, old


def shifted(z, exponent, u, modulus):
    # Translate a single Y exponent after removing whole blocks Y^g=L.
    a, b = z, 0
    for _ in range(exponent % 6):
        a, b = -b, a-u*b
    return a % modulus, b % modulus


def phase_square(x, r, u, bits, fault=None):
    n = len(x)//2
    g = gcd(n, r)
    m = n//g
    lam = pow(-(r//g), -1, m)
    modulus = 1 << bits
    small = 2 if fault == "one" else modulus//2
    stride = 4*g-1
    phases = []
    packed = [0]*(stride*m)
    for j in range(n):
        t = -(r//g)*j % m
        q = (j-lam*t)//m
        block, col = divmod(q, g)
        phases.append((t, col, block))
        for arm in range(2):
            a, b = shifted(x[j+arm*n], block+arm, u, small)
            for row, value in enumerate((a, b)):
                pos = t*stride+col+row*g
                packed[pos] = (packed[pos]+value) % small
    assert len({(t, col) for t, col, _ in phases}) == n
    width = (2*n*(small-1)**2).bit_length()
    word = sum(z << (i*width) for i, z in enumerate(packed))
    square = word*word
    result = [0]*(2*n)
    for t in range(2*m-1):
        overflow, phase = divmod(t, m)
        if overflow and fault == "weight":
            continue
        for col in range(stride):
            coefficient = (square >> ((t*stride+col)*width)) % modulus
            if not coefficient:
                continue
            q = col+(lam*overflow if fault != "twist" else 0)
            j = (lam*phase+q*m) % n
            dest, offset, base = phases[j]
            assert dest == phase and q % g == offset
            degree = q//g-base-1
            a, b = shifted(coefficient << overflow, degree, u, modulus)
            result[j] = (result[j]+a) % modulus
            result[j+n] = (result[j+n]+b) % modulus
    return result


def grid():
    rng = Random(20261220345)
    counts = Counter()
    for n in range(2, 24):
        for r in range(3*n, 5*n):
            e = [(r*j+n-1)//n for j in range(4*n)]
            for site in range(n):
                direct = sum(e[j]+e[(site-j) % n] == e[j+(site-j) % n]
                             for j in range(n))
                assert direct == (-r*site) % n+gcd(n, r)
                counts["phases"] += 1
            for u in (3, -9, 15, -21):
                x = [rng.randrange(-128, 128) for _ in range(2*n)]
                target = old.direct(x, e, u)
                for bits in (2, 3):
                    exact = [z % (1 << bits) for z in target]
                    assert phase_square(x, r, u, bits) == exact
                    counts["squares"] += 1
                    counts["coefficients"] += 2*n
                    for fault in ("weight", "twist", "one"):
                        if bits == 2 and fault == "one":
                            continue
                        if phase_square(x, r, u, bits, fault) != exact:
                            counts[fault, bits] += 1
    print("grid", dict(counts))


def kernel():
    counts = Counter()
    for bits, u, carry, scale in product((2, 3), (1, 3, 5, 7), (0, 1), (1, 2)):
        q = 1 << (bits-1)
        if carry:
            a, b = (1, 0, 0, -1), (0, 1, 1, -u)
        else:
            a, b = (-u, 1, 1, 0), (-1, 0, 0, 1)
        for matrix in (a, b, tuple(x+y for x, y in zip(a, b))):
            xx, xy, yx, yy = matrix
            assert (xx*yy-xy*yx) % 2 == 1
            periods = 0
            for x, y, z, w in product(range(q), repeat=4):
                derivatives = (xx*z+xy*w, yx*z+yy*w, xx*x+yx*y, xy*x+yy*y)
                stationary = all(scale*v % q == 0 for v in derivatives)
                assert stationary == all(scale*v % q == 0 for v in (x, y, z, w))
                periods += stationary
                counts["shifts"] += 1
            assert periods == gcd(q, scale)**4
            counts["forms"] += 1
    print("kernel", dict(counts))


def costs():
    n = 1 << 22
    q = (99169*(1 << 128)//100000) | 1
    bound = limit(n, R, MAX_U)
    assert 2*q < bound < 4*q
    for v in (-4*q+1, -2*q, -1, 0, 1, 2*q, 4*q-1):
        residue = v % q
        lift = residue+q*((v % 8-residue)*pow(q, -1, 8) % 8)
        assert (lift if lift < 4*q else lift-8*q) == v
    assert (-4*q) % (8*q) == (4*q) % (8*q)
    g = gcd(n, R)
    stride = 4*g-1
    slots = (n//g-1)*stride+2*g
    bits = (2*n*9).bit_length()
    input_bytes = (slots*bits+7)//8
    output_bytes = (2*slots*bits+7)//8
    traffic = 2*(input_bytes+output_bytes)
    aux = traffic/320e9
    price = .0066899224*128/(9*92)
    savings = price/4
    print("Q ratio, g, slots, bits", bound/q, g, slots, bits)
    print("input, output, traffic bytes", input_bytes, output_bytes, traffic)
    print("ideal savings, aux I/O, ms", savings*1000, aux*1000)
    for size, extra in ((8.25, 0), (8, 0), (8, aux)):
        steps = 9_287_794
        fixed = 1000+2**27*.001+8*(2**27+steps)/320e9+75*86400+steps*1.06+1.09
        total = fixed+(steps+1)*(2*R-1)*(price*size+extra)
        print("width, aux, TF14 years", size, extra, total/31557600)


if __name__ == "__main__":
    kernel()
    costs()
    grid()
