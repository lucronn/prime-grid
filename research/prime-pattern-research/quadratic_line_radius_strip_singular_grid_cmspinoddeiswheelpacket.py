"""Exact center-group quadrature checks over the prime field of order 65537."""

from collections import Counter
from fractions import Fraction
from math import factorial

import numpy as np

FIELD = 65537


def mul(x, y, n):
    a, b = x
    c, d = y
    return (a*c+2*b*d) % n, (a*d+b*c) % n


def cosine(z, n):
    # (Re_delta exp(4 delta z)-1)/8, delta^2=-3, in Z[sqrt(2)].
    square = mul(z, z, n)
    power = (1, 0)
    a = b = 0
    for j in range(1, n.bit_length()):
        c = Fraction((-48)**j, 8*factorial(2*j))
        coeff = c.numerator*pow(c.denominator, -1, n) % n
        power = mul(power, square, n)
        a = (a+coeff*power[0]) % n
        b = (b+coeff*power[1]) % n
    return a, b


def solution(z, n, x, y, u):
    b, c = cosine(z, n)
    delta = (x*x-2*y*y) % n
    inv = pow(delta, -1, n)
    w = r = t = 0
    # Solve r+t sqrt(2)+4(r+t sqrt(2))^2=w/(x+y sqrt(2))
    # together with the translated real bin, eliminating the linear term in w.
    for _ in range(n.bit_length()):
        rr = (r*r+2*t*t) % n
        rt = 2*r*t % n
        nonlinear = b+8*(b*r+2*c*t)-4*rr
        w = (u-pow(x, -1, n)*delta*nonlinear) % n
        r = (x*inv*w-4*rr) % n
        t = (-y*inv*w-4*rt) % n
    assert not np.any((r+4*(r*r+2*t*t)-x*inv*w) % n)
    assert not np.any((t+8*r*t+y*inv*w) % n)
    assert not np.any((delta*(b+r+8*(b*r+2*c*t))-x*u) % n)
    return w


def transform(data, axis, roots):
    size = data.shape[axis]
    # Negative sign, unnormalized. The two dimensions use the same root table.
    idx = np.arange(size)
    rev = np.zeros(size, dtype=np.int64)
    for _ in range(size.bit_length()-1):
        rev = 2*rev+idx % 2
        idx //= 2
    out = np.take(np.moveaxis(data, axis, -1), rev, axis=-1).copy(order="C")
    half = 1
    while half < size:
        blocks = out.reshape(-1, 2*half)
        left = blocks[:, :half].copy()
        twiddle = roots[(-np.arange(half)*(len(roots)//(2*half))) % len(roots)]
        right = blocks[:, half:]*twiddle % FIELD
        blocks[:, :half] = (left+right) % FIELD
        blocks[:, half:] = (left-right) % FIELD
        half *= 2
    return np.moveaxis(out, -1, axis)


def check(p, x, y, stats):
    n = 1 << p
    s = p//2+1
    r = s-3
    length = 1 << r
    stride = n >> s
    a, b = np.indices((n//2, n//4), dtype=np.int64)
    f = solution((a, b), n, x, y, 0)
    derivative = (solution((a, b), n, x, y, stride)-f) % n
    assert not np.any((derivative-stride) % (8*stride))
    assert np.array_equal(derivative, derivative[a % length, b % length])
    assert np.array_equal(f[:3, :3], solution((a[:3, :3]+n//2, b[:3, :3]), n, x, y, 0))
    assert np.array_equal(f[:3, :3], solution((a[:3, :3], b[:3, :3]+n//4), n, x, y, 0))
    for shift in (n//2, -n//8+5*stride, -n//8-3*stride):
        expected = (f+derivative*(shift//stride)) % n
        assert np.array_equal(expected, solution((a, b), n, x, y, shift))
        stats["implicit shifts"] += f.size
    unit = pow(3, (FIELD-1)//n, FIELD)
    roots = np.array([pow(unit, j, FIELD) for j in range(n)], dtype=np.int64)
    assert roots[n//2] == FIELD-1
    base = transform(transform(roots[f], 0, roots), 1, roots)
    assert np.all(base)
    # The frequency of the surviving low coset is determined by two large shifts.
    small_a, small_b = np.indices((length, length))
    residue = f[small_a, small_b]
    i = (f[small_a+n//(2*length), small_b]-residue) % n
    j = (f[small_a, small_b+n//(4*length)]-residue) % n
    assert not np.any((i | j) % (n//length))
    selected = i//(n//length)*length+j//(n//length)
    assert len(np.unique(selected)) == length**2
    inverse = np.argsort(selected.ravel())
    pick = inverse[(a % length)*length+b % length]
    for start, slots, step in ((-4, 8, 1), (-3, 4, 2), (0, 1, 8)):
        weight = np.zeros_like(f)
        for index in range(start, start+slots*step, step):
            shift = 5*index-(n//8)//stride
            weight += 2*roots[(shift*derivative) % n]
        weight %= FIELD
        actual = transform(transform(roots[f]*weight % FIELD, 0, roots), 1, roots)
        sampled = weight[:length, :length].ravel()[pick]
        assert np.array_equal(actual, base*sampled % FIELD)
        assert np.all(actual)
        stats["Fourier coefficients"] += f.size
        stats["wrong constant"] += int(np.count_nonzero(actual != base*weight[0, 0] % FIELD))
    for d in np.unique(derivative):
        assert sum(int(roots[(5*j*d) % n]) for j in range(1 << s)) % FIELD == 0
        stats["full periods"] += 1


if __name__ == "__main__":
    totals = Counter()
    for shape in ((8, 1, 2), (8, 5, 4), (10, 17, 6)):
        check(*shape, totals)
    print("Packet controls", dict(totals))
