"""Direct orbit averages, joint output phases and the one-variable stationary lift."""

from collections import Counter
from itertools import product

import numpy as np

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear import forms
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow import chi, rows, solutions


def times(z, w):
    a, b = z
    c, d = w
    return a*c+2*b*d, a*d+b*c


def ratio(z, w, mod):
    c, d = w
    inv = pow(int(c*c-2*d*d), -1, mod)
    return tuple(v*inv % mod for v in times(z, (c, -d)))


def relative(x, y, h, a, c, q):
    r, s = ratio((h*x, -h*y), (a, c), 8*q)
    assert r % 4 == 1 and s % 4 == 0
    return r, s


def numerator(x, y, a, c, root):
    z = root[0]-1, root[1]
    return times(times((x, y), (a, c)), times(z, z))[0]


def fixed(x, y, h, a, q, roots):
    norm = x*x-2*y*y
    c = -h*y
    for j in range(3, q.bit_length()+3):
        value = h*h*norm*(2*a*c*x+y*(a*a+2*c*c))+y*(a*a-2*c*c)**2
        assert value % (1 << j) == 0
        if value & (1 << j):
            c += 1 << (j-1)
    root = relative(x, y, h, a, c, q)
    v, w = times(root, root)
    t, error = times((x, y), (v-1, w))
    assert t % 8 == 0 and error % (8*q) == 0
    phase = numerator(x, y, a, c, root)
    assert phase % 8 == 0
    divisor = times(times((x, y), (x, y)), times((v, w), root))
    d = ratio((-h*norm, 0), divisor, q)[0]
    gauss = roots[(4*d*np.arange(q//4)**2) % q].mean()
    return 1j*chi(-3*h)*2**2.5/q*(-1)**(t//8)*roots[(phase//4) % q]*gauss


def pointwise(x, y, h, v, w, q, roots):
    if (v | w) % 2:
        return 0j
    alpha, beta = ratio((v//2, w//2), (x, y), q)
    a = b = 0
    for _ in range(q.bit_length()):
        a, b = (alpha-2*a*a-4*b*b) % q, (beta-4*a*b) % q
    norm = x*x-2*y*y
    real = norm*(1+4*a)
    return (-1 if q == 32 else 1)*1j*chi(-3*real*h)*2**3.5/q*roots[(2*h*norm*a) % q]


def orbit(q, base, h, stats):
    x, y = (v//2 for v in forms(base))
    roots = np.exp(2j*np.pi*np.arange(q)/q)
    v, w = np.indices((q, q), dtype=np.int64).reshape(2, -1)
    # First two coordinates of the input vary independently, covering every output pair.
    points = np.array((base[0]+4*v, base[1]+4*w, np.full_like(v, base[2]), np.full_like(w, base[3])))
    xx, yy = forms(points)
    i, j = ((xx//2-x)//4) % q, ((yy//2-y)//4) % q
    assert np.unique(i*q+j).size == q*q
    centers = np.array(solutions(base, q.bit_length()-1, v, w))
    ax, by = rows(centers)
    gradient = x*np.array(ax)-2*y*np.array(by)
    origin = (centers*gradient).sum(axis=0)
    direct = np.zeros((q, q), dtype=complex)
    for start in range(0, q*q, 32):
        part = slice(start, start+32)
        values = (points[:, part].T@gradient-origin)//4
        direct[i[part], j[part]] = roots[(h*values) % q].mean(axis=1)
    joint = np.fft.fft2(direct)/(q*q)
    sliced = np.fft.fft(direct[:, 0])/q
    for a in range(q):
        on = (a-h*x) % 4 == 0
        target = fixed(x, y, h, a, q, roots) if on else 0j
        assert abs(sliced[a]-target) < 1e-9
        stats["fixed"] += 1
        for b in range(q):
            expected = pointwise(x, y, h, a, b, q, roots)
            assert abs(direct[a, b]-expected) < 1e-9
            stats["orbital"] += 1
            if q == 32:
                stats["level five errors"] += abs(direct[a, b]+expected) > 1e-9
            value = 0j
            if on and (b+2*h*y) % 8 == 0:
                c = b//2
                root = relative(x, y, h, a, c, q)
                phase = numerator(x, y, a, c, root)
                assert phase % 4 == 0
                value = -32/(q*q)*roots[(phase//4) % q]
                stats["active joint"] += 1
            assert abs(joint[a, b]-value) < 1e-9
            stats["joint"] += 1
            stats["omitted sign"] += abs(joint[a, b]+value) > 1e-9


if __name__ == "__main__":
    totals = Counter()
    for eps, delta in product((0, 1), repeat=2):
        orbit(32, (1, 2*eps, 1, 2*delta), 1+2*eps+4*delta, totals)
    orbit(64, (5, -2, 1, 4), 7, totals)
    print("Orbit controls", dict(totals))
