"""Direct physical graph, stationary phase and odd scalar trace controls."""

from collections import Counter
from itertools import product
from math import pi

import numpy as np


def form(a, r, c, s, eps, delta):
    u, v, w, z = 4*a+1, 4*r+2*eps, 4*c+1, 4*s+2*delta
    x = (v*v+2*u*v-u*u-3*(z*z+2*w*z-w*w))//2
    y = (u*u+v*v+3*(w*w+z*z))//2
    grad = (x*(v-u)-2*y*u, x*(u+v)-2*y*v,
            -3*x*(z-w)-6*y*w, -3*x*(w+z)-6*y*z)
    return (x*x-2*y*y-1)//8, grad


def graph(a, r, c, chart, period):
    s = 0
    for j in range(period.bit_length()-1):
        value, _ = form(a, r, c, s, *chart)
        s += (value+period//2) & (1 << j)
    value, grad = form(a, r, c, s, *chart)
    assert np.all((value+period//2) % period == 0)
    return s, grad


def determinant(matrix):
    a, b, c = matrix
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def hessians(chart):
    mod = 4096
    for a, r, c, s in product(range(4), repeat=4):
        value, grad = form(a, r, c, s, *chart)
        # Recover the parameter Hessian from the degree-three gradient
        # by exact centered differences with two step sizes.
        point = [a, r, c, s]
        hessian = []
        for index in range(4):
            differences = []
            for step in (1, -1, 2, -2):
                other = point.copy()
                other[index] += step
                differences.append(form(*other, *chart)[1])
            row = [8*(p-m)-(q-n) for p, m, q, n in zip(*differences, strict=True)]
            assert all(t % 12 == 0 for t in row)
            hessian.append([t//12 for t in row])
        inv = pow(grad[3], -1, mod)
        slope = [-t*inv % mod for t in grad[:3]]
        matrix = []
        for i in range(3):
            row = []
            for j in range(3):
                entry = (hessian[i][j]+slope[i]*hessian[3][j]+slope[j]*hessian[i][3]
                         +slope[i]*slope[j]*hessian[3][3])
                row.append(-inv*entry % mod)
            matrix.append(row)
        assert all(t % 8 == 0 for row in matrix for t in row)
        assert determinant(matrix) % mod == 4608*(8*value+1)**3*inv**5 % mod
        assert determinant(matrix) % 1024 == 512


def phase(h, chart, j):
    """Use only one odd fourth root, without solving a critical point."""
    period = 1 << j
    delta = 1-4*period
    m = 256*period
    a, r, c, s = h
    third = pow(3, -1, 4*m)
    u4 = r*r+2*r*a-a*a-third*(s*s+2*c*s-c*c)
    v4 = a*a+r*r+third*(c*c+s*s)
    assert u4 % 4 == v4 % 4 == 0
    ratio = ((u4//4)**2-2*(v4//4)**2)*pow(delta, -3, m) % m
    assert ratio % 16 == 1
    root = 1
    for bit in range(2, j+4):
        if (root**4-ratio) & (1 << (bit+2)):
            root += 1 << bit
    if (root*(1+2*chart[1])-s) % 4:
        root = -root
    assert (root**4-ratio) % (period*16) == 0
    num = 2*root*delta-a-2*chart[0]*r-c-2*chart[1]*s
    assert num % 4 == 0
    stationary = (num//4) % period
    if j % 2 == 0:
        offset = (1 if -root % 4 == 1 else -1)*(period//8)
    else:
        offset = -root*(period//8)+(period//2 if j == 5 else 0)
    return (stationary+offset) % period


def terminal(chart, j, stats):
    period = 1 << j
    # Directly sum all points through j=5. For larger powers, sum whole
    # congruence classes by the linear term at half precision.
    side = period if j <= 5 else 1 << ((j+1)//2)
    coords = np.indices((side,)*3, dtype=np.int64).reshape(3, -1)
    s, grad = graph(*coords, chart, period)
    roots = np.exp(2j*pi*np.arange(period)/period)
    amplitude = 2**(-1.5*(j-3))
    slope = [int(g[0])*pow(int(grad[-1][0]), -1, 8) % 8 for g in grad[:3]]
    if j == 4:
        directions = list(product(range(2), repeat=3))
    else:
        directions = [(0, 0, 0), (1, 0, 1), (2, 5, 3), (9, 3, 11), (31, 31, 31)]
    for direction in directions:
        base = [(u+8*t) % period for u, t in zip(slope, direction, strict=True)]
        pivots = range(1, period, 2) if j == 4 else (1, 3, 5, period-1)
        for pivot in pivots:
            h = tuple(pivot*x % period for x in base)+(pivot,)
            for wrong in (False, True):
                freq = (h[0]+int(wrong), *h[1:])
                keep = np.ones_like(s, dtype=bool)
                for i in range(3):
                    keep &= (freq[i]*grad[3]-pivot*grad[i]) % (period//side) == 0
                values = sum(freq[i]*coords[i] for i in range(3))+pivot*s
                direct = roots[values[keep] % period].sum()/side**3
                if wrong:
                    assert abs(direct) < 1e-11
                    stats["off slope"] += 1
                    continue
                k = phase(h, chart, j)
                assert abs(direct-amplitude*roots[k]) < 1e-11, (chart, j, h, direct, k)
                stats["phases"] += 1
                stats["reversed"] += int(abs(direct-amplitude*roots[-k]) > 1e-11)
        if j in (4, 5):
            trace = np.zeros(period, dtype=complex)
            for pivot in range(1, period, 2):
                h = tuple(pivot*x % period for x in base)+(pivot,)
                trace += amplitude*roots[(phase(h, chart, j)+pivot*np.arange(period)) % period]/period
            k = phase((*base, 1), chart, j)
            for t in range(period):
                value = (k+t) % period
                if j % 2:
                    weight = int(value == 0)-int(value == period//2)
                    prediction = weight*2**(-1-3*(j-3)//2)
                else:
                    weights = (0, 1, 0, -1, 0, -1, 0, 1)
                    weight = weights[value//(period//8)] if value % (period//8) == 0 else 0
                    prediction = weight*2**(-3*(j-2)//2)
                assert abs(trace[t]-prediction) < 1e-11
                stats["trace bins"] += 1


def spectrum(chart, j, stats):
    period = 1 << j
    coords = np.indices((period,)*4, dtype=np.int64)
    value, _ = form(*coords, *chart)
    indicator = (value+period//2) % period == 0
    assert all(np.all(indicator.sum(axis=i) == 1) for i in range(4))
    assert not np.all(indicator[:, :, :, (2*np.arange(period)) % period].sum(axis=3) == 1)
    stats["wrong pivot"] += 1
    # NumPy inverse uses our positive Fourier sign.
    spectrum = np.fft.ifftn(indicator)*period
    primitive = np.any(coords % 2, axis=0)
    assert abs((abs(spectrum[primitive])**2).sum()-period/2) < 1e-9
    if j == 4:
        size = abs(spectrum[primitive])
        assert np.count_nonzero(size > 1e-11) == 1 << (4*j-10)
        assert np.max(abs(size[size > 1e-11]-2**(-1.5*(j-3)))) < 1e-11
    stats["modes"] += period**4
    for cut in (1, 2, period//2):
        low = np.all(coords % (period//cut) == 0, axis=0)
        actual = np.fft.fftn(spectrum*low)/period
        expected = (value+period//2) % cut == 0
        assert np.max(abs(actual-expected*(cut/period))) < 1e-10
        stats["bands"] += 1
    if j < 3:
        return
    side = period//2
    for first in (True, False):
        a, r = coords[:2] if first else coords[2:]
        for residue in range(4):
            mask = np.all(coords < side, axis=0) & ((r-3*a) % 4 == residue)
            direct = int(np.count_nonzero(mask & indicator))
            weight = np.fft.fftn(mask)/period
            assert abs((weight*spectrum).sum()-direct) < 1e-9
            short = ~primitive
            assert abs((weight[short]*spectrum[short]).sum()-mask.sum()/period) < 1e-9
            stats["boxes"] += 1
            if j == 4:
                coarse = int(np.count_nonzero(mask & ((value+period//2) % side == 0)))
                signed = int(round((weight[primitive]*spectrum[primitive]).sum().real*8))
                assert 4*coarse+signed == 8*direct
                stats["symmetric odd"] += direct % 2
                # A shorter window breaks the even-count symmetry of these boxes.
                for limit in (3, 5, 7):
                    restricted = mask & np.all(coords < limit, axis=0)
                    exact = int(np.count_nonzero(restricted & indicator))
                    half = int(np.count_nonzero(restricted & ((value+period//2) % side == 0)))
                    transform = np.fft.fftn(restricted)/period
                    trace = (transform[primitive]*spectrum[primitive]).sum().real
                    numerator = int(round(trace*8))
                    assert 4*half+numerator == 8*exact
                    stats["short bins"] += 1
                    stats["early parity"] += (4*(half % 2)+numerator % 2)//8 != exact % 2


def reflection():
    count = 0
    a, b = 1, 0
    for t in range(16):
        c, e = (3*a-4*b-1)//2, (2*a-3*b)//2
        assert c % 2 and e % 2
        for level in range(3, 10):
            mod = 1 << level
            hits = [w for w in range(0, mod//2, 2)
                    if (c*(1+w*w)+e*(w*w+2*w-1)) % mod == 0]
            assert len(hits) == 1-t % 2
            for u in (1, -3, 5, 17):
                for v in range(0, mod, 2):
                    actual = (c*(u*u+v*v)+e*(v*v+2*u*v-u*u)) % mod == 0
                    assert actual == bool(hits and (v-hits[0]*u) % (mod//2) == 0)
                    count += 1
        a, b = 17*a+24*b, 12*a+17*b
    return count


if __name__ == "__main__":
    totals = Counter()
    for chart in product(range(2), repeat=2):
        hessians(chart)
        for j in range(1, 5):
            spectrum(chart, j, totals)
        for j in range(4, 9):
            terminal(chart, j, totals)
    print("Graph controls", dict(totals), "reflection tests", reflection())
    assert totals["early parity"] and totals["reversed"]
