"""Graph moments, simultaneous intersection multiplicities, and midpoint bit support."""

from collections import Counter
from itertools import product

import numpy as np
from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly

from prime_norm_window_wheel_quarticbits import orbit, q, root, trial
from prime_norm_window_wheel_quartictriple import ROWS


def cube_floor(n):
    k = int(n**(1/3))
    while (k+1)**3 <= n:
        k += 1
    while k**3 > n:
        k -= 1
    return k


def triple_counts(p, z, y):
    # Encode sorted triples with the number of distinct permutations in low bits.
    h = len(z)
    left, right = np.triu_indices(h)
    keys = []
    for i in range(h):
        start = np.searchsorted(left, i)
        j, k = left[start:], right[start:]
        xsum = (z[i]+z[j]+z[k])%p
        ysum = (y[i]+y[j]+y[k])%p
        weight = np.where(i == k, 1, np.where((i == j) | (j == k), 3, 6))
        keys.append(8*(xsum*p+ysum)+weight)
    entries = np.concatenate(keys)
    entries.sort()
    labels = entries >> 3
    starts = np.r_[0, np.flatnonzero(np.diff(labels))+1]
    counts = np.add.reduceat(entries & 7, starts)
    assert counts.sum() == h**3
    return labels[starts], counts


def tiny_moment():
    p = 17
    z = orbit(p, 8, root(p, 16))
    for d in (2, 4, 8):
        y = z**d%p
        labels, counts = triple_counts(p, z, y)
        direct = Counter((sum(x)%p)*p+sum(pow(int(v), d, p) for v in x)%p
                         for x in product(z, repeat=3))
        assert dict(zip(labels, counts)) == direct
        freqs = np.arange(p)[:, None]
        left = np.exp(2j*np.pi/p*freqs*z)
        right = np.exp(2j*np.pi/p*freqs*y)
        observed = (abs(left@right.T)**6).sum()
        exact = int(counts@counts)*p*p
        assert abs(observed/exact-1) < 1e-8
        print("tiny power, sixth moment", d, exact)


def graph(p, d, stats):
    h = 128
    group = orbit(p, h)
    z = group*root(p, 2*h)%p
    y = np.array([pow(int(u), d, p) for u in z])
    labels, counts = triple_counts(p, z, y)
    ordinary = int(counts[labels != 0].max())
    assert ordinary**3 <= 25**3*d**7*h**2
    assert counts[labels == 0].sum() <= d*h
    energy = int(counts@counts)
    assert energy**3 <= 26**3*d**7*h**11
    roots = np.array([pow(int(v), d, p) for v in group])
    slopes = Counter((pow(int(v), d, p)-1)*pow(int(v)-1, -d, p)%p for v in group[1:])
    assert max(slopes.values()) <= d-1
    # Check the equivalent orbit invariants, including zero second coefficient.
    seen = Counter()
    for u, v in zip(group[1:], roots[1:]):
        for g, gd in zip(group, roots):
            seen[int((u-1)*g%p), int((v-1)*gd%p)] += 1
    assert max(seen.values()) <= d-1
    assert (max(seen.values()) == 1) == (d == 2)
    phase = 2j*np.pi/p
    for a, b in ((1, 2), (7, -3), (1, 0), (0, 1)):
        total = np.exp(phase*((a*z+b*y)%p)).sum()
        diff = a*(group[:, None]-1)*z+b*(roots[:, None]-1)*y
        check = np.exp(phase*(diff%p)).sum()
        assert abs(abs(total)**2-check) <= 1e-8*max(1, abs(total)**2)
        if a*b:
            bound = h+h**(5/6)*((d-1)*p**2*energy/h)**(1/6)
            assert abs(total)**2 <= bound+1e-8
        if a:
            fibers = np.array([np.exp(phase*a*z[y == value]).mean() for value in np.unique(y)])
            kernel = group[roots == 1]
            assert len(fibers)*len(kernel) == h and len(kernel) == d
            shift = np.exp(phase*((a*(kernel[:, None]-1)*z)%p)).mean()
            assert abs((abs(fibers)**2).mean()-shift) < 1e-8
            assert abs(total/h)**2 <= shift.real+1e-8
        else:
            assert b == 1 and len(np.unique(y)) == h//d
        stats["frequency checks"] += 1
    wrong = np.array([pow(int(v), d+1, p) for v in z])
    assert not (wrong == y).any() and len(np.unique(wrong)) != h//d
    missing = []
    for bits in range(1, 5):
        mask = (1 << bits)-1
        labels = (z & mask)+(1 << bits)*(y & mask)
        missing.append(4**bits-len(np.unique(labels)))
    print("prime, d, energy, max fiber, orbit multiplicity, missing", p, d, energy,
          ordinary, max(seen.values()), missing)


def verify_series(p, d, s, t, terms, coeffs, u, v, depth):
    # Solve in the coordinate with nonvanishing implicit derivative.
    w = (s-u-v)%p
    fx = d*(pow(u, d-1, p)-pow(w, d-1, p))%p
    fy = d*(pow(v, d-1, p)-pow(w, d-1, p))%p
    if not (fx or fy):
        return False
    z = nmod_poly([0, 1], p)
    mod = z**depth
    x, y = nmod_poly([u], p), nmod_poly([v], p)
    if fy:
        x += z
    else:
        y += z
    for j in range(1, depth):
        residual = x**d+y**d+(s-x-y)**d-t
        correction = int(residual[j])*pow(fy or fx, -1, p)%p
        if fy:
            y -= correction*z**j
        else:
            x -= correction*z**j
    assert not (x**d+y**d+(s-x-y)**d-t)%mod
    value = nmod_poly([], p)
    for (i, j), c in zip(terms, coeffs):
        if c:
            value += c*pow(x, i, mod)*pow(y, j, mod)
    assert not value%mod
    return True


def auxiliary(h, d):
    p = next(u for u in range(h*h+1, 2*h*h, 2*h) if trial(u, q.primes_to(1100)))
    coset = [int(v) for v in orbit(p, h, root(p, 2*h))]
    s = sum(coset[:3])%p
    t = sum(pow(v, d, p) for v in coset[:3])%p
    assert (s, t) != (0, 0)
    n = cube_floor(h//d)
    a = n*n
    depth = a//(2*d)
    assert depth >= 2 and d*a*n <= h
    ctx = nmod_mpoly_ctx.get(("x", "y"), p)
    x, y = ctx.gens()
    f = x**d+y**d+(s-x-y)**d-t
    dx, dy = f.derivative(0), f.derivative(1)
    basis = list(product(range(a), range(n), range(n)))
    slots = {}
    for k in range(depth):
        for i in range(d):
            for j in range(a+d*k-i):
                slots[k, i, j] = len(slots)
    assert len(slots) < len(basis)
    eq = nmod_mat(len(slots), len(basis), p)
    for column, (i, j, k) in enumerate(basis):
        # Strip x^(hj)y^(hk) before differentiating along the curve.
        rem = y**i
        for order in range(depth):
            for (r, u), c in rem.to_dict().items():
                eq[slots[order, r, u], column] = int(c)*(-1)**(j+k)%p
            rem = (x*y*(dy*rem.derivative(0)-dx*rem.derivative(1))
                   +h*(j*y*dy-k*x*dx)*rem)%f
    kernel, dim = eq.nullspace()
    assert dim > 0
    terms = [(h*j, i+h*k) for i, j, k in basis]
    coeffs = [int(kernel[index, 0]) for index in range(len(basis))]
    phi = sum(c*x**i*y**j for (i, j), c in zip(terms, coeffs) if c)
    assert phi%f
    values = {u: pow(u, d, p) for u in coset}
    hits = [(u, v) for u, v in product(coset, repeat=2)
            if (values[u]+values[v]+pow(s-u-v, d, p)-t)%p == 0]
    smooth = sum(verify_series(p, d, s, t, terms, coeffs, u, v, depth) for u, v in hits)
    assert smooth >= 6 and len(hits)-smooth <= (d-1)**2
    print("auxiliary p, h, d, depth, nullity, smooth, all", p, h, d, depth, dim, smooth, len(hits))


def physical():
    logh = 2*q.START-1
    assert 8*77 < 5**4 and 64*26 < 8**6
    assert 3**18*2**5 < 4**18
    assert logh//56 > 100
    print("gap via curve, gap via axis, two window bits adjacent, uniform, scattered",
          logh//28, logh//6, logh//36-4-112, logh//56-4-112, (logh//56-4)//57)
    for d in (2, 4, 8, 16, 32):
        for h in (d**28, d**28+1, 2**160):
            n = cube_floor(h//d)
            a, depth = n*n, n*n//(2*d)
            assert n**3*d <= h < (n+1)**3*d
            assert 4*d*depth >= a and 2*d*depth <= a
            assert d*depth*a+d*d*depth*(depth-1)//2 < n**4
            assert (d*(a+2*h*n))**3 <= 24**3*d**7*h**2*depth**3
            assert 8*(a+2*h*n) < h*h


if __name__ == "__main__":
    physical()
    tiny_moment()
    stats = Counter()
    for v in ROWS:
        if abs(v) >= 16:
            continue
        p = 16**4+q.high_sign(v, 0)*16**3+v*16**2+1
        if trial(p, q.primes_to(300)):
            for d in (2, 4, 8, 16):
                graph(p, d, stats)
    print("checks", dict(stats))
    for h, d in ((128, 2), (512, 4)):
        auxiliary(h, d)
