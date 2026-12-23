"""A period theorem for sphere representation counts reduced modulo three."""
from hashlib import sha256
from math import isqrt, prod
from sys import argv
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_record_ternary import absolute, M
from grid_record_ternary_center import odd_lift
from grid_sphere_tree import tree, viewer
from grid_strip_holdout import small_primes

REFERENCE = 81
HEIGHT = 17
SHIFT = 8*3**(HEIGHT-1)


def representation(n):
    """Return the exact number of positive (u,y) with 4u²+3y²=n, for n=7 mod 24."""
    assert n % 24 == 7
    factors = fmpz(n).factor()
    assert prod(int(p)**i for p, i in factors) == n
    if any(p % 3 == 2 and i % 2 for p, i in factors):
        return 0
    split = prod(i+1 for p, i in factors if p % 3 == 1)
    assert split % 2 == 0
    return split//2


def two_moves(h):
    """Keep x,z up to sign modulo q and y up to sign modulo q/3."""
    q = 3**h
    b = q//3
    roots = {x*x % q: x for x in range(1, q//2+1) if x % 3}
    states = [(x, y) for x in roots.values() for y in range(b//2+1)]
    ids = {pair: i for i, pair in enumerate(states)}
    edges, squares = [], []
    inv = pow(2, -1, q)
    for x, y in states:
        z2 = (8-x*x-3*y*y) % q
        squares.append(z2)
        edges.append([ids[roots[z2], absolute((s*x-y)*inv, b)] for s in (-1, 1)])
    seed = np.zeros(len(states), np.int16)
    seed[ids[absolute(2, q), absolute(1, b)]] = 1
    return np.array(edges), np.array(squares), seed


def table(h, stop):
    q = 3**h
    edges, z2, state = two_moves(h)
    normalized = np.empty((stop, q//3), np.int16)
    actual = np.empty_like(normalized)
    scale = 1
    for m in range(stop):
        normalized[m] = np.bincount(z2//3, weights=state, minlength=q//3).astype(np.int32) % 3
        actual[m, (scale*(7-3*np.arange(q//3)) % q)//3] = normalized[m]
        scale = scale*4 % q
        state = np.bincount(edges.ravel(), weights=np.repeat(state, 2),
                            minlength=len(state)).astype(np.int32) % 3
    return normalized, actual


def mahler(b):
    """Pascal matrix over F3 and its inverse."""
    p = np.eye(b, dtype=np.int64)
    for i in range(1, b):
        p[i] = (p[i-1]+np.roll(p[i-1], 1)) % 3
    signs = 1-2*(np.arange(b) % 2)
    return p, p*signs[:, None]*signs % 3


def verify_period():
    examples = []
    for m in range(14):
        e = 2*m+3
        traces = np.array([t for t in range(1, isqrt(1 << e)+1, 2) if t % 3])
        ns = (1 << e)-traces**2
        counts = np.array([representation(int(n)) for n in ns])
        from_tree = np.bincount([abs(z) for u, y, z in tree(m)], minlength=int(traces[-1])+1)
        assert np.array_equal(counts, from_tree[traces])
        if m == 12:
            pixels = viewer(e, traces)
            assert np.array_equal(pixels, [bool(fmpz(int(n)).is_prime()) for n in ns])
            assert np.all(counts[pixels != 0] == 1)
            print("Viewer checks, exponent, traces, primes", e, len(ns), int(pixels.sum()))
        examples.append((ns, counts))
    checked = 0
    for h in range(1, 7):
        q = 3**h
        b = q//3
        normalized, actual = table(h, max(4*b, len(examples)))
        for m, (ns, counts) in enumerate(examples):
            exact = np.bincount((ns % q)//3, weights=counts, minlength=b).astype(np.int64) % 3
            assert np.array_equal(actual[m], exact)
            checked += b
        for rows in (normalized, actual):
            assert np.array_equal(rows[:-2*b], rows[2*b:])
            for parity in (0, 1):
                period = rows[parity:2*b:2]
                p, inv = mahler(b)
                # Each column is a binomial moment, each row a depth difference.
                coeffs = inv@period@p % 3
                assert not np.tril(coeffs, -1).any()
                if rows is normalized:
                    # This table uses (z²-1)/3 = 2Z + 3Z².
                    pattern = [1, 2, 2, 1]
                else:
                    pattern = [1, 0, 1, 1, 2, 0, 2, 2]
                expected = np.resize(pattern, b)*(1+parity) % 3
                assert np.array_equal(coeffs.diagonal(), expected)
                assert np.all(period.sum(axis=0) % 3 == expected[-1])
        row = actual[M % (2*b)]
        print("Height, reduced depth, nonzero cells, first, SHA-256", h, M % (2*b),
              np.count_nonzero(row), int(row[0]), sha256(row.astype(np.uint8)).hexdigest())
    print("Direct divisor-bin checks", checked)


def cell(e, h, residue=1):
    """All signed representatives in one physical cell, for positive N."""
    q = 3**h
    if residue == 1:
        x = int(odd_lift(e, h)[0])
    else:
        root = 1
        for j in range(2, h+1):
            mod = 3**j
            diff = (1 << e)-residue-root*root
            root = (root+diff*pow(2*root, -1, mod)) % mod
        x = root if root % 2 else root+q
    assert x % 6 == 1 and (pow(2, e, q)-x*x) % q == residue
    limit = isqrt(1 << e)
    first = -((limit+x)//(2*q))
    last = (limit-x)//(2*q)
    for j in range(first, last+1):
        t = x+2*j*q
        n = (1 << e)-t*t
        assert 0 < n and n % q == residue
        yield t, n


def lift_check():
    """Predict fine-cell sums from the small exponent before factoring the later grid."""
    checked = predictions = 0
    for h, e in ((2, 7), (2, 9), (2, 15), (3, 3), (3, 5)):
        q = 3**h
        target = e+4*(q//3)
        expected = [sum(representation(n) for t, n in cell(e, h, a)) % 3
                    for a in range(1, q, 3)]
        direct = np.zeros(q//3, np.int64)
        # Expand all the integer leaves of the shifted tree, without a residue transfer.
        for _, _, z in tree((target-3)//2):
            n = (1 << target)-z*z
            direct[n % q//3] += 1
            checked += 1
        assert np.array_equal(direct % 3, expected)
        predictions += q//3
    print("Independent exponent shifts, predicted bins, leaves", predictions, checked)


def coarse():
    """Use one viewer-sized exponent to read a large table implicitly."""
    e = 27
    h = HEIGHT
    q = 3**h
    assert (SHIFT+e-2) > 332_192_809 and fmpz(SHIFT+e-2).is_prime()
    labels = [t for t in range(1, isqrt(1 << e)+1, 2) if t % 3]
    ns = [(1 << e)-t*t for t in labels]
    assert len({n % q for n in ns}) == len(ns)
    counts = [representation(n) for n in ns]
    pixels = viewer(e, labels)
    assert all(bool(p) == bool(fmpz(n).is_prime()) for n, p in zip(ns, pixels, strict=True))
    print("Large exponent, source grid, primes, nonzero bins",
          SHIFT+e, len(ns), int(pixels.sum()), sum(v % 3 != 0 for v in counts))
    assert (len(ns), int(pixels.sum()), sum(v % 3 != 0 for v in counts)) == (3862, 803, 1951)
    for t, n, p in zip(labels, ns, pixels, strict=True):
        if p and 1 < n < q:
            assert list(cell(e, h, n)) == [(t if t % 3 == 1 else -t, n)]
            assert n == 129042103
            print("Example visible prime with large trit 1", n)
            break


def prize():
    e = REFERENCE+SHIFT
    q = 3**HEIGHT
    assert fmpz(e-2).is_prime()
    rows = list(cell(REFERENCE, HEIGHT))
    assert len(rows) == 12041
    sums, primes = [0]*3, [0]*3
    small = [p for p in small_primes(500) if p % 3 == 2 and p % 8 in (1, 7)]
    for t, n in rows:
        if any(n % p == 0 and n % (p*p) for p in small):
            continue
        index = n//q % 3
        r = representation(n)
        prime = fmpz(n).is_prime()
        assert not prime or r == 1
        sums[index] += r
        primes[index] += int(prime)
    assert sums == [4066, 4202, 4202] and primes == [281, 267, 285]
    print("Reference residue subclasses, representations, primes", sums, primes)
    print("Full exponent, modulus, trit at N=1", e, q, sum(sums) % 3)


def extent():
    """Rigorous label and digit bounds for an actually certifiable smaller subset."""
    ctx.prec = 160
    e = REFERENCE+SHIFT
    bits = arb(2).log()
    height = int(((e-1-56)*bits/(2*arb(3).log())).floor().unique_fmpz())
    assert height == 108637835
    a = (arb(e-1)*bits/2-height*arb(3).log()).exp()
    assert a > 2**28 and a < 3*2**28
    assert (e-1)*bits > 100000000*arb(10).log()
    assert 3*height*arb(3).log() > (e+2)*bits
    print("Narrow class height, length in steps", height, a)
    print("Digit logs", (e-1)*bits/arb(10).log(), e*bits/arb(10).log())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.threads = 1
    verify_period()
    coarse()
    extent()
    if "--full" in argv:
        lift_check()
        prize()
    print("CPU seconds", round(process_time()-start, 3))
