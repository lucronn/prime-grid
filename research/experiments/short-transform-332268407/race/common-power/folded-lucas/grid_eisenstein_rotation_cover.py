"""Verify first hits for the wheel via independent signed split-prime rotations."""
from math import comb, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_eisenstein_angles import B, inverses, parameters
from grid_eisenstein_rotation import multiply, power, rotations
from grid_eisenstein_wheel import M, build


def hits(u, v, q):
    """Test whether the cubic character is omega² = (-1-h)/2."""
    real, imag = power((u, v), (q*q-1)//3, q)
    return (real == q//2) & (imag == q//2)


def rotation_table(split, x, y, q, z):
    """Precompute the rotation of each signed prime and every possible pair hit."""
    a, b = rotations(q)
    inv = inverses(split, q)
    u, v = (x*x-3*y*y)*inv % q, -2*x*y*inv % q
    keys = a*q+b
    order = keys.argsort()
    idx = order[np.searchsorted(keys[order], u*q+v)]
    assert np.array_equal(keys[idx], u*q+v)
    signed = np.column_stack((idx, -idx % (q+1))).ravel().astype(np.int32)
    t, w = multiply((q//2, q//2+1), (a, b), q)
    match = hits((1+z+z*t) % q, z*w % q, q)
    return signed, np.tile(match, 2)


def dense_scan(tables):
    """Stream all r<s pairs and filter angle sums until direct powers are cheaper."""
    n = len(tables[0][0])
    counts = [0]*len(tables)
    pending = []
    columns = np.arange(n, dtype=np.int32)
    for start in range(0, n, 64):
        rows = columns[start:start+64, None]
        first, second = np.nonzero(rows//2 < columns//2)
        first = first.astype(np.int32)+start
        second = second.astype(np.int32)
        for index, (angle, match) in enumerate(tables):
            keep = ~match[angle[first]+angle[second]]
            counts[index] += len(keep)-int(keep.sum())
            first, second = first[keep], second[keep]
        pending.append(first*n+second)
    remaining = np.concatenate(pending)
    assert sum(counts)+len(remaining) == 4*comb(n//2, 2)
    return counts, remaining


def coordinates(x, y, keys):
    """Compute 2*gamma = a+b*h = 2*omega*rho_r^±*rho_s^±, retaining sign."""
    n = 2*len(x)
    i, j = keys//n, keys % n
    r, s = i//2, j//2
    yr, ys = y[r]*(1-2*(i % 2)), y[s]*(1-2*(j % 2))
    u, v = x[r]*x[s]-3*yr*ys, yr*x[s]+x[r]*ys
    return -u-3*v, u-v


def sparse_hits(a, b, q, z):
    # Clear rational denominator 4rs for the character. Reduce a products first.
    real = (a*a % q*(2*z+1)+3*b*b) % q
    imag = (-2*z*(a*b % q)) % q
    return hits(real, imag, q)


def scalar_hit(a, b, q, z):
    ratio = 2*z*a*pow(a*a+3*b*b, -1, q) % q
    pi = ((1+a*ratio) % q, -b*ratio % q)
    return power(pi, (q*q-1)//3, q) == (q//2, q//2)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the cover replay")
    ctx.threads = 1
    A, split, x, y, _ = parameters()
    factor, _, _ = build()
    primes = [q for q in range(2*B+1, 133_284) if q % 12 == 11 and fmpz(q).is_prime()]
    assert len(primes) == 46
    k = int((A*A*factor) % prod(primes))
    probes = [(q, pow(3, M, q)*(k % q) % q) for q in primes]
    start = process_time()
    # After twelve probes the unassigned population approaches one circle's size.
    tables = [rotation_table(split, x, y, q, z) for q, z in probes[:12]]
    counts, keys = dense_scan(tables)
    a, b = coordinates(x, y, keys)
    assert np.all((a+b) % 4 == 0)
    i, j = np.divmod(keys, 2*len(x))
    assert np.all(a*a+3*b*b == 4*split[i//2]*split[j//2])
    for q, z in probes[len(tables):]:
        hit = sparse_hits(a, b, q, z)
        if q >= 133_271:
            assert hit.sum() == 1
            u, v = int(a[hit][0]), int(b[hit][0])
            # Recheck these final two against all earlier probes by scalar division.
            first = next(p for p, t in probes if scalar_hit(u, v, p, t))
            assert first == q
            print("Last hits (|a|, |b|), q", (abs(u), abs(v)), q)
        counts.append(int(hit.sum()))
        a, b, keys = a[~hit], b[~hit], keys[~hit]
    print("First hits", counts)
    print("Total, uncovered, CPU seconds", sum(counts), len(keys), process_time()-start)
    assert sum(counts) == 4*comb(len(split), 2) and len(keys) == 0


if __name__ == "__main__":
    main()
