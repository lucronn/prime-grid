"""Quarter-strip Hecke verification and actual shifted-grid mask, modulo two."""
from collections import Counter
from gzip import open as gzip_open
from math import isqrt
from pathlib import Path
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_eta23 import digest, three_class
from grid_record_neighbor import SHIFTED_P, SHIFTED_S, coefficient


CLASSES = (1, 3, 7, 5)


def orientation(x):
    return CLASSES.index(min(x % 16, -x % 16))


def direct_strips(s, top):
    """V_s through degree top by literal positive odd square shifts."""
    bound = top << s
    # Store only b(4k+3). For fixed y, increasing x gives distinct indices.
    b = np.zeros(bound//4, np.uint8)
    x = np.arange(1, isqrt(2*bound)+1, 2)
    indices = (x*x-1)//8
    for y in range(1, isqrt(2*bound//13)+1, 2):
        base = (1+13*y*y-6)//8
        take = (isqrt(2*bound-13*y*y)+1)//2
        b[base+indices[:take]] ^= 1
    results = np.zeros((4, top+1), np.uint8)
    for t in range(1, isqrt(bound)+1, 2):
        start = (t*t >> s)+1
        offset = (start << s)-t*t
        results[orientation(t), start:] ^= b[offset//4::1 << (s-2)][:top+1-start]
    return results


def solve(basis, target):
    """Find and check the unique combination through the full Sturm bound."""
    matrix = np.column_stack([basis, target])
    dimension = basis.shape[1]
    for j in range(dimension):
        pivots = np.flatnonzero(matrix[j:, j])
        assert len(pivots)
        i = j+pivots[0]
        matrix[[i, j]] = matrix[[j, i]]
        rows = np.flatnonzero(matrix[:, j])
        matrix[rows[rows != j]] ^= matrix[j]
    assert not matrix[dimension:, -1].any()
    return matrix[:dimension, -1].reshape(2, 4)


def hecke_checks():
    sturm = 448
    primes = [q for q in range(2, sturm+1) if fmpz(q).is_prime()]
    z = direct_strips(10, sturm*max(primes))
    size = sturm+1
    basis = np.vstack([z[:, :size], z[:, ::2][:, :size]]).T
    assert basis[1].tolist() == [1, 0, 0, 0, 1, 0, 0, 1]
    assert z[:, 128].tolist() == [0, 0, 1, 1]
    for i in range(4):
        relation = solve(basis, z[i, ::4][:size])
        assert np.array_equal(relation, np.roll([[1, 1, 1, 0], [0]*4], i, axis=1))
    for q in primes:
        for i in range(4):
            target = z[i, ::q][:size].copy()
            if q not in (2, 13):
                target[::q] ^= z[(i-orientation(q)) % 4, :len(target[::q])]
            relation = solve(basis, target)
            if i == 0:
                action = relation
            else:
                assert np.array_equal(relation, np.roll(action, i, axis=1))
        if q == 13:
            assert action.tolist() == [[0, 1, 1, 0], [0, 1, 0, 0]]
    print("Hecke primes, Sturm bound", len(primes), sturm)

    # Compare the fast binary-theta formula to literal shifted strips.
    limit = (z.shape[1]-1)//2
    v = z[:, :limit+1]
    uv = z[:, ::2][:, :limit+1]
    f = ideal_theta(limit)
    assert np.array_equal(f, np.bitwise_xor.reduce(v ^ uv))
    tangent = v[1] ^ v[3] ^ uv[1] ^ uv[3] ^ np.bitwise_xor.reduce(v)
    check = np.zeros(limit+1, np.uint8)
    for x in range(1, isqrt(limit)+1, 2):
        check[x*x::2] ^= f[:len(check[x*x::2])]
    for scale in (26, 52):
        for x in range(1, isqrt(limit//scale)+1):
            check[scale*x*x:] ^= f[:-scale*x*x]
    assert np.array_equal(tangent[1::4], check[1::4])
    print("Tangent checks at n=1 mod 4", len(check[1::4]))


def ideal_theta(bound):
    """f(n) mod two using the four theta differences of discriminant -104."""
    values = np.zeros(bound+1, np.uint8)
    # For the diagonal forms, sign pairs off both axes cancel.
    for scale in (1, 26, 2, 13):
        axis = np.arange(1, isqrt(bound//scale)+1)
        values[scale*axis*axis] ^= 1
    # For the remaining forms take y>0, plus x>0 on y=0.
    for a, b in ((3, 1), (5, 2)):
        axis = np.arange(1, isqrt(bound//a)+1)
        values[a*axis*axis] ^= 1
        for y in range(1, isqrt(a*bound//26)+1):
            offset = 26*y*y
            limit = isqrt(a*bound-offset)
            # u = a*x + b*y. Split signs so indices never repeat in a slice.
            residue = b*y % a
            for first in (residue, a-residue):
                u = np.arange(first, limit+1, a)
                values[(u*u+offset)//a] ^= 1
    return values


def second_bit(q, values):
    """J² coefficient of T_{q²} for q=1 mod 4 in a split order-three class."""
    assert q % 4 == 1 and three_class(q)
    odd = np.arange(1, isqrt(q)+1, 2)
    bit = np.bitwise_xor.reduce(values[(q-odd*odd)//2])
    for scale in (26, 52):
        x = np.arange(1, isqrt(q//scale)+1)
        bit ^= np.bitwise_xor.reduce(values[q-scale*x*x])
    exponent = orientation(q)
    return int(bit) ^ int(pow(q, 6, 13) == 12) ^ ((-exponent % 4) >> 1)


def active_primes(a):
    return [int(q) for q, e in fmpz(a).factor()
            if e % 3 == 1 and three_class(int(q))]


def collision():
    p, s = 37, 73
    assert fmpz(p).is_prime() and s % 8 == SHIFTED_S % 8 == 1
    m = (1 << p)-1
    for a in (435, 615):
        n = (a*a*m*m << s)-1
        assert 32*a*a*(m+1) <= 1 << s <= (m+1)**2
        assert n % 24 == 23 and pow(n, 6, 13) == 12
        assert active_primes(a) == [3, 5] and m % 3 and m % 5
        if a == 435:
            assert fmpz(n).is_prime()
        else:
            left, right = 1336666266676608991, 50482006244164055198414904837089
            assert left*right == n and min(left, right) > 1_073_676_289
            assert fmpz(left).is_prime() and fmpz(right).is_prime()
        print("Scaled midpoint, quarter vector, individual bit", a, "0000", int(a == 435))


def grid():
    def rows(name):
        with gzip_open(Path(__file__).with_name(name)) as stream:
            next(stream)
            yield from stream

    centers = [int(row.split(b",", 2)[1]) for row in rows("grid_record_neighbor.csv.gz")]
    removed = {int(row.split(b",", 1)[0]) for row in rows("grid_record_extension.csv.gz")}
    labels = [a for a in centers if a not in removed]
    assert digest(labels) == "4d3130a782765b4cb9aab437d6a8b7bee8355a3a9e3a22b6ba607db4acc8a55b"
    assert fmpz(SHIFTED_P).is_prime() and max(labels)//3 < 2*SHIFTED_P+1
    assert SHIFTED_S % 8 == 1

    # The only ambiguous cases have exactly one active prime, 1 mod 4.
    weights = {}
    uncertain = {}
    for a in labels:
        assert a % 6 == 3
        primes = active_primes(a)
        weight = sum(1 if q % 4 == 3 else 2 for q in primes)
        if weight == 2 and len(primes) == 1:
            uncertain[a] = primes[0]
        weights[a] = min(weight, 3)
    queries = set(uncertain.values())
    assert len(uncertain) == 23_482 and len(queries) == 5_009
    assert max(queries) == 58_712_149
    values = ideal_theta(max(queries))
    vanish = {q for q in queries if not second_bit(q, values)}
    assert len(vanish) == 2_541
    for a, q in uncertain.items():
        if q in vanish:
            weights[a] = 3

    c = coefficient(13)
    counts = Counter()
    possible = []
    for a in labels:
        individual = pow((c*a*a-1) % 13, 6, 13) == 12
        counts[individual, weights[a]] += 1
        if weights[a] < 3:
            possible.append(a)
    assert counts == {(True, 0): 15901, (True, 1): 45012, (True, 2): 26902,
                      (True, 3): 85364, (False, 0): 13298, (False, 1): 37011,
                      (False, 2): 22335, (False, 3): 70913}
    assert digest(possible) == "d90793d015484888c7d0f26d3b6d097ae04166b2a2f415fb649ce10fa26f11c5"
    print("Eligibility and truncated J-valuation", counts)
    print("Possibly nonzero, forced zero", len(possible), len(labels)-len(possible))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    started = process_time()
    hecke_checks()
    collision()
    grid()
    print("CPU seconds", round(process_time()-started, 3))
