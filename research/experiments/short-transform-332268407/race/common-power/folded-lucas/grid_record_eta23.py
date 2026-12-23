"""Level-13 theta probes of the shifted grid. No giant integer is built."""
from collections import Counter
from functools import cache
from gzip import open as gzip_open
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
from struct import pack
from time import process_time

from flint import ctx, fmpz, nmod_poly
import numpy as np

from grid_record_neighbor import SHIFTED_P, SHIFTED_S, coefficient


def odd_pairs(bound):
    """Positive odd X,Y with X²+13Y²=2n."""
    result = np.zeros(bound+1, np.int64)
    for y in range(1, isqrt(2*bound//13)+1, 2):
        for x in range(1, isqrt(2*bound-13*y*y)+1, 2):
            result[(x*x+13*y*y)//2] += 1
    return result


def theta(a, b, c, bound):
    """Full signed theta of an integral binary form."""
    det = 4*a*c-b*b
    u, v = isqrt(4*c*bound//det), isqrt(4*a*bound//det)
    result = np.zeros(bound+1, np.int64)
    for x in range(-u, u+1):
        for y in range(-v, v+1):
            n = a*x*x+b*x*y+c*y*y
            if n <= bound:
                result[n] += 1
    return result


def polynomial_bit(n, u, v):
    """Parity at t^n in (1+t)^u (1+t+t²)^v with binary digit carries."""
    if n < 0:
        return 0
    need = {n}
    while u or v:
        following = set()
        for j in range(1+(u & 1)):
            for k in range(1+2*(v & 1)):
                for m in need:
                    residual = m-j-k
                    if residual >= 0 and residual % 2 == 0:
                        following.symmetric_difference_update({residual//2})
        need = following
        u >>= 1
        v >>= 1
    return int(0 in need)


def reduction(i, j, k, s):
    """Coefficients of G,F after s sections of Delta^i Delta_13^j B^k."""
    weight = i+j+k
    assert min(i, j, k) >= 0 and weight
    r = (6*weight-1).bit_length()
    assert r <= s
    h = 1 << r
    a = i+13*j+7*k
    g = polynomial_bit(h-a, h-6*weight, h-4*weight)
    f = polynomial_bit(2*h-a, h-6*weight, h-4*weight)
    return (f, g) if (s-r) % 2 else (g, f)


@cache
def three_class(q):
    """An unramified split prime outside the classes of order one and two."""
    if q in (2, 13) or fmpz(-26).jacobi(q) < 0:
        return False
    # Reduce [q,2b,(b²+26)/q] at discriminant -104.
    b = int(fmpz(-26 % q).sqrtmod(q))
    a = q
    while True:
        b = (b+a//2) % a-a//2
        c = (b*b+26)//a
        if c >= a:
            assert a in (1, 2, 3, 5)
            return a in (3, 5)
        a = c


def square_mask(t):
    return all(e % 3 != 1 or not three_class(int(q)) for q, e in fmpz(t).factor())


def controls():
    bound = 32768
    count = odd_pairs(bound)
    checked = 0
    for n in range(3, bound+1, 4):
        if pow(n, 6, 13) == 12:
            assert count[n] % 2 == fmpz(n).divisor_sigma(0)//2 % 2
            checked += 1
    print("Individual parity comparisons", checked)

    # U_2^4(B Delta) and U_2^5(B Delta) by independent direct convolution.
    parity = count % 2
    shifted = np.zeros_like(parity)
    for x in range(1, isqrt(bound)+1, 2):
        shifted[x*x:] ^= parity[:-x*x]
    stop = bound//32
    assert stop >= 336
    g = (theta(1, 0, 26, stop)-theta(3, 2, 9, stop))//2 % 2
    f = (theta(2, 0, 13, stop)-theta(5, 4, 6, stop))//2 % 2
    assert np.array_equal(shifted[:16*stop+1:16], g)
    assert np.array_equal(shifted[::32], f)
    for a in range(1, isqrt(stop)+1):
        assert not f[a*a] and g[a*a] == square_mask(a)
    for q in range(3, stop+1, 2):
        if q != 13 and fmpz(q).is_prime():
            assert (f[q] ^ g[q]) == three_class(q)
    print("Theta differences through degree", stop)

    # Straight series multiplication for many probes, compared to binary reduction.
    s = 6
    cap = 8192
    delta = nmod_poly([0], 2)
    delta13 = nmod_poly([0], 2)
    for x in range(1, isqrt(cap)+1, 2):
        delta[x*x] = 1
        if 13*x*x <= cap:
            delta13[13*x*x] = 1
    # The cleared level-13 parameter identity has weight 24 and Sturm bound 28.
    coeffs = [0]*29
    coeffs[1] = 1
    for step in range(2, 29, 2):
        if step % 26:
            for n in range(step, 29):
                coeffs[n] ^= coeffs[n-step]
    t = nmod_poly(coeffs, 2)
    lhs = delta.truncate(29)**2*(1+t)**6*(1+t+t*t)**4
    assert lhs.truncate(29) == (t*delta).truncate(29)
    b = nmod_poly(parity[:cap+1].tolist(), 2)
    assert (b*b).truncate(cap+1) == (delta*delta13).truncate(cap+1)
    powers = []
    for base in (delta, delta13, b):
        row = [nmod_poly([1], 2)]
        for _ in range(6):
            row.append((row[-1]*base).truncate(cap+1))
        powers.append(row)
    probes = 0
    for i, j, k in product(range(7), repeat=3):
        if not 1 <= i+j+k <= 6:
            continue
        raw = (powers[0][i]*powers[1][j]*powers[2][k]).truncate(cap+1)
        c, d = reduction(i, j, k, s)
        assert all(raw[n << s] == (c*g[n] ^ d*f[n]) for n in range((cap >> s)+1))
        probes += 1
    print("Direct probe checks", probes)
    assert reduction(1, 0, 1, SHIFTED_S) == (0, 1)
    assert reduction(0, 1, 1, SHIFTED_S) == (1, 0)


def collision():
    p, s = 29, 57
    m = (1 << p)-1
    for a in (141, 363):
        n = (a*a*m*m << s)-1
        assert 32*a*a*(m+1) <= 1 << s <= (m+1)**2
        assert n % 24 == 23 and pow(n, 6, 13) == 12
        assert not square_mask(a*m)
        if a == 141:
            assert fmpz(n).is_prime()
            x, y = 313904764693309225, 11271305702665869297
            assert x*x+13*y*y == 2*n
        else:
            left, right = 2182897953936952177, 2507432877362085194351
            assert left*right == n and min(left, right) > 1_073_676_289
            assert fmpz(left).is_prime() and fmpz(right).is_prime()
        print("Scaled midpoint, all probes, individual bit", a, 0, int(a == 141))


def digest(labels):
    return sha256(b"".join(pack("<I", a) for a in labels)).hexdigest()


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
    c = coefficient(13)
    counts = Counter()
    active = []
    for a in labels:
        assert a % 6 == 3
        individual = pow((c*a*a-1) % 13, 6, 13) == 12
        possible = square_mask(a)
        counts[individual, possible] += 1
        if possible:
            active.append(a)
    assert counts == {(True, False): 157278, (True, True): 15901,
                      (False, False): 130259, (False, True): 13298}
    assert digest(active) == "7c5a424dd5a75a166b38391de1394319b8a069af527fa137ddecef58d3711a74"
    print("Individual eligibility and probe mask", counts)
    print("Possibly nonzero, forced zero", len(active), len(labels)-len(active))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    started = process_time()
    controls()
    collision()
    grid()
    print("CPU seconds", round(process_time()-started, 3))
