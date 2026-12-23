"""Cubic characters select a shared point guaranteed to work on its subgrid."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import ceil, comb, gcd, lcm, log2, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import mpz

import grid_eisenstein_angles as angles
from grid_eisenstein_curve import add
from grid_eisenstein_slice import prime_range
from grid_eisenstein_monomial import B, four
from grid_eisenstein_wheel import M, build

TRIAL = 131_111


def times(left, right, q):
    """Multiply scalars or arrays in the 1,h basis with h²=-3."""
    a, b = left
    c, d = right
    return (a*c-3*b*d) % q, (a*d+b*c) % q


def classes(q, z):
    """Classify π=(1+2Z+ht)/(1+ht) for every possible t=b/a."""
    assert fmpz(q).is_prime() and q % 12 == 11
    t = np.arange(q, dtype=np.int64)
    # Multiplying π by the norm of its denominator preserves its character.
    base = ((1+2*z+3*t*t) % q, (-2*z*t) % q)
    value = 1, 0
    for bit in bin((q*q-1)//3)[2:]:
        value = times(value, value, q)
        if bit == "1":
            value = times(value, base, q)
    real, imag = value
    result = np.full(q, -1, dtype=np.int8)
    result[(real == 1) & (imag == 0)] = 0
    result[(2*real == q-1) & (2*imag == q+1)] = 1
    result[(2*real == q-1) & (2*imag == q-1)] = 2
    assert (result[1:] >= 0).all()
    return result


def scalar_class(q, z, a, b):
    # π scaled by its denominator norm. Base-field factors have trivial class.
    base = (((2*z+1)*a*a+3*b*b) % q, -2*z*a*b % q)
    value = 1, 0
    for bit in bin((q*q-1)//3)[2:]:
        value = times(value, value, q)
        if bit == "1":
            value = times(value, base, q)
    return [(1,0), ((q-1)//2,(q+1)//2), ((q-1)//2,(q-1)//2)].index(value)


def full_grid():
    A, split, x, y, _ = angles.parameters()
    factor, _, _ = build()
    candidates = [q for q in prime_range(2*B+1, 4*B) if q % 12 == 11][:64]
    K = A*A*factor
    small = int(K % prod(candidates))
    assert candidates[0] == TRIAL
    t0 = process_time()
    cache = []
    shape = np.arange(1, 2*B+1, dtype=np.int64)
    counter = np.zeros(3, dtype=np.int64)
    hits = np.zeros(len(candidates), dtype=np.int64)
    digest, choices = sha256(), sha256()
    indices = np.arange(len(split))
    for row in range(0, len(split), 32):
        first, second = np.nonzero(indices[row:row+32, None] < indices[None, :])
        first += row
        for sign in (-1, 1):
            for unit in (-1, 1):
                a, b = angles.coordinates(x, y, first, second, sign, unit)
                assert (a*a+3*b*b == 4*split[first]*split[second]).all()
                signed = np.where((a+b) % 4 == 0, b, -b)
                remaining = np.arange(len(a))
                chosen = np.zeros(len(a), dtype=np.uint8)
                for j, q in enumerate(candidates):
                    if not len(remaining):
                        break
                    if len(cache) == j:
                        assert A % ((q-1)//2) == 0
                        z = pow(3, M, q)*(small % q) % q
                        character = classes(q, z)
                        inverse = angles.inverses(shape, q)
                        assert (inverse*shape % q == 1).all()
                        cache.append((character, inverse.astype(np.int32)))
                    character, inverse = cache[j]
                    c = character[signed[remaining]*inverse[a[remaining]-1] % q]
                    if j == 0:
                        counter += np.bincount(c, minlength=3)
                        digest.update(c.tobytes())
                    chosen[remaining[c == 2]] = j+1
                    hits[j] += np.count_nonzero(c == 2)
                    remaining = remaining[c != 2]
                assert not len(remaining)
                choices.update(chosen.tobytes())
    assert counter.sum() == hits.sum() == 4*comb(len(split), 2)
    assert counter.tolist() == [7_052_942, 7_092_379, 7_090_323]
    assert digest.hexdigest() == "bb2e234dfd1b8aeaf389c5749a06866ab8e7dfaedb821300583c85bc39c0f021"
    assert len(cache) == 46 and candidates[45] == 133_283
    assert choices.hexdigest() == "08da332189bc363b9fd7e1508164ab92a569e6c9e3c93943bd60deb84adaedd9"
    print("Counts for 1, omega, omega²", counter, digest.hexdigest())
    print("Choices",len(cache), candidates[len(cache)-1],choices.hexdigest())
    print(hits[:len(cache)].tolist())
    print("CPU seconds after parameters", process_time()-t0)


def double(point, c, n):
    x, w = point
    cx3 = (c*x % n)*x % n*x % n
    w3 = w*w % n*w % n
    return x*(cx3-2*w3) % n, w*(4*cx3+w3) % n


def join(left, right, c, n):
    x, w = left
    y, v = right
    u = x*v % n
    t = y*w % n
    den = c*(u-t)**2 % n
    return (2*c*(x*y % n)*(u+t)+(w*v % n)**2-den) % n, den


def cubics(x, w, c, n):
    x2 = x*x % n
    mixed = w*(x+w) % n
    product = x2*w % n
    total = ((x-w)*(c*x2-mixed)+(c+1)*product) % n
    return product, total


def certificate(n, cofactor, m, c):
    # Store x as a cube root of c times X/W. No root is needed.
    low = mpz(1), mpz(1)
    high = double(low, c, n)
    for bit in bin(cofactor)[3:]:
        middle = join(low, high, c, n)
        if bit == "0":
            low, high = double(low, c, n), middle
        else:
            low, high = middle, double(high, c, n)
    x, w = low
    for _ in range(2*(m-1)):
        product, total = cubics(x, w, c, n)
        x, w = (-total) % n, 3*c*product % n
    _, total = cubics(x, w, c, n)
    return x, w, gcd(total, n)


def reference(n, scalar, t, x, w):
    # Affine reference on v²=u³+16c² for y(y+1)=cX³.
    c = t*(t+1)
    point = 4*c, 4*c*(2*t+1)
    result = None
    for bit in bin(scalar//3)[2:]:
        result = add(result, result, n)
        if bit == "1":
            result = add(result, point, n)
    assert result is not None
    u, v = result
    assert (u*w-4*c*x) % n == 0
    assert (v*v-u**3-16*c*c) % n == 0
    assert add(result, add(result, result, n), n) is None
    assert u and (u**3+64*c*c) % n == 0


def small_seeds(A):
    """For these squarefree A use all inert q>40 with (q-1)/2 dividing A."""
    primes = [int(q) for q, _ in fmpz(A).factor()]
    assert prod(primes) == A
    choices = []
    for size in range(1, len(primes)+1):
        for factors in combinations(primes, size):
            q = 2*prod(factors)+1
            if q > 40 and q % 12 == 11 and fmpz(q).is_prime():
                choices.append(q)
    return sorted(choices)


def controls(fixed=False):
    counts = Counter()
    for s in (13, 19):
        points = four(7, s)
        A = lcm(55, *(a*d for a, _, d in points))
        if fixed:
            A = lcm(A, (TRIAL-1)//2)
        seeds = [TRIAL] if fixed else small_seeds(A)
        for factor in (1, 103):
            K = A*A*factor
            first = ceil((2*log2(K)+7)/log2(3))
            for m in range(first, first+100):
                z = K*3**m
                assert 3**m > 64*K*K
                groups = {}
                for a, b, d in points:
                    signed = b if (a+b) % 4 == 0 else -b
                    choice = next((q for q in seeds if scalar_class(q, z % q, a, signed) == 2), None)
                    n = 1+z*(z+1)*a*a//d
                    prime = bool(fmpz(n).is_prime())
                    counts["all"] += 1
                    counts["primes"] += prime
                    if choice is None:
                        assert fixed
                        if prime:
                            assert pow(TRIAL*(TRIAL-1), (n-1)//3, n) != 1
                        continue
                    q = choice
                    assert gcd(n, 6*q*(q-1)) == 1
                    if not fixed and s == 19 and m == 138 and factor == 1 and a == 17:
                        print("Previously missed grid position, seed", a, b, d, q)
                        assert prime and q == 443
                    if prime:
                        root = (-a*(1+2*z)*pow(signed, -1, n)-1)*pow(2, -1, n) % n
                        assert pow(q, (n-1)//3, n) == root*root % n
                        assert pow(q-1, (n-1)//3, n) == root != 1
                    groups.setdefault(q, []).append((n, prime))
                for q, selected in groups.items():
                    modulus = prod(mpz(n) for n, _ in selected)
                    x, w, detected = certificate(modulus, K*A, m, (q-1)*q)
                    assert detected == prod(n for n, prime in selected if prime)
                    counts["batches"] += 1
                    counts["selected"] += len(selected)
                    for n, prime in selected:
                        if prime:
                            reference(mpz(n), z*A, q-1, x, w)
                            counts["certified"] += 1
    print("Fixed seed" if fixed else "Catalogue", dict(counts))
    assert counts["all"] == 1600
    if fixed:
        assert counts["selected"] == 522 and counts["certified"] == 10
    else:
        assert counts["selected"] == 1600 and counts["certified"] == 30


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    controls()
    controls(fixed=True)
    full_grid()
