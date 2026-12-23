"""A common projective orbit for Gaussian Mersenne exponents."""
from collections import Counter
from hashlib import sha256
from math import exp, gcd, log, log2, prod
from pathlib import Path
from random import Random
from statistics import median
from time import process_time

import numpy as np
from flint import ctx, fmpz
import grid_gaussian_mersenne as gm


def multiply(u, v):
    a, b = u
    c, d = v
    return a*c-b*d, a*d+b*c


def norm(u):
    return u[0]**2 + u[1]**2


def label(p):
    m = (p+1)//2
    x = gm.sign(p) << (m-1)
    return 1-x, (-1)**m*x


def center(a, b):
    return (a + b//2)//b


def oriented_factor(pi, n):
    """Primary Gaussian gcd of pi and a positive integer divisor of its norm."""
    u, v = pi, (int(n), 0)
    while v != (0, 0):
        size = norm(v)
        x, y = multiply(u, (v[0], -v[1]))
        q = center(x, size), center(y, size)
        a, b = multiply(v, q)
        u, v = v, (u[0]-a, u[1]-b)
    for _ in range(4):
        if u[0] % 2 and sum(u) % 4 == 1:
            return u
        u = -u[1], u[0]
    raise AssertionError("even norm")


def orbit(x, z, count, modulus):
    for _ in range(count):
        delta = x-z
        x, z = delta*delta % modulus, -4*x*z % modulus
    return x, z


def batch(ps):
    """ps consists of distinct prime exponents in the admissible range."""
    first, last = min(ps), max(ps)
    assert first >= 13 and last <= 4*first-7 and len(set(ps)) == len(ps)
    pi = (1, 0)
    for p in ps:
        pi = multiply(pi, label(p))
    modulus = fmpz(norm(pi))
    i = -pi[0]*pow(fmpz(pi[1]), -1, modulus) % modulus
    x, z = orbit(4-3*i, 1-i, first-1, modulus)
    early = z.gcd(modulus)
    _, z = orbit(x, z, last-first+1, modulus)
    return pi, z.gcd(modulus)//early


def proth(p):
    m = (p+1)//2
    e = gm.sign(p)
    n = fmpz((1 << p) + 1 - e*(1 << m))
    i = (-1)**m*e*((1 << m)-e)
    return pow(fmpz(2+i), (n-1)//4, n) == -i % n


def check_cases():
    primes = []
    exponents = [p for p in range(5, 900, 2) if fmpz(p).is_prime()]
    for p in exponents:
        pi = label(p)
        n = norm(pi)
        i = -pi[0]*pow(pi[1], -1, n) % n
        assert (i*i+1) % n == 0 and pow(1+i, p, n) == 1
        assert fmpz(2+i).jacobi(n) == fmpz(2+3*i).jacobi(n) == -1
        prime = bool(fmpz(n).is_prime())
        if p >= 7:
            assert proth(p) == prime
        x, z = orbit(7+i, 2, p-1, n)
        assert gcd(x, n) == (n if prime else 1)
        if prime:
            assert z % n
            primes.append(p)
    print("Individual checks", len(exponents), "primes", primes)
    # At p=17, an arbitrary seed can reach zero at level 5 on a composite.
    assert norm(label(17)) == 137*953
    x, z = orbit(2099, 1, 4, 137*953)
    assert x == 0 and gcd(z, 137*953) == 1

    rng = Random(30030)
    outcomes = [0]*5
    wide = 0
    for start in [p for p in exponents if 13 <= p <= 89]:
        choices = [p for p in exponents if start < p <= 4*start-7]
        for size in (1, 2, 4, 8, 16):
            if size > len(choices):
                continue
            for _ in range(5):
                ps = [start] + rng.sample(choices, size)
                pi, g = batch(ps)
                expected = (1, 0)
                hits = [p for p in ps if p in primes]
                for p in hits:
                    expected = multiply(expected, label(p))
                assert g == norm(expected)
                a, b = oriented_factor(pi, g)
                assert (a, b) == expected
                assert (a-2*b) % 5 == pow(2, len(hits), 5)
                if hits:
                    difference = norm((a-1, b))
                    assert (difference & -difference).bit_length()-1 == min(hits)
                outcomes[min(4, len(hits))] += 1
                wide += max(ps) > 2*start
    print("Batches with 0/1/2/3/4+ hits", outcomes, "wider than 2:1", wide)
    return exponents, set(primes)


def timings(exponents, primes):
    for count in (1, 4, 16, 32):
        ps = [p for p in exponents if p >= 151][:count]
        expected = prod(norm(label(p)) for p in ps if p in primes)
        times = [[], []]
        for trial in range(3):
            for method in (trial % 2, 1-trial % 2):
                start = process_time()
                if method == 0:
                    g = prod(norm(label(p)) for p in ps if proth(p))
                else:
                    _, g = batch(ps)
                times[method].append(1000*(process_time()-start))
                assert g == expected
        print("Size, last p, individual and shared ms", count, ps[-1], *map(median, times))


def projection_collision():
    """Equal projected products and endpoints can hide opposite decisions."""
    left, hit, miss, right = 10139, 10141, 40277, 40343
    assert all(fmpz(p).is_prime() for p in (left, hit, miss, right))
    assert right <= 4*left-7 and proth(hit)
    for p, q in ((left, 9125101), (miss, 9988697), (right, 484117)):
        assert 1 < q < norm(label(p)) and norm(label(p)) % q == 0
    common = multiply(label(left), label(right))
    modulus = 2**(hit//2)*(2**((miss-hit)//2)-1)
    assert (miss-hit) % 8 == 0 and modulus % 5 == 0
    a = multiply(common, label(hit))
    b = multiply(common, label(miss))
    assert all((x-y) % modulus == 0 for x, y in zip(a, b))
    print("Collision bits, distinct count residues", modulus.bit_length(), 2, 1)


def small_orbits():
    """Canonical exact fractions in Q(i), including infinity."""
    def key(x, z):
        if z == (0, 0):
            return 1, 0, 0
        a, b = multiply(x, (z[0], -z[1]))
        c = norm(z)
        d = gcd(a, b, c)
        return a//d, b//d, c//d

    small = [(a, b) for a in range(-8, 9) for b in range(-8, 9) if a*a+b*b <= 64]
    domain = {key(x, z) for x in small for z in small if norm(x)+norm(z)}
    lengths = Counter()
    for point in domain:
        seen = set()
        while point in domain and point not in seen:
            seen.add(point)
            a, b, c = point
            d = (a-c, b)
            point = key(multiply(d, d), (-4*a*c, -4*b*c))
        lengths[len(seen)] += 1
    assert lengths == {1: 6379, 2: 83, 3: 7, 4: 1}
    print("Distinct states before exit or repeat", sorted(lengths.items()))


def size_limits(bits):
    x, z = (4, -3), (1, -1)
    for _ in range(12):
        d = (x[0]-z[0], x[1]-z[1])
        x, z = multiply(d, d), multiply((-4, 0), multiply(x, z))
    height = log2(max(norm(x), norm(z)))/2
    assert (height-1)/4096 > 2.917 and (height+2)/4096 < 2.919
    print("Height at step 12", height)
    for j in (36, 47):
        low, high = 2.917*2**j, 2.919*2**j
        print("Unreduced coordinate height at step", j, low, high)
        if j == 47:
            assert 2*high+1 < bits/2
        else:
            capacity = 16*2**30*8
            assert low > capacity+1
            limit = int(2*(high+capacity+2)//332_192_830)
            print("Resident batch ceiling, optimistic T4-years",
                  limit, bits/limit*0.0066899223953/gm.YEAR)
    small_orbits()
    assert 0.45*2**50 > 5_680_249*450_000_000/6
    blocks = 332_192_831//55
    print("Successful single batch, TB per forced write and years",
          (bits/6-3)/8e12, blocks*(bits/6-3)/8/320e9/gm.YEAR)


def archive():
    data = Path(gm.__file__).with_suffix(".bits").read_bytes()
    assert sha256(data).hexdigest() == gm.DIGEST
    ps = gm.prime_lists()[0]
    keep = np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little")[:len(ps)]
    ps = ps[keep.astype(bool)]
    assert len(ps) == 5_680_249
    hazards = [0., 0., 0.]
    offset, bits, threshold = 0, 0, 0
    # For independent Bernoulli trials, E(i^hits)=product(1-p+ip).
    for j in range(0, len(ps), gm.BLOCK):
        p = ps[j:j+gm.BLOCK].astype(np.int64)
        prob = exp(np.euler_gamma)*np.log2(8*p+1)/p
        parity = hazards[0] + np.log1p(-2*prob).cumsum()
        radius = hazards[1] + 0.5*np.log1p(-2*prob*(1-prob)).cumsum()
        angle = hazards[2] + np.arctan(prob/(1-prob)).cumsum()
        detect = (3 - np.exp(parity) - 2*np.exp(radius)*np.cos(angle))/4
        assert (np.diff(detect) > 0).all()
        if not threshold and detect[-1] >= 0.5:
            i = int(np.searchsorted(detect, 0.5))
            threshold = offset+i+1
            print("Two-bit threshold, last p, adjacent probabilities",
                  threshold, p[i], detect[i-1], detect[i])
        hazards = [parity[-1], radius[-1], angle[-1]]
        offset += len(p)
        bits += int((p-1).sum())
    print("All labels, modeled detection, lower bound for product bits",
          len(ps), detect[-1], bits)
    print("TB per residue and T4-years writing once per step",
          bits/8e12, bits/8/320e9*int(ps[-1])/gm.YEAR)
    assert int(ps[-1]) <= 4*int(ps[0])-7
    minimum_bits = int((ps[:4_677_123].astype(np.int64)-1).sum())
    size_limits(minimum_bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the orbit checks")
    ctx.threads = 1
    start = process_time()
    timings(*check_cases())
    projection_collision()
    archive()
    print("Total CPU seconds", process_time()-start)
