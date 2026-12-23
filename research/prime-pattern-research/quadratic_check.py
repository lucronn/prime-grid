"""Exact small prefix, quadratic-orbit and additive transform checks."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, prod
from time import perf_counter

import numpy as np

from binary_rank import BASE, check_prime, composite_witness, prime_certificate, timed
from character import jacobi
from order_check import matrix_trace
from overlap_check import factor
from primitive import divide, divisors, phi
from structure import primes_through


def negative(a, n):
    return int(jacobi(a, n) == -1)


def window_histogram(length, primes):
    """Integer weights of the number of positions left after the larger primes."""
    weights = [0]*length + [1]
    for q in primes:
        previous = weights
        weights = [(q-j)*v for j, v in enumerate(previous)]
        for j in range(1, length+1):
            weights[j-1] += j*previous[j]
    return weights


def windows(n, primes, parity, length, counts):
    p = primes[0]
    rest = prod(primes[1:])
    free = [int(gcd(j, rest) == 1) for j in range(n)]
    hist = [0]*(length+1)
    size = sum(free[1:length+1])
    odd = hits = collisions = 0
    for t in range(n):
        hist[size] += 1
        occupied = parity[t] ^ parity[(t+length) % n] ^ int(t+length >= n)
        events = [q for q in primes if q-(t % q) <= length]
        odd += occupied
        hits += len(events) % 2
        collisions += sum(q*r-(t % (q*r)) <= length for q, r in combinations(events, 2))
        size += free[(t+length+1) % n] - free[(t+1) % n]
    assert abs(hits-odd) <= collisions
    assert n-2*hits == n*prod(Q(q-2*length, q) for q in primes)
    assert collisions == n*length*sum(Q(1, q*r) for q, r in combinations(primes, 2))
    assert 2*sum(parity) >= odd-length
    expected = window_histogram(length, primes[1:])
    assert hist == [w*(n//rest) for w in expected]
    signed = sum((-1)**(length-i)*(p-2*i)*w for i, w in enumerate(hist))
    assert signed == p*(n-2*odd)
    counts["windows"] += n
    return abs(signed)


def prefix_checks():
    counts = Counter()
    for n in range(3, 1024, 2):
        parts = factor(n, BASE)
        primes = [p for p, _ in parts]
        radical = prod(primes)
        parity = [0]
        total = 0
        for j in range(1, n):
            total += jacobi(j, n)
            parity.append((total+j) % 2)
            assert parity[j] ^ parity[j-1] == (gcd(j, n) > 1)
            assert parity[j] == (parity[j % radical] ^ ((j//radical) % 2))
        counts["prefixes"] += n
        if len(primes) == 1:
            assert 2*sum(parity) == n-primes[0]
        if len(primes) == 2:
            assert 2*sum(parity) == n-1
        if radical == n and len(primes) == 1:
            continue
        p = primes[0]
        windows(n, primes, parity, (p-1)//2, counts)
        fraction = prod((Q(q-1, q) for q in primes[1:]), start=Q(1))
        length = round(p/(2*fraction))
        if length < p:
            signed = windows(n, primes, parity, length, counts)
            assert signed <= Q(222, 100)*n
            counts["balanced lengths"] += 1
    for n in (11, 25, 35):
        p = factor(n, BASE)[0][0]
        for i, j in combinations(range(p), 2):
            pairs = {((a+i*b) % n, (a+j*b) % n) for a, b in product(range(n), repeat=2)}
            assert len(pairs) == n*n
            counts["seed pairs"] += len(pairs)
    print("prefix", dict(counts))


def ramanujan(n, r):
    value = 1
    for p, e in factor(n, BASE):
        if r % (p**(e-1)):
            return 0
        value *= p**(e-1) * (p-1 if r % (p**e) == 0 else -1)
    return value


def fibers(n, a, ram, counts):
    # Count every vector. Only the origin has an orbit of size one.
    full = Counter((x*x + a*y*y) % n for x, y in product(range(n), repeat=2))
    shifts = [x*x % n for x in range(1, n//2+1)]
    axis = Counter(shifts + [a*v % n for v in shifts])
    polynomial = 0
    for r in range(n):
        direct = full[r]
        inverse = sum(n//d*jacobi(-a, d)*row[r] for d, row in ram.items())
        assert inverse == direct
        assert (direct+(r == 0)) % 2 == 0
        assert ((direct+(r == 0))//2 - axis[r] - (r == 0)) % 2 == 0
        polynomial |= (axis[r] % 2) << r
        counts["residue counts"] += 1
    for d in ram:
        assert divide(polynomial, phi(d))[1] == negative(a, d)
        if 1 < d < n:
            counts["proper frequency orders"] += 1
    if negative(a, n):
        assert axis[1] % 2 == (len(factor(n, BASE)) == 1)
        counts["negative twists"] += 1
    return axis, shifts


def floor_checks():
    counts = Counter()
    first = None
    for n in range(3, 66, 2):
        factors = factor(n, BASE)
        ram = {d: [ramanujan(d, j) for j in range(n)] for d in divisors(n)}
        for a in range(1, n):
            if gcd(n, a) != 1:
                continue
            axis, squares = fibers(n, a, ram, counts)
            for b in (-1, 2, *range(1, 16, 2)):
                if gcd(b, n) != 1:
                    continue
                terms = [(e, negative(a, p)*negative(b, p)) for p, e in factors]
                real = sum(((e+1)//2)*v for e, v in terms) % 2
                old = sum(e*v for e, v in terms) % 2
                if real != old:
                    counts["changed at powers"] += 1
                    if first is None:
                        first = (n, a, b, real, old)
                gauss = sum(axis[j]*(2*b*j//n) for j in range(1, n//2+1)) % 2
                assert gauss == real
                signs = 0
                for t in squares:
                    sign_a = (2*a*t//n) % 2
                    sign_ab = (2*a*b*t//n) % 2
                    sign_one = (2*t//n) % 2
                    sign_b = (2*b*t//n) % 2
                    signs ^= (1-sign_a)*sign_ab ^ (1-sign_one)*sign_b
                assert signs == real
                counts["Gauss kernels"] += 1
                if b <= 0 or b % 2 == 0:
                    continue
                floor = sum(axis[j]*(b*j//n) for j in range(1, n//2+1)) % 2
                assert floor == real
                expected = sum((e+1)//2*negative(b, p) for p, e in factors if p % 4 == 3)
                assert sum(b*((a*v) % n)//n for v in squares) % 2 == expected % 2
                for d, row in ram.items():
                    mass = sum(row[j]*(b*j//n) for j in range(1, n//2+1))
                    if d > 1:
                        support = factor(d, BASE)
                        predicted = len(support) == 1 and negative(b, support[0][0])
                        assert mass % 2 == predicted
                        counts["grouped kernel traces"] += 1
                counts["floor kernels"] += 1
    assert first is not None
    print("quadratic fibers", dict(counts), "first corrected example", first)


def constant_runs():
    checks = nonzero = 0
    for n in range(3, 2050, 2):
        for a, b in product((2, 3, 5), (3, 5, 7)):
            if gcd(a*b, n) != 1:
                continue
            length = n//(4*a*b)
            last = changes = 0
            for x in range(1, length+1):
                residues = (x*x % n, a*x*x % n)
                bit = sum(b*r//n for r in residues if 2*r < n) % 2
                changes += bit != last
                last = bit
            jumps = b//2 + (b//2 % 2)
            floor = (a-1)*jumps*(length*length//n)
            assert changes >= floor
            nonzero += floor > 0
            checks += 1
    print("constant runs", checks, "positive lower bounds", nonzero)


def boxes():
    counts = Counter()
    for bits in range(1, 8):
        size = 2**bits
        for sign in (-1, 1):
            graph = np.zeros((size, size))
            for x in range(1, size, 2):
                graph[x, sign*pow(x, -1, size) % size] = 1
            transform = np.fft.fft2(graph)
            for h, k in product(range(size), repeat=2):
                if h == k == 0:
                    continue
                assert abs(transform[h, k])**2 <= 64*size*gcd(h, k, size) + 1e-8
                counts["frequencies"] += 1
                counts["one zero"] += (h*k == 0)
            for step, start in product((3, 5, 15), range(6)):
                length = 1+start*(size-1)//5
                xs = [(start+step*j) % size for j in range(length)]
                ys = list(range(1, size//2+1))
                observed = sum((x*y-sign) % size == 0 for x, y in product(xs, ys))
                fx = np.fft.ifft(np.bincount(xs, minlength=size))
                fy = np.fft.ifft(np.bincount(ys, minlength=size))
                assert abs(observed - np.sum(transform*np.outer(fx, fy))) < 1e-8
                assert abs(fx[0]*fy[0]*transform[0, 0]-len(xs)*len(ys)/(2*size)) < 1e-8
                counts["boxes"] += 1
    print("inverse graph", dict(counts))


def trial():
    counts, costs = Counter(), Counter()
    trial_primes = primes_through(1024)
    with timed(costs, "square table"):
        squares = np.arange(1, 2**19+1, dtype=np.int64)
        np.square(squares, out=squares)
        residues = np.empty_like(squares)
        hits = np.empty(len(squares), dtype=bool)
    for m, sign in product(range(6, 11), (1, -1)):
        with timed(costs, "prepare"):
            raw = [(k << m)+sign for k in range(2**(m-1)+1, 2**m, 2)]
            initial = [n for n in raw if all(n % p for p in BASE if p <= 7)]
        with timed(costs, "TF97"):
            deeper = {n for n in initial if all(n % p for p in BASE if p > 7)}
        with timed(costs, "trial labels"):
            primes = {n for n in raw if all(n % i for i in range(2, isqrt(n)+1))}
        assert primes <= deeper
        counts.update(raw=len(raw), screened=len(initial), TF97=len(deeper), primes=len(primes))
        for n in initial:
            with timed(costs, "point"):
                a = next(j for j in range(2, n) if jacobi(j, n) == -1)
                half = n//2
                np.remainder(squares[:half], n, out=residues[:half])
                np.equal(residues[:half], 1, out=hits[:half])
                first = np.count_nonzero(hits[:half])
                np.equal(residues[:half], pow(a, -1, n), out=hits[:half])
                second = np.count_nonzero(hits[:half])
                passed = int(first+second) % 2
            counts["point"] += passed
            counts["squares"] += n//2
            with timed(costs, "auxiliary"):
                parts = factor(n, trial_primes)
                assert first == 2**(len(parts)-1) and second == 0
                assert passed == (n in primes)
                totient = prod(p**(e-1)*(p-1) for p, e in parts)
                assert (totient//2) % 2 == (passed and sign == -1)
                assert jacobi(1, n) == 1
            start = perf_counter()
            witness = composite_witness(n)
            if witness is None:
                certificate = prime_certificate(n, sign)
            elapsed = perf_counter()-start
            assert (witness is None) == (n in primes)
            costs["test common"] += elapsed
            if n in deeper:
                costs["test deep"] += elapsed
            if passed:
                costs["test point"] += elapsed
                with timed(costs, "replay"):
                    if sign == 1:
                        assert check_prime(n, sign, certificate, m)
                    else:
                        assert matrix_trace(certificate, 1, (n+1)//4, n) == 0
    print("trial population", dict(counts))
    common = costs["prepare"] + costs["replay"]
    for method, extra in (("common", 0), ("deep", costs["TF97"]),
                          ("point", costs["point"]+costs["square table"])):
        print(method, "seconds through proofs", round(common+extra+costs["test "+method], 6))
    print("costs", {key: round(value, 6) for key, value in costs.items()})


if __name__ == "__main__":
    prefix_checks()
    floor_checks()
    boxes()
    constant_runs()
    trial()
