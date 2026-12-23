"""Factorial consistency and power characters for Mersenne prime candidates."""
from hashlib import sha256
from math import prod
from statistics import median
from time import process_time, process_time_ns

import numpy as np
from flint import ctx, fmpz
from gmpy2 import jacobi, mpz, powmod

from grid_census import extended_labels, range_data
from grid_census_jacobisum import predicted
from grid_census_pole import advance, mersenne
from principal_phase_table import phase_table


def prime_exponents(a, b):
    return [p for p in range(a, b+1, 2) if fmpz(p).is_prime()]


def sign(p):
    return -1 if p % 8 in (1, 7) else 1


def bases(p, n):
    """Evaluate both predicted factorial products in the candidate ring."""
    g = mpz((-1)**(p//2+1))
    correction = g
    r = mpz(1)
    shift = mpz(1)
    for j in range(2, p):
        u = pow(j, -1, p)
        odd = u+p if u % 2 == 0 else u
        g = g*powmod(shift, u-1, n) % n
        r = r*powmod(shift, (odd-1)//2, n) % n
        if u % 2 == 0:
            correction = correction*shift % n
        shift = 2*shift+1
    assert r*r % n == g*powmod(correction, p, n) % n
    assert jacobi(g, n) == sign(p)
    return g, r


def folded(p, n):
    """Fold d and p-d before powering. Keep the rotation and the sign."""
    h = p//2
    shift = mpz(1)
    result = mpz(1)
    neg = h+1
    rotation = 0
    for d in range(1, h+1):
        left = pow(1+d, -1, p)-1
        right = pow(1-d, -1, p)-1 if d != 1 else 0
        neg += right
        rotation -= d*right
        result = result*powmod(shift, left+right, n) % n
        shift = 2*shift+1
    if neg % 2:
        result = -result
    return (result << (rotation % p)) % n


def character_check():
    """Verify the global cancellation independently of the large power test."""
    winners = composites = local_failures = 0
    for p in prime_exponents(5, 127):
        n = (1 << p)-1
        # Small controls only. Check each entry of the decomposition.
        parts = [(int(q), e) for q, e in fmpz(n).factor()]
        assert prod(q**e for q, e in parts) == n
        assert all(fmpz(q).is_prime() for q, e in parts)
        g = int(folded(p, mpz(n)))
        local = []
        for q, e in parts:
            value = pow(g, (q-1)//p, q)
            i = next(i for i in range(p) if pow(2, i, q) == value)
            local.append(e*i)
        assert sum(local) % p == 0
        if len(parts) == 1:
            winners += 1
        else:
            composites += 1
            local_failures += int(any(local))
            if p in (11, 29, 113):
                print("p and separate contributions", p, local)

        # Independent convolution formula for the p-th power character of 2^d-1.
        phases = phase_table(p)
        global_value = 0
        for d in range(1, p-1):
            ed = phases[d]
            check = 0
            for q, e in parts:
                value = pow((1 << d)-1, (q-1)//p, q)
                check += e*next(i for i in range(p) if pow(2, i, q) == value)
            assert ed == check % p
            global_value += (pow(1+d, -1, p)-1)*ed
        assert global_value % p == 0
    assert (winners, composites, local_failures) == (10, 19, 19)
    print("Prime, composite, composite with separate failure",
          winners, composites, local_failures)


def factorials(p):
    """Independent prime-field values of all (i*c)! for small p."""
    n = (1 << p)-1
    c = (n-1)//(2*p)
    values = [1]
    for i in range(1, 2*p):
        v = values[-1]
        for x in range(1+(i-1)*c, 1+i*c):
            v = v*x % n
        values.append(v)
    return values


def check_tables():
    relations = wilson = direct = 0
    for p in prime_exponents(5, 43):
        m = 2*p
        n = (1 << p)-1
        c = (n-1)//m
        g, r = bases(p, mpz(n))
        actual = factorials(p) if p <= 19 and fmpz(n).is_prime() else []
        if actual:
            assert pow(actual[2], p, n)*g % n == 1
            assert pow(actual[1], m, n)*r*r % n == 1
        # D_i multiplies y^i in the proposed value of (i*c)!.
        d = [1, 1]
        for a in range(1, m-1):
            row = predicted(p, m-a, m-1, -1)
            value = -sum(int(v) << j for j, v in enumerate(row)) % n
            d.append(value*d[-1] % n)
        assert d[-1] == r*r % n
        for a in range(1, m):
            assert (d[a]*d[m-a]-(-1)**(a+1)*d[-1]) % n == 0
            wilson += 1
            for b in range(1, m-a):
                # An independent formula with ordinary integer carries.
                factor = (-1)**(a*b)
                phase = 0
                for j in range(1, p):
                    u = pow(j, -1, p)
                    v = u+p if u % 2 == 0 else u
                    if a*u % p+b*u % p >= p:
                        phase += j
                    if a*v % m+b*v % m >= m:
                        phase -= j
                        factor = factor*(2-(1 << j)) % n
                factor = factor*pow(2, phase, n) % n
                assert factor*d[a]*d[b] % n == d[a+b]
                relations += 1
                if actual:
                    assert factor*actual[a]*actual[b] % n == actual[a+b]
                    direct += 1
        ratio = prod(d[2*i]*pow(d[2*i+1], -1, n) % n for i in range(1, p))
        assert ratio*d[p] % n == (-1)**(p//2) % n
        for i in range(1, p):
            assert (d[2*i]*d[p]-pow(2, 2*i*c, n)*d[i]*d[p+i]) % n == 0
    assert (relations, wilson, direct) == (15_672, 540, 1_608)
    print("Binomial identities, Wilson pairs, direct factorial checks", relations, wilson, direct)


def screen(p):
    n = (mpz(1) << p)-1
    g = folded(p, n)
    return powmod(g, (n-1)//(2*p), n) == sign(p) % n


def lucas(p):
    return advance(fmpz(4), p-2, mersenne(p)) == 0


def sweep(lo, hi):
    labels = prime_exponents(lo, hi)
    positives = []
    false_passes = [[], []]
    for p in labels:
        n = (mpz(1) << p)-1
        c = (n-1)//(2*p)
        assert c.bit_length() == p-p.bit_length()
        g, r = bases(p, n)
        assert g == folded(p, n)
        prime = lucas(p)
        assert bool(fmpz(int(n)).is_prime()) == prime
        if prime:
            positives.append(p)
        for i, x in enumerate((g, r)):
            hit = powmod(x, c, n) == jacobi(x, n) % n
            if prime:
                assert hit
            elif hit:
                false_passes[i].append(p)
    assert false_passes == [[], []]
    print("Interval, trials, primes, false passes", (lo, hi), len(labels), positives, false_passes)


def benchmark():
    for start in (113, 509, 1279):
        labels = prime_exponents(start, start+74)[:8]
        assert len(labels) == 8
        times = {screen: [], lucas: []}
        for i in range(7):
            results = []
            for test in ((lucas, screen) if i % 2 else (screen, lucas)):
                before = process_time_ns()
                results.append([test(p) for p in labels])
                times[test].append((process_time_ns()-before)/1e6)
            assert results[0] == results[1]
        a = median(times[screen])
        b = median(times[lucas])
        print("Eight exponents, prime count, folded ms, LL ms, ratio",
              labels, sum(results[0]), a, b, a/b)


def archive():
    labels, bits, extra, _ = range_data()
    labels, _ = extended_labels(labels, bits, extra)
    assert len(labels) == 2_329_806
    assert sha256(labels.astype("<u4").tobytes()).hexdigest() == (
        "2790562c747e6e7b0054112f1de70ab4cefaf7f29b69e273be6886fa96684f11")
    # Cross-check the quadratic answers with the count of fixed points.
    positive = np.isin(labels % 8, [3, 5])
    fixed_point = np.isin(labels % 8, [1, 3])
    assert (positive == ((labels//2+fixed_point) % 2 == 0)).all()
    print("Archive positive, negative", int(positive.sum()), int((~positive).sum()))
    p = int(labels.min())
    # For p odd, c = (2^(p-1)-1)/p has p - bit_length(p) bits.
    c_bits = p-p.bit_length()
    assert p == 332_211_157 and c_bits == 332_211_128
    assert (int(positive.sum()), int((~positive).sum())) == (1_166_095, 1_163_711)
    print("Minimum p, c bits, minimum dense seconds", p, c_bits,
          p*(c_bits-1)/(8*320e9))
    support = p//2-4
    print("Shift support, binary combinations", support, (support+1)//2-1)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    character_check()
    check_tables()
    sweep(5, 999)
    sweep(1001, 1451)
    benchmark()
    archive()
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
