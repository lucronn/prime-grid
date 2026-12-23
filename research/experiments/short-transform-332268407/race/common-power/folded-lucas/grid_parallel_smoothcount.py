"""Exact smooth multiplier count, shared witness, and signed-interval width."""
from collections import Counter
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_transfer import smooth_constant
from grid_strip_holdout import small_primes


def prime_counts(n):
    """Compute pi(v) simultaneously for the distinct quotients v = floor(n/k)."""
    root = isqrt(n)
    values = [n//k for k in range(1, root+1)]
    values.extend(range(values[-1]-1, 0, -1))
    count = {v: v-1 for v in values}
    for p in range(2, root+1):
        if count[p] == count[p-1]:
            continue
        square = p*p
        earlier = count[p-1]
        for v in values:
            if v < square:
                break
            count[v] -= count[v//p]-earlier
    return count


def count_smooth(bound, first):
    n = 2*bound**2-1
    assert first <= bound+1
    pi = prime_counts(n)
    coprime = (n+5)//6+(n+1)//6
    singles = sum(pi[n//k]-pi[bound] for k in range(1, n//(bound+1)+1) if gcd(k, 6) == 1)
    doubles = sum(pi[n//p]-pi[p] for p in range(bound+1, isqrt(n)+1) if pi[p] > pi[p-1])
    initial = (first+4)//6+first//6
    result = coprime-singles+doubles-initial
    print("Bound, n, pi(n), coprime, singles, doubles, prefix, survivors",
          bound, n, pi[n], coprime, singles, doubles, initial, result)
    return result


def small_counts():
    for bound, first in ((64, 17), (256, 17), (512, 289)):
        n = 2*bound**2-1
        # Direct independent marking by each prime larger than the cutoff.
        alive = bytearray([1])*(n+1)
        for p in small_primes(n):
            if p > bound or p <= 3:
                alive[p::p] = bytes(n//p)
        assert count_smooth(bound, first) == sum(alive[first:])


def signed_width(n, count):
    # Every common prime is above two million and hence has square above 2n.
    assert (2_000_000+1)**2 > 2*n
    bits = (2*n).bit_length()
    assert bits == 34
    for k in (731, 6_176_050, count):
        lost = min(66*k*(k-1)//2, bits*(1 << bits))
        lower = k*332192810-lost
        years = lower*332763770/(8*320*10**9*365*86400)
        assert years > 1
        print("Count, LCM lower bound in bits, decimal PB, full-width write years",
              k, lower, lower/8e15, years)
    assert lower == 230551770820815574


def full_size():
    n = 2**33-1
    count = count_smooth(65536, 289)
    assert count == 694031743
    L0 = smooth_constant()
    square = L0**2
    primes = [p for p in small_primes(65536) if p >= 17]
    assert len(primes) == 6536 and primes[-1] == 65521
    assert all(L0%p == 0 for p in primes)
    # The inequalities include squares. Unique factorization gives distinct products.
    assert primes[0]**2 == 289 and primes[-1]**2 <= n
    pairs = len(primes)*(len(primes)+1)//2
    assert pairs == 21362916
    print("Pairs, additional smooth, total with Gaussian", pairs, count-pairs, count+6723555)
    top = next(j for j in range(n, 288, -2) if square%j == 0)
    assert top == 1237*1549*4483 == 8589934579
    P = fmpz.primorial_ui(2_000_000)//6
    L = P*L0
    H = 12*L
    multiple = L*square
    m, s = 160044210, 110730957
    bits = L.bit_length()
    assert 2*(m-s)+4*bits+75 <= s and (m-s)+2*bits+66 < s
    assert 2*m+4*bits+14 == 332192810
    assert 2*m+4*bits+75 == 332192871
    assert (multiple**2).bit_length() < m
    assert 2*m-2+((H*multiple)**2).bit_length() == 332763771
    digits = []
    for j in (289, top):
        w = L*j
        u = H*w
        assert w%P == 0 and multiple%w == 0 and (multiple//w)%2 == 1
        assert (j-1)**2 < j*j-576 < j*j
        assert (w*w).bit_length() < m and u**2+1 < 2**(4*bits+75)
        log_scale = 2*m*arb(2).log()
        lower = ((log_scale+arb(u*u).log())/arb(10).log()).floor().unique_fmpz()
        upper = ((log_scale+arb(u*u+1).log())/arb(10).log()).floor().unique_fmpz()
        assert lower == upper
        digits.append(1+int(lower))
    assert digits == [100000003, 100000018]
    print("Largest j, endpoint digits", top, digits)
    signed_width(n, count)


def reduced():
    # This L0 squared contains each 23-smooth j through 1057 coprime to six.
    L0 = 25*49*11*13*17*19*23
    js = [j for j in range(289, 1058) if (L0**2)%j == 0]
    pairs = {a*b for a, b in combinations_with_replacement((17, 19, 23), 2)}
    assert len(js) == 30 and len(pairs) == 6 and pairs.issubset(js)
    assert all((j-1)**2 < j*j-576 < j*j for j in js)
    all_labels = set()
    outcomes = Counter()
    hits = []
    shared = separate = 0.
    for i in range(10):
        L = L0*35*(6*i+1)
        multiple = L*L0**2
        m = 4*L.bit_length()+50
        s = (2*m+4*L.bit_length()+32)//3
        H = 12*L
        R = 1 << m
        W = 1+R*H*H
        Q = 1 << s
        c = R//Q
        labels = []
        for j in js:
            w = L*j
            u = H*w
            n = 1+R*W*w*w
            assert n == 1+R*w*w+R*R*u*u and n%24 == 17 and n%35 == 1
            assert c*w*w < Q and c*c*u*u+1 < Q
            assert multiple%w == 0 and (multiple//w)**2%4 == 1
            labels.append(n)
        assert not all_labels.intersection(labels)
        all_labels.update(labels)
        prime = [bool(fmpz(n).is_prime()) for n in labels]
        start = process_time()
        M = lcm(*labels)
        Z = pow(fmpz(3), c*W*multiple**2, fmpz(M))
        Y = pow(Z, 1 << (s-2), fmpz(M))
        aggregate = int((Y*Y+1).gcd(M))
        shared += process_time()-start
        start = process_time()
        direct = [pow(fmpz(3), n//2, fmpz(n)) == n-1 for n in labels]
        separate += process_time()-start
        assert prime == direct
        assert aggregate == prod(n for n, ok in zip(labels, prime) if ok)
        assert [(Y*Y+1)%n == 0 for n in labels] == prime
        hits.extend((i, j) for j, ok in zip(js, prime) if ok)
        outcomes[sum(prime), M != prod(labels)] += 1
    assert len(all_labels) == 300 and hits == [(0, 847), (5, 425), (9, 299), (9, 847)]
    assert all(j not in pairs for i, j in hits)
    print("Reduced prime labels, (prime count, noncoprime) groups", hits, outcomes)
    print("Shared, separate CPU seconds", shared, separate)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    small_counts()
    full_size()
    reduced()
    print("CPU seconds", process_time()-start)
