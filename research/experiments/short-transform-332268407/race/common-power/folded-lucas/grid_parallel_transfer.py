"""A common supplied witness on a smooth Gaussian family, with width checks."""
from collections import Counter
from math import gcd, lcm, prod
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_strip_holdout import small_primes


def old_grid():
    u = 3+6*np.arange(1024, dtype=np.int64)[:, None]
    v = 1+6*np.arange(1024, dtype=np.int64)
    den = u*u
    num = 2*u+v*v
    assert max(den.max(), num.max()) < 2**26
    common = np.gcd(den, num)
    keys = ((den//common) << 26) + num//common
    distinct, count = np.unique(keys, return_counts=True)
    assert np.bincount(count).tolist() == [0, 1048418, 79]
    # Every repeated class also matches by exact cross multiplication.
    for key in distinct[count > 1]:
        (a, b), (c, d) = np.argwhere(keys == key)
        assert num[a, b]*den[c, 0] == num[c, d]*den[a, 0]
    k = 116708-79
    required = k*166096406-52*(k*(k-1)//2)
    print("Old classes, singleton/pair, guaranteed common odd exponent bits",
          len(distinct), np.bincount(count).tolist(), required)


def smooth_constant():
    primes = list(small_primes(65536))
    L0 = fmpz(1)
    for p in primes[2:]:
        power = p
        while power*p < 2**30:
            power *= p
        L0 *= power
    assert L0.bit_length() == 142744
    return L0


def population(L0):
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"transfer"
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
             "grid_parallel_transfer.cpp", "-o", binary], check=True)
        lines = check_output(["rtk", "proxy", binary], text=True).splitlines()
    print(lines[-1])
    _, a, b, total, largest, _, _ = lines[-1].split()
    assert (int(a), int(b), int(total)) == (3362351, 3361204, 6723555)
    # Independently mark multiples of oversized primes for every initial d.
    prefix = 2**18
    stop = 6*prefix+2
    good = bytearray([1])*stop
    for p in small_primes(stop):
        if p > 65536:
            good[p::p] = bytes((stop-1)//p)
    seen = set()
    sparse = 0
    for line in lines[:-1]:
        _, raw, flag = line.split()
        d = int(raw)
        assert 1 <= d < 2**27 and gcd(d, 6) == 1
        if d < prefix:
            assert int(flag) == good[d]*good[6*d+1]
            seen.add(d)
        else:
            assert int(flag) == (L0 % d == 0 and L0 % (6*d+1) == 0)
            sparse += 1
    assert seen == {d for d in range(1, prefix) if gcd(d, 6) == 1}
    print("Initial, further direct checks", len(seen), sparse)
    return int(total), int(largest)


def target(L0, total, largest):
    P = fmpz.primorial_ui(2_000_000)//6
    L = P*L0
    H = 12*L
    bound = L*L0**2
    bits = L.bit_length()
    m = 166096398-2*bits+2*(bits%2)
    s = (2*m+4*bits+77)//3
    assert (bits, m, s) == (3026094, 160044210, 110730957)
    assert m%4 == 2 and s <= m and L%2 and L%3
    assert 2*(m-s)+4*bits+75 <= s and (m-s)+2*bits+66 < s
    assert 2*m+4*bits+14 == 332192810
    assert 2*m+4*bits+75 == 332192871
    log10_2 = arb(2).log()/arb(10).log()
    endpoint = []
    for d in (1, largest):
        r = 6*d
        assert L0%d == L0%(r+1) == 0
        t = L//d
        w = t*(r+1)**2
        u, v = H*w, t*(r*r-1)
        assert 2*u+v**2 == w**2 and v**2+4*u == w*t*(r*r+6*r+1)
        assert bound%w == w%P == 0 and (bound//w)%2 == 1
        high = u*u
        low = w*w
        assert high.bit_length() < m and low.bit_length() < m
        height = 2*m+high.bit_length()
        # Bounding by the top bit suffices when both log bounds have the same floor.
        lower = ((height-1)*log10_2).floor().unique_fmpz()
        upper = (height*log10_2).floor().unique_fmpz()
        if lower != upper:
            top = high >> (high.bit_length()-100)
            tail = (height-100)*log10_2
            lower = (tail + arb(top).log()/arb(10).log()).floor().unique_fmpz()
            upper = (tail + arb(top+1).log()/arb(10).log()).floor().unique_fmpz()
        assert lower == upper
        endpoint.append(int(lower)+1)
    D_bits = m+((H*bound)**2).bit_length()
    assert (bound**2).bit_length() < m and D_bits == 172719563
    print("P, L0, L, Lambda bits", P.bit_length(), L0.bit_length(), bits, bound.bit_length())
    print("m, s, endpoint digits", m, s, endpoint)
    print("Odd factor, producer exponent, quarter exponent bits", D_bits, D_bits+m-s, D_bits+m-2)
    guard = 175*272*2**26
    bits_min = (total*332192810-guard)//4
    k = 110000
    group_min = k*332192810-175*k*(k-1)//2
    assert bits_min > 69*8*10**12 and group_min > 4.43*8*10**12
    print("Whole lcm bit lower bound, decimal TB", bits_min, bits_min/8e12)
    print("110k lcm bit lower bound, decimal TB", group_min, group_min/8e12)
    assert 386*332192810-175*386*385//2 > 8*16*10**9
    batch_min = total*(332192810-175*384//2)
    years = 8*320*10**9*365*86400
    for lower in (bits_min, batch_min):
        print("Device years for full-width writes, producer, end-to-end",
              lower*(D_bits+m-s-1)/years, lower*(D_bits+m-3)/years)
    odds = prod(p/(p-1) for p in small_primes(2_000_000))/(332192871*np.log(2))
    print("Illustrative independent rough candidate model", -np.expm1(total*np.log1p(-odds)))


def reduced():
    ds = (1, 5, 7)
    L0 = lcm(*ds, *(6*d+1 for d in ds))
    groups = Counter()
    signs = Counter()
    shared_seconds = direct_seconds = 0.
    distinct = set()
    for i in range(256):
        L = L0*35*(6*i+1)
        H, bound = 12*L, L*L0**2
        bits = L.bit_length()
        m = 4*bits+42+4*(i%4)
        s = (2*m+4*bits+29)//3
        R, Q = 1 << m, 1 << s
        W = 1+R*H*H
        candidates = [1+R*W*(L//d*(6*d+1)**2)**2 for d in ds]
        assert not distinct.intersection(candidates)
        distinct.update(candidates)
        true = [bool(fmpz(n).is_prime()) for n in candidates]
        start = process_time()
        M = lcm(*candidates)
        Z = pow(3, (W*bound**2) << (m-s), M)
        Y = pow(Z, 1 << (s-2), M)
        aggregate = gcd(M, Y*Y+1)
        shared_seconds += process_time()-start
        start = process_time()
        direct = [pow(3, n//2, n) == n-1 for n in candidates]
        direct_seconds += process_time()-start
        assert direct == true
        assert aggregate == prod(n for n, prime in zip(candidates, true) if prime)
        groups[sum(true), M != prod(candidates)] += 1
        for n, d, prime in zip(candidates, ds, true):
            t = L//d
            r = 6*d
            w = t*(r+1)**2
            u, v = H*w, t*(r*r-1)
            A, B = 1+R*u, v << (m//2)
            assert n == A*A+B*B and n%24 == 17
            assert 2*u+v*v == w*w and bound%w == 0
            assert (bound//w)**2%4 == 1
            c = R//Q
            assert c*w*w < Q and c*c*u*u+1 < Q
            assert (r+2)**2 < r*r+6*r+1 < (r+3)**2
            sign = 1 if t%3 == 1 else -1
            assert prime == (gcd(A, v) == 1 and (B*Y-sign*A)%n == 0)
            assert prime == ((Y*Y+1)%n == 0)
            assert Y%n == pow(3, (n//4)*(bound//w)**2, n)
            if prime:
                assert Z%n == pow(3, (n-1)//Q*(bound//w)**2, n)
                signs[sign] += 1
    assert len(distinct) == 768 and signs == Counter({1: 15, -1: 5})
    assert groups == Counter({(0, False): 230, (1, False): 18,
                              (0, True): 7, (2, False): 1})
    assert any(num > 1 for num, common in groups)
    assert any(common for num, common in groups)
    print("Reduced (prime count, noncoprime) frequencies, prime signs", groups, signs)
    print("CPU seconds common, separate", shared_seconds, direct_seconds)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for replay")
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    old_grid()
    L0 = smooth_constant()
    target(L0, *population(L0))
    reduced()
    print("Parent CPU seconds", process_time()-start)
