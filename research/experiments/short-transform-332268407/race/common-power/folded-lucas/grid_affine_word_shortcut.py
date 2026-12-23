"""Sparse root checkpoints for the word family and reduced certificate controls."""
from collections import Counter
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_word_search import LAST, T, base_parts, screened_bases, witness_table


def radicals(limit):
    """Largest eligible h with B=(u sqrt(d))^h, storing just h,u,d."""
    result = {}
    for h in range(2, 2*limit.bit_length()+1):
        rest = h
        for p in (2, 3):
            while rest % p == 0:
                rest //= p
        if rest != 1:
            continue
        for d in (1, 2, 3, 6):
            if h % 2 and d != 1:
                continue
            for u in range(1, isqrt(limit//d)+1):
                b = u**h if h % 2 else (d*u*u)**(h//2)
                if b > limit:
                    break
                if b > 1:
                    result[b] = (h, u, d)
    return result


def sparse_root(b, t, u, d, n):
    m = 6*t
    r = u
    for p, divisor in ((2, 8), (3, 12)):
        if d % p == 0:
            j = m//divisor
            r = r*(pow(b, j, n)+pow(b, m-j, n)) % n
    return r


def shifted_power(x, b, t, n):
    """Recognize B^j using the first nonzero base-B digit of the centered value."""
    if not x:
        return None
    sign = 3 if 2*x > n else 0
    value = min(x, n-x)
    k = 0
    while value % b == 0:
        k += 1
        value //= b
    if k < 2*t and value == 1:
        return sign*t+k
    if k < t and value == b**t-1:
        return (sign+2)*t+k
    return None


def odd_root(x, b, t, n, h, r):
    """Reduced integer replay. Each multiplication by r is at most four shifts."""
    for c in range(h):
        if h % 2 or c % 2:
            j = shifted_power(x, b, t, n)
            if j is not None and (h*j-c) % 2:
                return (h*j-c) % (6*t*h)
        if c+1 < h:
            x = x*r % n
    return None


def reduced():
    t = 8
    bases = np.arange(3, 513, dtype=np.int64)
    roots = radicals(int(bases[-1]))
    totals = Counter()
    by_order = Counter()
    for b, a in zip(bases.tolist(), witness_table(bases, t).tolist(), strict=True):
        y = b**t
        n = y*y-y+1
        prime = bool(fmpz(n).is_prime())
        h, u, d = roots.get(b, (1, b, 1))
        r = sparse_root(b, t, u, d, n)
        order = 6*t*h
        assert pow(r, h, n) == b and (n-1) % (order*b) == 0
        assert pow(r, order//2, n) == n-1
        assert gcd(pow(r, order//3, n)-1, n) == 1
        for j in range(order):
            value = pow(r, j, n)
            result = odd_root(value, b, t, n, h, r)
            assert result == (j if j % 2 else None)
            totals["root values"] += 1
        by_order[h] += 1
        assert odd_root(0, b, t, n, h, r) is None
        assert odd_root(b+1, b, t, n, h, r) is None

        v = pow(a, (n-1)//(order*b), n)
        x = pow(v, b, n)
        assert x == pow(a, (n-1)//order, n)
        hit = odd_root(x, b, t, n, h, r) is not None
        euler = pow(a, (n-1)//2, n) == n-1
        assert not hit or euler
        assert hit or not prime
        totals["primes"] += prime
        totals["Euler passes"] += euler
        totals["checkpoint passes"] += hit
        parts = base_parts(b)
        if hit:
            for p in parts:
                assert pow(v, order*b//p, n) == pow(a, (n-1)//p, n)
            proved = prod(q for p, q in parts.items()
                          if gcd(pow(v, order*b//p, n)-1, n) == 1)
            if proved**3 > b*b:
                assert prime
                totals["one witness certificates"] += 1
            else:
                for other in range(3, 512, 2):
                    if not fmpz(other).is_prime() or pow(n, (other-1)//2, other) != other-1:
                        continue
                    v = pow(other, (n-1)//(order*b), n)
                    if odd_root(pow(v, b, n), b, t, n, h, r) is None:
                        break
                    for p, q in parts.items():
                        if proved % p and gcd(pow(v, order*b//p, n)-1, n) == 1:
                            proved *= q
                    if proved**3 > b*b:
                        totals["extra witness certificates"] += 1
                        break
            assert (proved**3 > b*b) == prime
            assert (n-1) % (proved**t) == 0
    print("Reduced labels by h, controls", sorted(by_order.items()), dict(totals))


def floor_log(x):
    result = x.floor().unique_fmpz()
    assert result is not None
    return int(result)


def population():
    roots = radicals(LAST)
    counts = Counter()
    savings = Counter()
    direct = Counter()
    examples = {}
    prime_buckets = Counter()
    log_product = arb(0)
    log_two = arb(2).log()
    # log2(1-B^(-t)) lies between -2^-80 and zero for all labels.
    correction = arb(0, 2**-80)
    order_bits = {h: arb(6*T*h).log()/log_two for h in (1, 2, 3, 4, 6)}
    for b, a in screened_bases().tolist():
        h, u, d = roots.get(b, (1, b, 1))
        assert (d*u*u)**h == b*b
        counts[h] += 1
        log_b = arb(b).log()/log_two
        if fmpz(b).is_prime():
            assert h == 1
            # For odd prime b, v2((n-1)/(6t)) = v2(b^2-1)-2.
            v = b*b-1
            prime_buckets[(v & -v).bit_length()-3] += 1
            log_product += T*log_b
        scaled = (2*T-1)*log_b+correction
        before = floor_log(scaled-1)
        after = floor_log(scaled-order_bits[h])
        savings[before-after] += 1
        direct[floor_log(scaled+log_b-1)-floor_log(scaled+log_b-order_bits[h])] += 1
        examples.setdefault(h, (b, a, u, d, before, after))
    assert sum(counts.values()) == 270_821
    print("Eligible labels by h, binary savings", sorted(counts.items()), sorted(savings.items()))
    print("Direct Euler screen savings", sorted(direct.items()))
    print("First (B,a,u,d,old,new) by h", sorted(examples.items()))
    print("Prime bases by exact two-valuation", sum(prime_buckets.values()),
          sorted(prime_buckets.items()))
    print("Floor log2 of product of B^t and of B^(t-1)", floor_log(log_product),
          floor_log(log_product*(T-1)/T))
    # Strict minor bound below 2^(r+70k+1) at q<=2^64 free scalar updates.
    overhead = 70*64+1
    least_u = 100_000_000*arb(10).log()/(3*log_two)
    print("Product gates, partial and common matrix", floor_log(least_u-order_bits[6])+1-overhead,
          floor_log(log_product)+1-overhead)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    reduced()
    population()
    print("CPU seconds", round(process_time()-start, 3))
