"""Complete deep labels, the primitive path bit, trace sources and tiny-list sieve."""

from collections import Counter
from math import gcd, isqrt, prod

import numpy as np
from flint import fmpz

from quadratic_line_radius_strip_singular_grid_order import positions, trace
from quadratic_line_radius_strip_singular_grid_tree import paths
from structure import primes_through


TRIPLE = 11_260_861, 11_260_877, 11_260_889
WHEEL = primes_through(2**16)


def addresses(k):
    # Positions are t*2^(k-1)+eps. The first address is positive only.
    return [(t, eps) for t in range(6) for eps in (1, -1)
            if (t or eps == 1) and (t*pow(2, k-1, 3)+eps) % 3]


def low_rows(start, stop):
    stats = Counter()
    deep = [Counter() for _ in range(4)]
    trial = prod(p for p in WHEEL if p <= 31)
    for k in range(start, stop):
        center = 8*4**k
        raw, primitive, partial = Counter(), Counter(), Counter()
        tagged = set()
        for index, (w, x, y) in enumerate(paths(k)):
            # The last branch is the outer loop in paths(). Check it from
            # w-x = 4*sign*(a/2) and (a/2)/c = 1 mod 4 as well.
            positive_terminal = index < (1 << (k-1))
            assert positive_terminal == ((w-x-4*y) % 16 == 0)
            w = abs(w)
            raw[w] += 1
            if positive_terminal:
                tagged.add(w*w % (1 << k))
            if gcd(x, y) == 1:
                primitive[w] += 1
                if positive_terminal:
                    partial[w] += 1
        expected = {((t << (k-1))+eps): t for t, eps in addresses(k)}
        direct = [set() for _ in range(4)]
        peak = 1
        for w in positions(2*k+1):
            n = center-w*w
            factors = fmpz(n).factor()
            tau = prod(e+1 for _, e in factors)
            peak = max(peak, tau)
            assert raw[w] <= tau and raw[w] % 2 == tau//2 % 2
            assert primitive[w] % 2 == (len(factors) == 1)
            prime = tau == 2
            assert prime == bool(fmpz(n).is_prime())
            survives = n <= 31 and prime or gcd(n, trial) == 1
            stats["labels"] += 1
            stats["primes"] += prime
            stats["raw extras"] += tau//2 % 2 and not prime
            stats["primitive extras"] += primitive[w] % 2 and not prime
            stats["one-sign errors"] += partial[w] % 2 != primitive[w] % 2
            if survives:
                stats["screened"] += 1
                stats["screened primes"] += prime
                stats["screened raw extras"] += tau//2 % 2 and not prime
                stats["screened primitive extras"] += primitive[w] % 2 and not prime
            for j in range(4):
                if (n+1) % (1 << (k+j)) == 0:
                    direct[j].add(w)
                    assert primitive[w] % 2 == prime
                    deep[j]["labels"] += 1
                    deep[j]["primes"] += prime
                    deep[j]["raw extras"] += tau//2 % 2 and not prime
                    deep[j]["survive"] += survives
                    deep[j]["one-sign errors"] += partial[w] % 2 != prime
        for j, count in enumerate((7, 3, 2, 1)):
            assert direct[j] == {w for w, t in expected.items() if t % 2**j == 0}
            assert len(direct[j]) == count
        assert len(tagged)*12*peak >= 2**(k-1)
        if k == stop-1:
            print("Last k, one-sign tag rank, max divisor count", k, len(tagged), peak)
    print("Range and stats", start, stop-1, dict(stats))
    print("Depth offsets", [dict(c) for c in deep])


def quotient(w, d, r):
    u, v = 0, 1
    for _ in range(r):
        u, v = v, w*v-(u << d)
    return u


def v2(n):
    return (n & -n).bit_length()-1


def lifts():
    stats = Counter()
    exceptions = []
    for n in range(3, 32, 2):
        for d in range(1, n, 2):
            if n % d:
                continue
            r = n//d
            for w in positions(d):
                u = quotient(w, d, r)
                small = (1 << (d+2))-w*w
                large = (1 << (n+2))-trace(w, d, r)**2
                assert large == small*u*u
                if d > 2*v2(r-1)+1:
                    assert abs(u) > 1
                    stats["unit exclusions"] += 1
                if len(fmpz(large).factor()) == 1:
                    assert r % u == 0 and large <= small*r*r
                    exceptions.append((d, r, w, large))
                stats["lifts"] += 1
    assert (1, 7, 1, 343) in exceptions
    print("Proper lifts and prime powers", dict(stats), exceptions)


def blocks():
    block = 1 << 19
    count = 1  # Include 2 in the final prime count.
    for start in range(3, 2**25, block):
        stop = min(start+block, 2**25+1)
        flags = np.ones((stop-start)//2, dtype=bool)
        for q in WHEEL[1:]:
            if q*q >= stop:
                break
            first = max(q*q, ((start+q-1)//q)*q)
            if first % 2 == 0:
                first += q
            flags[(first-start)//2::q] = False
        primes = start+2*np.flatnonzero(flags)
        count += len(primes)
        yield primes[(primes % 8 == 1) | (primes % 8 == 7)].astype(np.uint64)
    assert count == 2_063_689
    print("Wheel prime count", count)


def chi(w):
    assert gcd(w, 6) == 1
    return 1 if w % 12 in (1, 11) else -1


def selected_sign(q, d):
    # Transport the sign of the 59-seed through the common q-row.
    seed = chi(trace(1, 59, q, 12))
    low, high = 2, 1
    norm = pow(2, q, 12)
    for i in range(1, 62):
        if i == 59:
            normalized = seed*chi(high)
        if i == d:
            return normalized*chi(high)
        low, high = high, (high-norm*low) % 12


def value(k, t, eps, modulus):
    m = pow(2, k-1, modulus)
    return (32*m*m-(t*m+eps)**2) % modulus


def rejects_marker(k, key, p):
    if value(k, *key, p*p) == 0:
        return False
    for q in WHEEL[1:]:
        if q > 257:
            break
        # N/p and N*p have the same square class away from p.
        if pow(value(k, *key, q)*p, (q-1)//2, q) == q-1:
            return True
    return False


def price(survivors):
    assert len(survivors) == 2
    for linear in (0, .001):
        total = 0
        for index, (k, t, eps) in enumerate(survivors):
            height = 2*k+3
            p, z = height-k-1, k-2
            squares = 2*p+z
            work = squares*.0066899224+(4*p+2*z)*linear
            replay = squares*.0066899224+(4*p+z)*linear
            print("k, t, eps, first and both runs in T4-days", k, t, eps,
                  work/86400, (work+replay)/86400)
            total += work+(replay if index else 0)
        print("Fail then proof+replay, remaining with reserve", total/86400, 290-total/86400)
        total = 0
        for index, (k, t, _) in enumerate(survivors):
            c = 32-t*t
            # At most four short modular products on the binary path.
            # Price one product at two square times on both paths.
            fast = (2*k+1+2*4)*.0066899224+(2*k+6)*linear
            replay = (2*k-2+2*(c-2))*.0066899224+(2*k+c-3)*linear
            print("Opposite traces k, first and both runs in T4-days", k, fast/86400,
                  (fast+replay)/86400)
            total += fast+(replay if index else 0)
        print("New fail then proof+replay, remaining with reserve", total/86400, 290-total/86400)


def ring_trace(exponent, n):
    # Direct powering of 2 + sqrt(3) for small controls.
    x, y = 1, 0
    for bit in bin(exponent)[2:]:
        x, y = (x*x+3*y*y) % n, (2*x*y) % n
        if bit == "1":
            x, y = (2*x+3*y) % n, (x+2*y) % n
    return 2*x % n


def opposite_traces(k, t, eps):
    v = v2(t)
    d, a, b = k+v, (32-t*t) >> (2*v), t >> v
    n = (a << (2*d-2))-eps*(b << d)-1
    assert n == 8*4**k-((t << (k-1))+eps)**2
    assert n % 24 == 7 and (1 << (d-2))-b > 7
    common = 4
    for _ in range(d-1):
        common = (common*common-2) % n
    values = {1: common}

    def chebyshev(i):
        if i not in values:
            if i % 2:
                values[i] = (chebyshev(i//2)*chebyshev(i//2+1)-common) % n
            else:
                values[i] = (chebyshev(i//2)**2-2) % n
        return values[i]

    left, right = chebyshev(a), chebyshev(b)
    assert sum(i % 2 == 0 for i in values) <= 4
    assert sum(i % 2 for i in values)-1 <= 4
    linear = [2, common]
    for _ in range(2, a+1):
        linear.append((common*linear[-1]-linear[-2]) % n)
    assert (left, right) == (linear[a], linear[b])
    for _ in range(d-2):
        left = (left*left-2) % n
    assert left == ring_trace(a << (2*d-3), n)
    assert right == ring_trace(b << (d-1), n)
    prime = bool(fmpz(n).is_prime())
    assert ((left+right) % n == 0) == prime
    return prime, ((left-right) % n == 0) != prime


def check_proofs():
    # Below the analytic size-gap cutoff, check all admissible offsets.
    failures = []
    for k in range(3, 6):
        for t, eps in addresses(k):
            if not t:
                continue
            n = 8*4**k-((t << (k-1))+eps)**2
            left = ring_trace((32-t*t) << (2*k-3), n)
            right = ring_trace(t << (k-1), n)
            if ((left+right) % n == 0) != bool(fmpz(n).is_prime()):
                failures.append((k, t, eps, n))
    assert failures == [(3, 3, 1, 343)]
    print("Small opposite-trace exceptions", failures)
    for start, stop in ((6, 31), (31, 66)):
        stats = Counter()
        for k in range(start, stop):
            for t, eps in addresses(k):
                if t:
                    prime, wrong = opposite_traces(k, t, eps)
                    stats["tests"] += 1
                    stats["primes"] += prime
                    stats["wrong sign errors"] += wrong
        assert stats["wrong sign errors"]
        print("Opposite trace control", start, stop-1, dict(stats))


def sieve():
    rows = {}
    signs = {}
    rejected = set()
    for q in TRIPLE:
        for d in (59, 61):
            for base, exponent in ((q, d), (d, q)):
                assert base > 2*v2(exponent-1)+1 and exponent % 24 != 7
            n = d*q
            k = (n-1)//2
            assert (n+2)//3+2 < k and n//3+2+2*n.bit_length() < 332_192_807
            assert 2*k-2 > 332_192_807
            assert len(addresses(k)) == 7
            rows[k] = {entry: None for entry in addresses(k)}
            signs[k] = selected_sign(q, d)
    for primes in blocks():
        for k, cells in rows.items():
            powers = np.full_like(primes, 2)
            for bit in bin(k-1)[3:]:
                powers = powers*powers % primes
                if bit == "1":
                    powers = 2*powers % primes
            center = 32*powers*powers % primes
            for key in cells:
                if (k, key) in rejected:
                    continue
                t, eps = key
                w = (t*powers+1) % primes if eps == 1 else (t*powers-1) % primes
                hits = np.flatnonzero((w*w % primes) == center)
                for index in hits:
                    p = int(primes[index])
                    assert value(k, t, eps, p) == 0
                    if cells[key] is None:
                        cells[key] = p
                    if rejects_marker(k, key, p):
                        rejected.add((k, key))
                        break
    survivors = []
    for k, cells in rows.items():
        print("Height, sign, seven positions and divisors", 2*k+1, signs[k], cells)
        for (t, eps), divisor in cells.items():
            actual = chi(t*pow(2, k-1, 12)+eps)
            assert actual == (1 if t % 3 == 0 else -1)
            if divisor is None and t == 0:
                print("Surviving Mersenne exponent", 2*k+3, fmpz(2*k+3).factor())
            if divisor and (k, (t, eps)) not in rejected:
                print("Unresolved raw mark", 2*k+1, t, eps, divisor)
            if divisor is None and actual == signs[k]:
                survivors.append((k, t, eps))
    print("Certified unmarked", len(rejected))
    assert survivors == [(332_195_871, 1, 1), (343_456_748, 3, 1)]
    price(survivors)
    for j in range(4):
        trials = [p for row in rows.values() for (t, _), p in row.items() if t % 2**j == 0]
        print("Depth offset, tests and survivors", j, len(trials), trials.count(None))
    assert len(WHEEL) == 6542
    for s in (221_464_153, min(rows)):
        loss = 6542*30+(2*max(rows)+3+15)//16
        print("Residue depth, divisor loss, rank exponent floor", s, loss, s-5-loss)


if __name__ == "__main__":
    low_rows(5, 11)
    low_rows(11, 16)
    lifts()
    check_proofs()
    sieve()
