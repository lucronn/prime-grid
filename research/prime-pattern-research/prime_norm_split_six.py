"""Directed error bounds and small controls for the six-character search."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, isqrt, prod

from flint import fmpz

from prime_norm_prefix import H, L, LOSS, rates
from prime_norm_split import log_up, trial
from probe import HI, LO, exp_upper


K = H//2
Y = 2**25
B = 96_000_000
Q = 2**31-1
S = F(".2405")
INFLATION = F("1.272")
TINY = F(1, 10**9)
ROUND = F(1, 2**100)


def harmonic():
    # Two reduced classes mod 256, Grenié-Molteni under Dirichlet GRH.
    pi = F("3.14")
    ell = 25*LO
    single = 1/(8*pi)+(1/(4*pi)+6/ell+(1/(2*pi)+3/ell)*8*HI)/ell
    assert single < F(".18")
    assert F(".36")*(3*25*HI+4)/isqrt(Y) < F(".0036")
    assert F(".36")*(4*(25*HI)**2+8*25*HI+16)/(isqrt(Y)*LO) < 1
    assert F(".36")*(3*K*HI+4)/2**100 < TINY
    assert log_up(F(B, 25))/64+F(".0036") <= S
    assert exp_upper(S+F(1, Y)) < INFLATION
    assert F("1.782")*25*HI*(1+1/(2*ell**2)) < 31


def estimates():
    harmonic()
    slots = 4*L
    # Raw length exceeds 2^(K+excess). Keep >100 bits for every endpoint.
    excess = 48_000_397
    assert 30+4+B//2-excess < -120
    main = (INFLATION-1+INFLATION*(F(B, 64)+1)/(H-27-B))/(H-27)
    main = slots*(31*main/LO+ROUND)

    def sieve(bits):
        assert 1 <= bits < B
        return 31*INFLATION*(1+ROUND)/(bits*LO)

    single = 0
    for i in range(32):
        left = B+(K-B)*i//32
        right = B+(K-B)*(i+1)//32
        cutoff = (K+48_000_000-10_000-right)//2
        assert K+excess-right-2*cutoff > 10_000
        single += (log_up(F(right, left))/64+TINY)*sieve(cutoff)

    # Any compound crossing with a factor over half B, then those without.
    large = INFLATION*(2*HI*(F(B, 64)+1)/(64*B)+TINY)
    small = 2*INFLATION*((F(B, 128)+1)/B)**2
    spill = (log_up(F(B, K-B))/64+TINY)**2/2
    assert large+small < F(".000587") and spill < F(".0000121")
    assert 2*(K-B) > B
    assert excess-2*23_990_000 > 10_000
    assert K+excess-2*B-2*11_000_000 > 10_000
    compound = (large+small)*sieve(23_990_000)+spill*sieve(11_000_000)
    extra = main+slots*(single+compound)
    # All squareful marks are removed by coupling, even on unvisited rows.
    square = slots*(F(1, 2**64)+F(3, 2*Y**2)+sieve(23_000_000)/Y+ROUND)
    assert extra < F(".433") and square < F("1e-6")
    print("main, single, compound, squarefree, squareful",
          *map(float, (main, slots*single, slots*compound, extra, square)))
    u, v, c, _ = rates()
    suffix = 0
    for n in (L, L, 2*L):
        prime = n*u/L-comb(n, 2)*c/L**2
        false = F(".433")*n/slots
        crossing = false*(n-1)*v/(2*L)+ROUND
        debit = crossing*F(30, 29)
        assert 1-prime-false+debit > 0
        suffix = prime+(1-prime)*suffix-false*suffix-debit*(1-suffix)
        assert 0 < suffix < 1
    net = suffix-square-LOSS-F(1, 2**80)
    assert net > F(".502")
    print("net at .433", float(net))


def mul(x, y):
    a, b = x
    c, d = y
    return (a*c-b*d) % Q, (a*d+b*c) % Q


def power(x, n):
    result = (1, 0)
    while n:
        if n & 1:
            result = mul(result, x)
        x = mul(x, x)
        n //= 2
    return result


def field():
    assert fmpz(Q).is_prime() and Q % 64 == 63
    zeta = power((2, 1), (Q*Q-1)//64)
    assert power(zeta, 32) == (Q-1, 0)
    assert power(zeta, Q) == power(zeta, 63)
    table = {}
    for i in range(64):
        key = pow(5, i, 256)
        table[key] = table[256-key] = [power(zeta, (i << j) % 64) for j in range(6)]
    assert len(table) == 128
    stats = Counter()
    split_pair = 257*next(p for p in range(255, 20_000, 256) if fmpz(p).is_prime())
    for n in (*range(255, 2**17, 256), split_pair):
        low = [d for d in range(1, isqrt(n)+1, 2) if n % d == 0]
        high = [n//d for d in low]
        value = 1
        for j in range(6):
            real = sum(table[d % 256][j][0] for d in low)
            total = [sum(table[d % 256][j][k] for d in low+high) % Q for k in range(2)]
            assert total == [2*real % Q, 0]
            value = value*total[0] % Q
        parts = trial(n)
        prime = bool(fmpz(n).is_prime())
        assert prime == (list(parts.items()) == [(n, 1)])
        assert not prime or value == 64
        assert not value or all(p % 256 in (1, 255) or e % 2 == 0
                                for p, e in parts.items())
        if max(parts.values()) == 1:
            split = all(p % 256 in (1, 255) for p in parts)
            assert value == split*pow(64, len(parts), Q)
            stats["split composites"] += split and not prime
        stats["labels"] += 1
        stats["primes"] += prime
    assert stats["split composites"] and gcd(6, 31) == 1
    assert {pow(64, j, Q) for j in range(1, 32)} == {1 << j for j in range(31)}
    assert sum(pow(64, j, Q) for j in range(1, 32)) == Q
    print("field root, controls", zeta, dict(stats))


def greedy():
    stats = Counter()
    for mask in range(1 << 12):
        log_sizes = [j for j in range(12, 0, -1) if mask >> (j-1) & 1]
        if sum(log_sizes) <= 12:
            continue
        crossing = []
        for j in log_sizes:
            crossing.append(j)
            if sum(crossing) > 12:
                break
        if sum(crossing) > 21:
            assert len(crossing) == 2 and min(crossing) > 9
            stats["spill"] += 1
        if max(crossing) <= 6:
            assert 2*(sum(crossing)**2-sum(j*j for j in crossing)) >= 12**2
            stats["small"] += 1
        stats["crossings"] += 1
    assert stats["spill"] and stats["small"]
    print("descending products", dict(stats))


def words():
    # 1 for a prime, 2 or 4 for spurious marks, 0 for an empty slot.
    stats = Counter()
    for n in (1, 2, 4, 8):
        for labels in product((0, 1, 2), repeat=n):
            values = [2 << (i % 2) if t == 2 else t for i, t in enumerate(labels)]
            primes, extras = labels.count(1), labels.count(2)
            before = sum(labels[:j].count(2) for j in range(n) if labels[j] == 1)
            after = primes*extras-before
            lo, hi = 0, n
            while hi-lo > 1:
                middle = (hi+lo)//2
                if sum(values[lo:middle]) % 7:
                    hi = middle
                else:
                    lo = middle
            for tested, later in ((False, 0), (True, 0), (True, 1)):
                missed_root = tested and sum(values) % 7 == 0
                win = later if missed_root else int(labels[lo] == 1)
                base = later+(1-later)*(primes-comb(primes, 2))-later*extras
                bound = base-(1-later)*before
                assert win >= bound-(1-later)*after  # m-2=1 at m=3.
                stats["failures without after"] += win < bound
                stats["checks"] += 1
    assert stats["failures without after"]
    print("decision inequalities", dict(stats))


if __name__ == "__main__":
    estimates()
    field()
    greedy()
    words()

