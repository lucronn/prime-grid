"""One-sided CM masks, sharp count losses and a capped bit-query simulation."""

from collections import Counter
from fractions import Fraction as Q
from math import comb, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from proth_cm58 import principal_depth
from proth_cm58genus import B, N, split
from proth_diffusion_fareybalance import ball, charge, minorant
from proth_diffusion_fareyshell import odds


T = 1 << 26
ROWS = {8: (Q("1.96223"), Q("0.05322")), 16: (Q("0.72033"), Q("0.02743"))}
PLANS = ((8, 6), (8, 8), (8, 12), (16, 3), (16, 4), (16, 6), (16, 12))
LIMIT = 32
CAP = 2*N+40_000


def frontier():
    for f, r in PLANS:
        ratio, repeated = ROWS[f]
        beta = charge(r)
        slack = Q(7, 80)-beta*(Q(3, 2)*ratio+repeated)
        assert slack > 0
        print("Conductor, tries, extra expected, extra rate, missed-prime fraction",
              f, r, float(slack/beta), float(slack/(beta*N)), float(slack))
        # The full line segment is feasible by mixing these two witnesses.
        for loss in (0, slack):
            missed = Q(3, 2)*loss
            counts = [Q(33, 80)-missed/3, missed, Q(21, 80)-missed, Q(26, 80)+missed/3]
            assert sum(counts) == 1 and min(counts) >= 0
            assert sum(h*p for h, p in enumerate(counts)) == Q(3, 2)
            assert sum(h*(h-1)*p for h, p in enumerate(counts)) == Q(99, 40)
            false = 3*r-2
            mass = (Q(7, 80)-loss)/(beta*false)
            assert 0 <= mass <= counts[2]
            prob = counts[2]+counts[3]-mass*Q(comb(false, r), comb(false+2, r))
            assert prob == Q(1, 2)
        for h in range(1, 8):
            for missed in range(1, h+1):
                assert minorant(h)-minorant(h-missed) <= Q(2*missed, 3)


def split_repeats(octaves=3, bin_bits=6):
    """Bound split-prime squares by odd-only sieve segments and a wheel tail."""
    bound = B << octaves
    sieve = odds(isqrt(bound)+2)
    primes = [2*i+1 for i in range(1, len(sieve)) if sieve[i]]
    classes = [j for j in range(116) if split(2*j+1)]
    assert len(classes) == 56
    prefix = Q(0)
    for b in range(24, 24+octaves):
        total = 0
        step = 1 << (b-bin_bits)
        for a in range(1 << b, 2 << b, step):
            block = bytearray([1])*(step//2)
            for p in primes:
                if p*p >= a+step:
                    break
                start = (-a//2-(p+1)//2) % p
                block[start::p] = bytes((len(block)-1-start)//p+1)
            hits = sum(block[(j-a//2) % 116::116].count(1) for j in classes)
            total += hits
            prefix += Q(2*T*hits, a*(a+1))
        print("Octave start, split primes, cumulative upper", 1 << b, total, float(prefix))
    wheel = (3, 5, 7, 11, 13, 17, 19, 23, 31, 37, 41, 43)
    density = Q(56, 232)*prod(Q(p-1, p) for p in wheel)
    discrepancy = 56 << len(wheel)
    tail = 2*T*Q(bound+1, bound)*(density/bound+Q(discrepancy, bound**2))
    print("Tail, total repeated upper", float(tail), float(prefix+tail))
    return prefix+tail


def plans(repeated):
    overrun = Q(1, 10**10)
    for f, r in PLANS:
        ratio = ROWS[f][0]
        beta = charge(r)
        # On a transcript that can have positive minorant, H <= 6 and beta F < 1.
        blind = 6+int(1/beta)
        draws = CAP-LIMIT*blind
        assert draws > 2*N
        assert (-arb(draws-2*N)**2/(2*draws)).exp() < ball(overrun)
        extra = Q(N, 1 << LIMIT)
        slack = Q(7, 80)-beta*(Q(3, 2)*ratio+repeated+extra)-overrun
        assert slack > 0
        budget = Q(31_535_000-(r+1)*2_300_000, CAP)
        print("Conductor, tries, blind cap, success floor, T4 s/bit",
              f, r, blind, float(Q(1, 2)+slack), float(budget))


def controls():
    rng = Random(58_003)
    S = (3073+6*366_261) << 16
    p, q = 541, 4_121_838_156_190_722_809
    assert 1+58*S*S == p*p*q and fmpz(p).is_prime() and fmpz(q).is_prime()
    assert principal_depth(p, S) == -1 and principal_depth(q, S) == 5
    assert all(fmpz(a).jacobi(p*p) == 1 for a in range(1, p))
    print("One invisible repeated example", 1+58*S*S, p, q)
    for k in (3, 4):
        stats = Counter()
        for i in range(512):
            S = (3073+6*i) << 16
            n = 1+58*S*S
            factors = [(int(p), e) for p, e in fmpz(n).factor()]
            assert prod(p**e for p, e in factors) == n
            prime = bool(fmpz(n).is_prime())
            assert prime == (pow(3, (n-1)//2, n) == n-1)
            bad = [(p, e) for p, e in factors if principal_depth(p, S) < k]
            modulus = prod(p**e for p, e in bad)
            visible = any(e % 2 for p, e in bad)
            assert not bad or not prime
            assert sum(e for p, e in bad) != 1
            if i == 38:
                assert modulus == 278_903*797_039 and n == modulus*12_210_857
                assert fmpz(3).jacobi(modulus) == 1
                assert fmpz(5).jacobi(n) == 1 and fmpz(5).jacobi(modulus) == -1
            if bad and not visible:
                stats["even-only"] += 1
            if prime:
                stats["prime"] += 1
            if not bad:
                stats["exact"] += 1
            if len(factors) == 2 and all(e == 1 for p, e in factors):
                assert not bad or modulus == n
                assert fmpz(3).jacobi(modulus) == (1 if not bad else -1)
                stats["semiprimes"] += 1
            for _ in range(LIMIT):
                a = rng.randrange(1, n)
                bit = 1
                for p, e in bad:
                    residue = pow(a, (p-1)//2, p)
                    bit *= (-1 if residue == p-1 else residue)**e
                assert bit == fmpz(a).jacobi(modulus)
                stats["queries"] += 1
                if visible:
                    stats["visible queries"] += 1
                if bit != 1:
                    assert not prime
                    break
            else:
                stats["retained"] += 1
                stats["visible retained"] += visible
        assert stats["retained"] == stats["exact"] and not stats["visible retained"]
        print("Conductor, counts", 1 << k, dict(stats))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    frontier()
    plans(split_repeats())
    controls()
    print("CPU", round(process_time()-start, 6))
