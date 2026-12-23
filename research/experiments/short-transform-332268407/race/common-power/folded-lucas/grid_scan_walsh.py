"""Bound adaptive parity ranking and check its sieve expansions at small scale."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import factorial, gcd, lcm, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_circle_certified import verify
from grid_flat_transfer import BITS, LEAVES, N, UPPER, mertens, rates
from grid_strip_holdout import small_primes

RANK = 16_384
CASES = (("Proth", 166_096_403, 38_400_000, 177_898),
         ("step", 221_243_945, 51_100_000, 236_734))


def bounds():
    two = arb(2)
    log2 = two.log()
    pi = arb.pi()
    primes = tuple(small_primes(719))[1:]
    wheel = prod(primes)
    phi = prod(p-1 for p in primes)
    assert wheel.bit_length() == 989 and phi < wheel
    assert N*log2 > 100_000_000*arb(10).log()
    assert (N+1)*log2 < 100_000_001*arb(10).log()
    assert N == 166_096_406 + 166_096_404
    assert N-1-UPPER == 221_243_945 and 3*(BITS-1)*LEAVES > N+44
    assert 2*LEAVES/(two**(BITS-1)-1) < two**-492
    small_cost = sum((arb(3).log()-arb(p).log()/5)/log2 for p in primes if p < 243)
    near_half = prod((pi*63/(128*2**i)).cos() for i in range(1, 6))
    moderate = (pi/8).cos()**6
    assert near_half < two**arb("-0.6") and moderate < two**arb("-0.6")
    assert 1+4*pi < 14 and small_cost < 18
    assert 2*arb(41_500_000)/20 > arb(1).exp()*two**20
    assert arb(3).log()/log2 < arb("1.6")
    sieve = mertens(84*log2, 1)
    assert (sieve/2).log() < 4
    tail = arb(4)**128/factorial(128)
    assert tail < two**-460
    print("Wheel bits, small-prime cost, two contractions", wheel.bit_length(),
          small_cost, near_half, moderate)

    for name, bits, level, least in CASES:
        last = 2*level+1024
        assert 4*41_500_000 < bits and 127*84 < 2*level and last < 2**27
        assert mertens(2*level*log2, 1)**3 < two**81
        common = RANK + 81 + 27 + 4
        early = common+18+arb("0.8")+35-2*(arb("0.48")*bits).sqrt()
        late = common+1+arb("1.08")*last-bits//2
        assert early < -1301 and late < -1301
        # Both probabilities below are scaled by phi(K), before division.
        err = two**-1300*phi
        step_ratio = 1 if name == "Proth" else 1+two**-492
        prime = 2*step_ratio/(level*log2)+err
        survival = 2/sieve-tail*phi/wheel-err
        cap = prime/survival
        assert 1-(1-cap)**(least-1) < arb("0.5") < 1-(1-cap)**least
        print(name, "log2 errors, probability ceiling, percent in 14, necessary tests",
              early, late, cap, 100*(1-(1-cap)**14), least)
        if name == "step":
            ratio = cap/rates(84, False)[0]
            assert ratio < arb("6.51")
            print("Ratio to screened lower bound on good steps", ratio)


def response(numerators, denominators, length, mask):
    """Normalized Fourier response to a fixed binary parity mask."""
    value = np.ones(len(numerators), dtype=complex)
    a = numerators
    for j in range(length):
        phase = np.exp((2j*np.pi)*a/denominators)
        value *= (1-phase if mask >> j & 1 else 1+phase)/2
        a = (2*a) % denominators
    return value


def shells():
    count = 0
    for k in range(2, 9):
        points = [(a, g) for g in range(2**(k-1)+1, 2**k, 2)
                  for a in range(1, g) if gcd(a, g) == 1]
        a, g = np.array(points).T
        count += len(points)
        # Maximize each factor separately as a check on the uniform bound.
        best = np.ones(len(points))
        b = a
        for _ in range(k+40):
            b = 2*b % g
            best *= np.cos((np.pi/2)*np.minimum(b, g-b)/g)
        assert best.max() < 2**-0.6
        for length in (k, 2*k):
            masks = [0, 1, (1 << length)-1, (1 << length)//3]
            for i, mask in enumerate(masks):
                left = response(a, g, length, mask)
                right = response((a << length) % g, g, length, masks[i-1])
                bound = 2**(2*k-length)+4*np.pi
                assert np.sum(abs(left)**2) < bound
                assert np.sum(abs(left*right)) < bound
    print("Reduced frequencies, both block lengths", count)


def sieve_weights():
    """Exact Selberg square at 17 and odd Bonferroni truncation at three."""
    primes = (5, 7, 11, 13, 17)
    mass = 1+sum(Fraction(1, p-1) for p in primes)
    weights = {1: Fraction(1), **{p: -Fraction(p, p-1)/mass for p in primes}}
    upper = defaultdict(Fraction)
    for d, e in product(weights, repeat=2):
        upper[lcm(d, e)] += weights[d]*weights[e]
    assert sum(c/d for d, c in upper.items()) == 1/mass
    lower = {prod(t): (-1)**size for size in range(4) for t in combinations(primes, size)}
    return upper, lower, prod(primes)


def leaves(bits):
    """The second and third parity masks depend on the preceding answers."""
    for a, b, c in product((0, 1), repeat=3):
        queries = [(0x319B, a), (0x2A64 ^ (a*0x1188), b),
                   (0x1C83 ^ (b*0x0600), c)]
        signs = {0: 1}
        for mask, answer in queries:
            signs.update({w ^ mask: s*(-1)**answer for w, s in signs.items()})
        assert len(signs) == 8
        members = [u for u in range(1 << bits)
                   if all((u & m).bit_count() % 2 == v for m, v in queries)]
        assert len(members) == 1 << (bits-3)
        yield signs, members


def reduced():
    # On both grids n=2 mod 3. This makes 3 a nonsquare for a prime Proth label.
    bits = 14
    size = 1 << bits
    factors = (257, 263)
    q = prod(factors)
    x = 2**32
    grids = (("Proth", 1+(2**15+1)*2**17, 2**18),
             ("step", 1+2*q*((x-1)//(2*q)+1), 2*q))
    upper, lower, screen = sieve_weights()
    partitions = list(leaves(bits))
    masks = sorted(set().union(*(set(s) for s, _ in partitions)))
    for name, start, step in grids:
        assert x < start < start+step*(size-1) < 2*x < q**3
        checked = hits = survivors = total = 0
        error = 0.
        labels = [start+step*u for u in range(size)]
        prime = [bool(fmpz(n).is_prime()) for n in labels]
        for n, flag in zip(labels, prime, strict=True):
            if n % 3 != 2:
                continue
            if name == "Proth":
                certified = pow(3, n//2, n) == n-1
            else:
                certified = any(verify(n, factors, b) for b in range(2, 9))
            assert flag == certified
            checked += 1
        terms = {}
        for d in sorted(upper.keys() | lower.keys()):
            modulus = 3*d
            residue = (d*(2*pow(d, -1, 3) % 3)-start)*pow(step, -1, modulus) % modulus
            a = np.arange(modulus)
            shift = np.exp((-2j*np.pi)*((a*residue) % modulus)/modulus)
            terms[d] = {w: np.mean(shift*response(a, modulus, bits, w)) for w in masks}
        for signs, members in partitions:
            eligible = [u for u in members if labels[u] % 3 == 2]
            exact = {}
            for d, row in terms.items():
                direct = sum(labels[u] % d == 0 for u in eligible)
                estimate = sum(s*row[w] for w, s in signs.items())
                exact[d] = Fraction(direct, len(members))
                error = max(error, abs(estimate-float(exact[d])))
                total += 1
            active = sum(gcd(labels[u], screen) == 1 for u in eligible)
            count = sum(prime[u] for u in eligible)
            high = sum(c*exact[d] for d, c in upper.items())
            low = sum(c*exact[d] for d, c in lower.items())
            assert 0 < low <= Fraction(active, len(members)) <= high
            assert Fraction(count, active) <= high/low
            hits += count
            survivors += active
        assert error < 1e-12
        print(name, "proof comparisons, survivors, primes, Fourier checks, max error",
              checked, survivors, hits, total, error)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 180
    ctx.threads = 1
    started = process_time()
    bounds()
    shells()
    reduced()
    print("CPU seconds", process_time()-started)
