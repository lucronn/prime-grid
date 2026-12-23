"""Finite-panel test of three conjugate Gaussian reductions at quarter power."""

from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from math import ceil, gcd
from time import process_time

import gmpy2 as mp
import numpy as np

import gfn_core_rank as core
import gfn_tail_grid as shifted
from gfn_discovery_carry_signs import TOTALS, odd_parts
from gfn_quartic_triples import quartic
from gfn_symmetric_grid import digest


SEED = 0x92995A2933EEE1E65E2D4E0A2290BB9B
NONUNIT = 64
Y = Fraction(1, 375)


def norm_word(base, power):
    """Score a literal-3 prefix by Gaussian reciprocity without checking the label."""
    m = base**(power//2)
    p = m*m+1
    odd = base//(base & -base)
    exponent = (p-1)//(2*odd**2)
    length = exponent.bit_length()-1
    prefix = exponent >> (length-(length+3)//4)
    assert prefix > 7
    residue = int(mp.powmod(3, prefix >> 3, p))
    word = 0
    for position in range(4):
        if position:
            bit = (prefix >> (3-position)) & 1
            residue = (1+2*bit)*residue**2 % p
        h = (residue+p//2)//p
        k = (m*residue+p//2)//p
        a, b = residue-h-m*k, k-m*h
        norm = a*a+b*b
        assert 0 < 2*norm < p and (a+m*b) % p == residue
        sign = mp.jacobi(norm, p)
        if sign == 0:
            assert 1 < gcd(norm, p) < p
            return NONUNIT
        if position == 0:
            # Only the low bit of the first character survives squaring.
            previous = int(sign < 0)
            continue
        phase = quartic(norm, m)
        assert phase >= 0 and (-1)**phase == sign
        # Jacobi(3,P) = -1 since P = 5 mod 12.
        symbol = (phase-2*previous-2*bit) % 4
        word |= symbol << (2*(position-1))
        previous = phase
    return word


def prime_word(base, power):
    """Independent field calculation on an already certified prime."""
    m = mp.mpz(base)**(power//2)
    p = m*m+1
    exponent = (p-1)//(2*(base >> mp.bit_scan1(base))**2)
    length = exponent.bit_length()-1
    prefix = exponent >> (length-(length+3)//4)
    roots = (1, m, p-1, p-m)
    fourth = (p-1)//4
    three = roots.index(mp.powmod(3, fourth, p))
    assert three % 2 == 1
    phases = []
    for stop in (3, 2, 1, 0):
        x = mp.powmod(3, prefix >> stop, p)
        if x > p//2:
            x -= p
        # Round x/M with exact ties toward zero. This equals round(M*x/P).
        b = mp.sign(x)*((abs(x)+m//2-1)//m)
        conjugate = x-2*m*b
        phases.append(roots.index(mp.powmod(conjugate, fourth, p)))
    word = 0
    for j in range(3):
        bit = int(prefix[2-j])
        digit = (phases[j+1]-2*phases[j]-three*bit) % 4
        word += digit*4**j
    return word


def prepare():
    with redirect_stdout(None):
        core8 = core.prepare(3, core.populations()[1], 0)
        shifted16 = shifted.prepare(4, shifted.populations()[2], 0)
    values = np.concatenate((core8.values, shifted16.values))
    assert len(np.unique(odd_parts(values))) == len(values)
    return core8, shifted16


def measure(panel, shift, draws, rng):
    power = 1 << panel.j
    n = len(panel.values)
    assert n == TOTALS[power][0]
    indices = rng.integers(0, n, size=draws, dtype="<i8")
    values = panel.values.tolist()
    start = process_time()
    sampled = np.fromiter((norm_word(values[i] << shift, power) for i in indices),
                          dtype=np.uint8, count=draws)
    print("Power, samples, CPU seconds, index/word SHA256", power, draws,
          process_time()-start, sha256(indices).hexdigest(), sha256(sampled).hexdigest())
    start = process_time()
    flags, costs = core.classify(panel, shift)
    hits = int(flags.sum())
    assert (n, hits) == TOTALS[power]
    print("Rows, primes, extra sieve removals, prime SHA256", n, hits,
          np.count_nonzero(~panel.deeper), digest(panel.values[flags]))
    print("Proof / replay CPU seconds, total", costs.sum(axis=0)/1e9, process_time()-start)
    start = process_time()
    words = np.full(n, -1, dtype=np.int16)
    words[flags] = np.fromiter((prime_word(d << shift, power)
                                for d in panel.values[flags].tolist()),
                               dtype=np.uint8, count=hits)
    check = flags[indices]
    assert check.any() and np.array_equal(words[indices[check]], sampled[check])
    print("Euler check CPU seconds, sampled prime agreements, SHA256",
          process_time()-start, int(check.sum()), sha256(words[flags].astype('u1')).hexdigest())
    positive = np.bincount(words[flags], minlength=NONUNIT+1).tolist()
    counts = np.bincount(sampled, minlength=NONUNIT+1).tolist()
    assert positive[NONUNIT] == 0 and sum(counts) == draws and sum(positive) == hits
    print("Prime word minima, maxima", min(positive[:-1]), max(positive[:-1]))
    print("Prime histogram", positive)
    print("Sample histogram", counts)
    return n, positive, counts


def log_upper(x):
    """Bound -log(1-x) by a truncated series and its geometric tail."""
    assert 0 < x < 1
    return sum(x**k/k for k in range(1, 11))+x**11/(11*(1-x))


def score_bound(samples, rare):
    terms = [Fraction(0)]*(NONUNIT+1)
    total = 0
    for n, positive, counts in samples:
        hits, draws = sum(positive), sum(counts)
        total += draws
        c = Fraction(75*n, n-hits) if rare else Fraction(75)
        d = 99+c*hits/n if rare else 99
        weight = log_upper(Y*c)
        for j, (count, primes) in enumerate(zip(counts, positive, strict=True)):
            terms[j] += weight*count-Y*draws*d*primes/hits
    # log(2000) < log(2048) = 11 log(2), evaluated with an upper series.
    numerator = 11*log_upper(Fraction(1, 2))+sum(max(0, t) for t in terms)
    ceiling = numerator/(Y*total)
    print("Composite sensitivity" if rare else "All jobs",
          "positive sample contributions, score bound rounded up",
          sum(t > 0 for t in terms), ceil(ceiling*10**9)/10**9)
    return ceiling


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    first, second = prepare()
    print("Disjoint preparations, CPU seconds", process_time()-start)
    rng = np.random.Generator(np.random.PCG64(SEED))
    samples = (measure(first, 1, 6144, rng), measure(second, 4, 2048, rng))
    ordinary = score_bound(samples, False)
    rare = score_bound(samples, True)
    print("Every regular word has a prime on each panel",
          all(min(positive[:-1]) > 0 for _, positive, _ in samples))
    print("Both upper bounds below one", max(ordinary, rare) < 1)


if __name__ == "__main__":
    main()

