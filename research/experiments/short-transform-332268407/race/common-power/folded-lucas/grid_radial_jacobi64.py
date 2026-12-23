"""A common Jacobi series on the original walk, with a fixed-list error bound."""
from collections import Counter
from hashlib import sha256
from math import gcd, isqrt, prod
from random import Random, SystemRandom

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly

from grid_circle_certified import verify
from grid_radial_chi8_screen import saved_mask
from grid_radial_common import WHEEL, scales
from grid_radial_common_budget import BANDWIDTH, WIDTH, YEAR
from grid_radial_common_density import BATCHES, LIMIT
from grid_radial_eisenstein import read
from grid_radial_order_tree import HEIGHT
from grid_radial_screen import RESIDUES, choose_rows
from grid_radial_theta_batch import timed
from grid_radial_walk import ROW_DIGEST
from grid_strip_holdout import small_primes


def field(rng=None):
    """Draw a uniform prime on [2^63,2^64), independently of the fixed labels."""
    if rng is None:
        rng = SystemRandom()
    while True:
        candidate = (1 << 63) + 2*rng.getrandbits(62) + 1
        if fmpz(candidate).is_prime():
            return candidate


def multiplicity(b):
    """The four-square multiplier for a smooth offset b coprime to odd n."""
    odd = b//(b & -b)
    return (8 if b == odd else 24)*int(fmpz(odd).divisor_sigma(1))


def score(center, b, coefficient, modulus, shift=1):
    """At n=shift+center/b, supply [z^(center+shift*b)] theta^4 modulo modulus."""
    return (b*coefficient - multiplicity(b)*(center+(shift+1)*b)) % modulus


def saved_windows():
    words = saved_mask()
    values = np.array(scales(), dtype="<u8")
    assert len(values) == len(words) == WIDTH and int(words.max()) < 1 << BATCHES
    assert sha256(RESIDUES.read_bytes()).hexdigest() == ROW_DIGEST
    rows = choose_rows()
    assert len(set(rows)) == BATCHES == 62
    # b divides W, and every prime of W is absent from each surviving n.
    for p in small_primes(LIMIT):
        residues = [int(u % p) for u in rows]
        bad = [sum(1 << i for i, u in enumerate(residues) if (1+u*a) % p == 0)
               for a in range(p)]
        assert not (words & np.array(bad, dtype="<u8")[values % p]).any()
    assert WHEEL.bit_length() == 96 and WHEEL % 128 == 64
    for prime, exponent in fmpz(WHEEL).factor():
        if prime > 2:
            assert (prime**exponent).divisor_sigma(1) <= 68
    counts = np.bitwise_count(words)
    live = int(counts.sum())
    odd_offsets = int(counts[values % 64 == 0].sum())
    assert (np.count_nonzero(words), live, odd_offsets) == (920_365, 8_979_609, 693_685)
    lengths = []
    for row in range(BATCHES):
        indices = np.flatnonzero(words & (1 << row))
        low = WHEEL//int(values[indices[-1]])
        high = WHEEL//int(values[indices[0]])
        lengths.append(high-low+1)
    assert sum(lengths) == 1_268_830_230_141_364_322_489_745_162_152
    print("Centers, positions, odd b, even b", len(lengths), live, odd_offsets, live-odd_offsets)
    print("Dense cells and 64-bit output years", sum(lengths), 8*sum(lengths)/(BANDWIDTH*YEAR))
    return live


def risk(live):
    """One fixed field for all labels in a pass. Fresh fields across passes."""
    log2 = arb(2).log()
    assert HEIGHT == 332_192_854 and 1+HEIGHT*log2 < 2**28
    divisors = (HEIGHT+28-1)//63
    assert divisors == 5_272_902
    # Sum the 32 modulus-120 theta estimates over the dyadic interval.
    assert 2**63 > 8*10**9 and 1-96/(840*63*log2) > arb("0.99")
    pool = arb("0.99")*2**63/(64*log2)
    assert pool > 205_835_124_482_279_363
    one = divisors/pool
    assert one < arb("2.562e-11")
    assert live*one < arb("0.000230032") and live*one**2 < arb("5.893e-15")
    print("Dyadic prime count lower, per-position risk upper", pool, one)
    for count in (live, BATCHES*WIDTH):
        print("Positions, one-field and two-field risk upper", count, count*one, count*one**2)
    # Charge every address to cover the possibility of a different screen count.
    lower = arb("0.5026807781")-2*arb(2)**-492
    assert lower-BATCHES*WIDTH*one > arb("0.50121868")
    assert lower-BATCHES*WIDTH*one**2 > arb("0.50268077809")


def proper_sum(n):
    """Independent positive divisor sum excluding 1 and n, including square roots once."""
    result = 0
    for d in range(2, isqrt(n)+1):
        if n % d == 0:
            result += d
            if d*d != n:
                result += n//d
    return result


def theta_four(limit, modulus):
    terms = [0]*(limit+1)
    terms[0] = 1
    for j in range(1, isqrt(limit)+1):
        terms[j*j] = 2
    return (nmod_poly(terms, modulus)**4).truncate(limit+1)


def controls():
    q, wheel = 47, 120
    # Use the earlier 170-position principal-character control.
    labels = [(2*q*k*wheel, wheel//a, 1+2*q*k*a)
              for k in range(5, 19) for a in range(1, wheel+1)
              if wheel % a == 0 and gcd(1+2*q*k*a, wheel) == 1]
    ceiling = max(t+b for t, b, _ in labels)
    assert ceiling == 203_160 and len(labels) == 170
    samples = [n for _, _, n in labels]
    assert len(set(samples)) == 95
    exact = [proper_sum(n) for n in samples]
    primes, prime_ms = timed(lambda: [bool(fmpz(n).is_prime()) for n in samples], passes=40)
    assert sum(primes) == 72 and all((d == 0) == p for d, p in zip(exact, primes, strict=True))
    assert all(n < q**3 for n, prime in zip(samples, primes, strict=True) if prime)
    rng = Random(733963)
    fields = [field(rng), field(rng)]
    assert len(set(fields)) == 2
    for r in fields:
        def evaluate():
            series = theta_four(ceiling, r)
            return [score(t, b, int(series[t+b]), r) for t, b, n in labels]

        values, ms = timed(evaluate, repeats=3)
        assert values == [b*multiplicity(b)*d % r
                          for (_, b, _), d in zip(labels, exact, strict=True)]
        assert [v == 0 for v in values] == primes
        assert [not v and verify(n, (q,), 2) for v, n in zip(values, samples, strict=True)] == primes
        kinds = Counter()
        for start in range(0, len(values), 3):
            subset = list(enumerate(values[start:start+3], start))
            hits = [i for i, value in subset if not value]
            kind, rank = read(subset, r)
            assert kind == ("empty" if not hits else "single" if len(hits) == 1 else "multiple")
            assert rank == (hits[0] if len(hits) == 1 else None)
            kinds[kind] += 1
        assert len(kinds) == 3
        print("Field, theta evaluation ms, FLINT primality ms, locator", r, ms, prime_ms, dict(kinds))
    print("Positions, distinct, prime occurrences", len(samples), len(set(samples)), sum(primes))
    series = theta_four(ceiling, fields[0])
    checks = 0
    for shift in (-1, 3, 5):
        for center, b, original in labels:
            n = original+shift-1
            if gcd(n, b) > 1 or b*n > ceiling:
                continue
            value = score(center, b, int(series[b*n]), fields[0], shift)
            assert value == b*multiplicity(b)*proper_sum(n) % fields[0]
            checks += 1
    assert checks == 359
    print("Additional shift checks", checks)


def collision():
    """A 64-bit prime can be bad, even for a label eligible for the order test."""
    factors = (2**31-1, 2**19-1)
    q = prod(factors)
    r = 1+8220*q
    n = r*r
    assert r.bit_length() == 64 and all(fmpz(p).is_prime() for p in (*factors, r))
    assert n < q**3 and (n-1) % (2*q) == 0 and gcd(n, WHEEL) == 1
    assert not fmpz(n).is_prime() and not verify(n, factors, 2)
    b = WHEEL
    center = (n-1)*b
    # R4(b*r^2) = R4(b)*(1+r+r^2), from the known shape of n.
    coefficient = multiplicity(b)*(n+r+1)
    other = field(Random(40538))
    assert other != r and score(center, b, coefficient, r) == 0
    assert score(center % other, b, coefficient % other, other) != 0
    print("Square collision at field, rejected at field", r, other)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to check the replay")
    ctx.threads = 1
    ctx.prec = 160
    risk(saved_windows())
    controls()
    collision()
