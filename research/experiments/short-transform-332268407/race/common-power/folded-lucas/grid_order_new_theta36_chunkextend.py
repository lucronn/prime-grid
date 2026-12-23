"""Continue the fixed smooth multiplier screen from 150 to 158 million."""
from collections import Counter
from hashlib import sha256
from itertools import product as choices
from math import gcd
from struct import pack
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_eisenstein_150m import remainders
from grid_eisenstein_slice import prime_range
from grid_eisenstein_wheel import product
from grid_order_new_theta36_chunks import LIMIT, SMOOTH, build_wheel
from grid_order_new_theta36_thinyield import SCALE, enclose, extend
from grid_parallel_smoothcount import prime_counts
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree


END = 158_000_000
EXPONENT = 36_539_381
EXPECTED = "caa1db86764b2d33d041fdc12108ac3d3825ae0f242485e881e6912609de8548"


def odd_root(p, residue):
    """Only one member of a nonzero pair ±b modulo odd p is odd in [1,p)."""
    q = pow(3, EXPONENT, p)*residue % p
    base = 2
    while True:
        omega = pow(base, (p-1)//3, p)
        if omega != 1:
            break
        base += 1
    root = (2*omega+1)*pow(6*q, -1, p) % p
    return root if root % 2 else p-root


def moments(count, primes):
    """Random antipodal roots, independent between split primes."""
    single = pair = usual = (SCALE, SCALE)
    for p in primes:
        single = extend(single, p-3, p-1)
        pair = extend(pair, p-5, p-1)
        usual = extend(usual, p-2, p)
    remaining = count*enclose(single)
    variance = remaining+count*(count-1)*enclose(pair)-remaining**2
    return count-remaining, variance, count*(1-enclose(usual))


def small_control():
    primes = (13, 19, 31)
    bs = (1, 7, 11)
    counts = []
    for roots in choices(*(range(1, p, 2) for p in primes)):
        counts.append(sum(b in roots for b in bs))
    mean, variance, _ = moments(len(bs), primes)
    assert (mean*len(counts)).contains(sum(counts))
    assert ((variance+mean**2)*len(counts)).contains(sum(k*k for k in counts))


def verify(r, primes, roots, hits):
    """Independently reduce the original norm formula at every trial prime."""
    residue = int(r % product(primes))
    reduced = remainder_tree(primes, fmpz(residue))
    radical = product([p for p in small_primes(SMOOTH) if p > 5])
    assert 7**9 <= LIMIT < 7**10
    checked = []
    for p, b, value in zip(primes, roots, reduced.tolist(), strict=True):
        assert 0 < b < p and b % 2
        coefficient = 4*value*value*pow(3, 2*EXPONENT+1, p)
        assert (1+coefficient*b*b) % p == 0
        if b <= LIMIT and gcd(b, 30) == 1 and pow(int(radical % b), 9, b) == 0:
            checked.append((p, b))
    assert checked == hits


def screen():
    start = process_time()
    r, common, count = build_wheel()
    assert count == 10_914_022 and common.bit_length() == 41_809
    assert r.bit_length() == 108_182_855
    built = process_time()
    trials = prime_range(LIMIT+1, END)
    primes = [p for p in trials if p % 3 == 1]
    residues = remainders(np.array(primes, dtype=np.uint32), r)
    roots = [odd_root(p, value) for p, value in zip(primes, residues.tolist(), strict=True)]
    hits = [(p, b) for p, b in zip(primes, roots, strict=True) if b <= LIMIT and common % b == 0]
    scanned = process_time()
    assert prime_counts(END)[END]-prime_counts(LIMIT)[LIMIT] == len(trials)
    assert LIMIT < trials[0] < trials[-1] <= END
    assert all(left < right for left, right in zip(trials, trials[1:]))
    assert all(fmpz(p).is_prime() for p in trials)
    verify(r, primes, roots, hits)
    verified = process_time()
    print("Prime counts, total and split", len(trials), len(primes))
    for cutoff in range(LIMIT+2_000_000, END+1, 2_000_000):
        selected = [(p, b) for p, b in hits if p <= cutoff]
        distinct = len({b for p, b in selected})
        mean, variance, usual = moments(count, [p for p in primes if p <= cutoff])
        print("Cutoff, strikes, unique, unresolved, usual, ± mean, SD, difference in SD",
              cutoff, len(selected), distinct, count-distinct, usual.str(13),
              mean.str(13), variance.sqrt().str(11), ((distinct-mean)/variance.sqrt()).str(10))
    repeats = Counter(b for p, b in hits)
    print("Hits per removed multiplier", dict(Counter(repeats.values())))
    print("First five (p,b)", hits[:5])
    digest = sha256()
    for p, b in hits:
        digest.update(pack("<II", p, b))
    assert digest.hexdigest() == EXPECTED
    print("Hit record SHA-256", digest.hexdigest())
    print("CPU seconds, wheel / scan / check / total",
          *(round(t, 3) for t in (built-start, scanned-built, verified-scanned, process_time()-start)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    small_control()
    screen()
