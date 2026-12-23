"""Trial-factor arithmetic and candidate counts for X_p/2 with X_p + sqrt(3)Y_p = (2+sqrt(3))^p."""

from hashlib import sha256
from math import isqrt, log
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from principal_window import prime_table

FIRST = 174_841_209
LAST = 249_999_999
SIZE = (LAST-FIRST)//2 + 1
BLOCK = 1 << 20
P, Q1, Q2, CUBE1, CUBE2, TWO, SHIFT = [1 << j for j in range(7)]


def digits():
    ctx.prec = 128
    rate = (2+arb(3).sqrt()).log()/arb(10).log()
    def count(p):
        value = p*rate-arb(4).log()/arb(10).log()
        assert value.floor() == (value+arb(2)**-1000).floor()
        return int(value.floor().unique_fmpz()) + 1
    assert count(FIRST-2) < 100_000_000 <= count(FIRST)
    print("decimal digits previous odd, first, last", count(FIRST-2), count(FIRST), count(LAST))
    return float(rate)*log(10)


def pairs():
    """Mark primes p and q_b=12bp+1 for b in {1,2}. The three ranges exceed sqrt(max q)."""
    data = np.full(SIZE, P | Q1 | Q2, dtype=np.uint8)
    for prime in prime_table(isqrt(24*LAST+1)):
        for base, step, bit in ((FIRST, 2, P), (12*FIRST+1, 24, Q1), (24*FIRST+1, 48, Q2)):
            if step % prime:
                start = -base*pow(step, -1, prime) % prime
                data[start::prime] &= 255-bit
    return data


def form(data, multiplier, d, bit):
    """Mark exactly the q=x²+d y² in one progression with x,y positive."""
    step = 2*multiplier
    lower = multiplier*FIRST+1
    upper = multiplier*LAST+1
    squares = np.arange(1, isqrt(upper)+1, dtype=np.int64)**2
    classes = [squares[squares % step == r] for r in range(step)]
    rows = 0
    for y in range(1, isqrt(upper//d)+1):
        offset = d*y*y
        xs = classes[(lower-offset) % step]
        if len(xs):
            lo, hi = np.searchsorted(xs, [lower-offset, upper-offset+1])
            indices = (xs[lo:hi] + (offset-lower))//step
            data[indices] |= bit
            rows += len(indices)
    return rows


def direct(p, multiplier):
    """Evaluate traces V_p = epsilon^p+epsilon^(-p) mod q by a centered ladder."""
    q = p*multiplier + 1
    radius = 24*LAST//2
    assert p.dtype == np.int64 and radius**2+radius+4 < 1 << 63
    def centered(x):
        return (x + q//2) % q - q//2
    left = np.full_like(q, 2)
    right = np.full_like(q, 4)
    for pos in reversed(range(LAST.bit_length())):
        odd = (p >> pos) & 1
        middle = centered(left*right-4)
        term = np.where(odd, right, left)
        even = centered(term*term-2)
        left = np.where(odd, middle, even)
        right = np.where(odd, even, middle)
    return left == 0


def power(p, q):
    """Independent powering of 2+sqrt(3) in the quadratic algebra."""
    x, y = 1, 0
    for bit in bin(p)[2:]:
        x, y = (x*x+3*y*y) % q, 2*x*y % q
        if bit == "1":
            x, y = (2*x+3*y) % q, (x+2*y) % q
    return x == 0


def simple_controls():
    x, y = 1, 0
    small_primes = set(prime_table(317))
    for p in range(1, 318):
        x, y = 2*x+3*y, x+2*y
        if p not in small_primes or p < 5:
            continue
        n = x//2
        assert x == 2*n and x*x-3*y*y == 1
        for b in (1, 2):
            q = 12*b*p+1
            if fmpz(q).is_prime():
                assert power(p, q) == (n % q == 0)
        if p <= 47:
            for q, _ in fmpz(n).factor():
                assert (int(q)-1) % (12*p) == 0


def run():
    rate = digits()
    simple_controls()
    start = process_time()
    data = pairs()
    setup = process_time()
    print("form rows", [form(data, *spec) for spec in
                         ((12, 81, CUBE1), (24, 81, CUBE2), (24, 64, TWO), (24, 96, SHIFT))])
    after_forms = process_time()
    raw = remaining = overlap = 0
    pair_counts = [0, 0]
    hits = [0, 0]
    examples = [[], []]
    sieve_check = 0
    digests = [sha256(), sha256(), sha256()]
    model_log = 0.0
    power_cpu = verification = 0.0
    for base in range(0, SIZE, BLOCK):
        block = data[base:base+BLOCK]
        active = (block & P) != 0
        raw += int(active.sum())
        found = np.zeros_like(active)
        for j, (multiplier, qbit, cbit) in enumerate(((12, Q1, CUBE1), (24, Q2, CUBE2))):
            index = np.flatnonzero(active & ((block & qbit) != 0))
            p = FIRST+2*(base+index)
            records = block[index]
            by_form = (records & cbit) != 0
            if j:
                by_form &= ((records & TWO) != 0) ^ ((records & SHIFT) != 0)
            stamp = process_time()
            assert np.array_equal(by_form, direct(p, multiplier))
            power_cpu += process_time()-stamp
            removed = p[by_form]
            pair_counts[j] += len(p)
            hits[j] += len(removed)
            overlap += int(found[index[by_form]].sum())
            found[index[by_form]] = True
            digests[j].update(removed.astype("<u4").tobytes())
            if len(examples[j]) < 3:
                examples[j].extend((int(u), int(multiplier*u+1)) for u in removed[:3])
            stamp = process_time()
            for u, bit in zip(p[::53], by_form[::53], strict=True):
                u = int(u)
                q = multiplier*u+1
                assert fmpz(q).is_prime() and fmpz(u).is_prime() and power(u, q) == bit
                sieve_check += 1
            verification += process_time()-stamp
        keep = FIRST+2*(base+np.flatnonzero(active & ~found))
        remaining += len(keep)
        digests[2].update(keep.astype("<u4").tobytes())
        # Modeling only, one independent survivor for each p, all factors below 36p excluded.
        probability = np.exp(np.euler_gamma)*np.log(36.0*keep)/(rate*keep-log(4))
        model_log += float(np.log1p(-probability).sum())
    assert raw-sum(hits)+overlap == remaining
    assert (raw, pair_counts, hits, overlap, remaining) == (
        3_920_937, [478_376, 463_635], [159_401, 77_024], 2549, 3_687_061)
    assert digests[2].hexdigest() == "4d9230619ee04b0e27a037217c87a43e7aff2fe80de683b655869359f62816ab"
    print("prime labels, prime pairs, hits, overlap, remaining", raw, pair_counts, hits,
          overlap, remaining)
    print("earliest examples", examples)
    print("independent quadratic-ring checks", sieve_check)
    print("SHA-256", [digest.hexdigest() for digest in digests])
    print("modeled probability one or more, equal odds tests to half",
          -np.expm1(model_log), np.ceil(-log(2)*remaining/model_log))
    print("CPU seconds pair sieve, forms, centered ladder, cross-check, total",
          *(round(s, 4) for s in (setup-start, after_forms-setup, power_cpu,
                                  verification, process_time()-start)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the arithmetic")
    run()
