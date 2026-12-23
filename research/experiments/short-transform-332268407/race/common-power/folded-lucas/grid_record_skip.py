"""Use modular minima to skip intervals of the signed divisor sum."""
from dataclasses import dataclass
from math import isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_character import chi3, decode, divisors, reciprocals
from grid_record_linear import S
from grid_seven_record import RECORD


def minimum(modulus, step, start, length):
    """Least of (start + i*step) modulo modulus for 0 <= i < length."""
    best = modulus
    while length:
        if 2*step > modulus:
            start = (start + (length-1)*step) % modulus
            step = modulus-step
        best = min(best, start)
        wraps = (start+(length-1)*step)//modulus
        if not wraps or not best:
            break
        start = (start-modulus) % step
        modulus, step = step, -modulus % step
        length = wraps
    return best


def below_limit(modulus, steps, starts, length, limit):
    """Batch the initial minimum test, retaining only undecided array entries."""
    accepted = np.zeros(len(steps), dtype=bool)
    indices = np.arange(len(steps))
    lengths = np.full_like(steps, length)
    moduli = np.full_like(steps, modulus)
    while len(indices):
        reverse = 2*steps > moduli
        starts = (starts+np.where(reverse, (lengths-1)*steps, 0)) % moduli
        steps = np.where(reverse, moduli-steps, steps)
        accepted[indices] = starts < limit
        wraps = (starts+(lengths-1)*steps)//moduli
        keep = (starts >= limit) & (wraps != 0)
        indices = indices[keep]
        lengths = wraps[keep]
        starts = (starts[keep]-moduli[keep]) % steps[keep]
        moduli, steps = steps[keep], -moduli[keep] % steps[keep]
    return accepted


@dataclass
class Stats:
    initial_rows: int = 0
    minima: int = 0
    hits: int = 0


def rectangles(p, bound, r, u, start, stats):
    """Emit candidate factor pairs at positive first quotient a."""
    top = (isqrt(1+bound*p*p)-r)//p
    slope = -u*u % p
    size = 1
    while size <= top:
        pending = [(size, min(2*size-1, top))]
        while pending:
            low, high = pending.pop()
            stats.minima += 1
            w = minimum(p, slope, (start+slope*low) % p, high-low+1)
            if size*w >= bound:
                continue
            a = (start-w)*r*r % p
            assert low <= a <= high
            yield a*p+r, w*p+u
            if a > low:
                pending.append((low, a-1))
            if a < high:
                pending.append((a+1, high))
        size *= 2


def candidates(p, bound, stats):
    """Visit each nonzero r once, using arrays only for the whole-row filter."""
    assert 1 <= bound < p < 1 << 30 and p > 3 and fmpz(p).is_prime()
    block = 1 << 16
    for first in range(1, p, block):
        residues = np.arange(first, min(first+block, p), dtype=np.int64)
        inverses = reciprocals(residues, p)
        carry = (residues*inverses-1)//p
        starts = -carry*inverses % p
        # When a=0 the second factor can exceed p². All its lifts are needed.
        initial = (carry+residues*starts)//p
        for index in np.flatnonzero(initial <= bound):
            r = int(residues[index])
            b0 = int(initial[index])
            for b in range(b0 or r, bound+1, r):
                yield r, (1+b*p*p)//r

        steps = -inverses*inverses % p
        keep = below_limit(p, steps, (starts+steps) % p, isqrt(bound), bound)
        stats.initial_rows += int(keep.sum())
        for index in np.flatnonzero(keep):
            yield from rectangles(p, bound, int(residues[index]), int(inverses[index]),
                                  int(starts[index]), stats)


def signed_sum(p, bound):
    """The list of pairs is retained here for an independent completeness check."""
    stats = Stats()
    counts = [0]*(bound+1)
    pairs = []
    for d, e in candidates(p, bound, stats):
        b, rem = divmod(d*e-1, p*p)
        assert rem == 0 and 0 < b <= 4*bound
        stats.hits += 1
        if d < e and b <= bound and b % 6 == 4:
            pairs.append((b, d, e))
            counts[b] -= 36*chi3(d)*(d*d-e*e)
    return counts, sorted(pairs), stats


def controls(p, bound):
    started = process_time()
    counts, pairs, stats = signed_sum(p, bound)
    elapsed = process_time()-started
    direct = []
    primes = []
    labels = range(4, bound+1, 6)
    for j, b in enumerate(labels):
        n = 1+b*p*p
        factors = [(int(q), power) for q, power in fmpz(n).factor()]
        ds = sorted(divisors(factors))
        direct.extend((b, d, n//d) for d in ds if d*d < n)
        assert counts[b] == -36*sum(chi3(d)*d*d for d in ds)
        if fmpz(n).is_prime():
            primes.append(j)
    assert direct == pairs
    print("P, bound, original endpoint, first pass rows retained, interval minima,"
          " raw hits, pairs, CPU seconds", p, bound, isqrt(1+bound*p*p),
          stats.initial_rows, stats.minima, stats.hits, len(pairs), round(elapsed, 4))
    if p == 2097211:
        precision = 1
        selected = [counts[b] % (p*p) for b in labels]
        word = decode(selected, p, precision)
        while word is None:
            precision *= 2
            word = decode(selected, p, precision)
        positions = [i for i in range(len(labels)) if word >> i & 1]
        assert positions == primes == [7, 21, 41, 48, 51, 53]
        print("Prime word, precision, positions", hex(word), precision, positions)


def minimum_checks():
    for modulus in range(2, 25):
        steps, starts = np.indices((modulus, modulus)).reshape(2, -1)
        brute = starts.copy()
        for length in range(1, modulus+1):
            brute = np.minimum(brute, (starts+(length-1)*steps) % modulus)
            value = [minimum(modulus, i, j, length)
                     for i in range(modulus) for j in range(modulus)]
            assert np.array_equal(brute, value)
            limit = 1+length//2
            assert np.array_equal(below_limit(modulus, steps, starts, length, limit),
                                  brute < limit)


def record_bounds():
    sieve = np.ones(1 << 20, dtype=bool)
    sieve[:2] = False
    for i in range(2, 1 << 10):
        if sieve[i]:
            sieve[i*i::i] = False
    small = int(sieve.sum())
    assert small == 82025
    b_bits = S+28
    for name, bits in (("Initial", 1+(3*b_bits+1)//2), ("Rectangles", b_bits+2)):
        n_bits = 2*RECORD+bits
        assert n_bits < 1 << 29
        limit = bits+small*29+(n_bits+19)//20
        print(name, "label bit bound and log2 hit ceiling", bits, limit)
        assert limit+100 < RECORD


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    minimum_checks()
    for prime, bound in ((43, 28), (127, 70), (65537, 500), (2097211, 362)):
        controls(prime, bound)
    record_bounds()
