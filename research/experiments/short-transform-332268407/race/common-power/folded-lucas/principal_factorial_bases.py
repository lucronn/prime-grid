"""Pick the first Jacobi-negative base or factor for each primorial Proth label."""

from hashlib import sha256
from math import isqrt, prod
from time import process_time

from flint import fmpz
import numpy as np

T = 1 << 20
M = 330681884
W = 70936013046169336050681696000
COUNT = 8847360
BLOCK = 1 << 17
FACTOR_FLAG = 128
FACTORS = sorted((int(q), int(e)) for q, e in fmpz(W).factor())


def bases_above_cutoff():
    bases = []
    q = T+1
    while len(bases) < 40:
        if fmpz(q).is_prime():
            bases.append(q)
        q += 2
    return bases


def divisor_list(factors):
    """Expand labels with the smallest-prime exponent running fastest."""
    items = [1]
    for q, e in factors:
        items = [v*q**i for i in range(e+1) for v in items]
    return np.array(items, dtype=np.int64)


def prepare(q, primorial, low, high):
    """Store Legendre signs and two short lists whose products give n-1."""
    signs = np.full(q, -1, dtype=np.int8)
    signs[0] = 0
    roots = np.arange(1, (q+1)//2, dtype=np.int64)
    roots *= roots
    roots %= q
    signs[roots] = 1
    coefficient = pow(2, M, q)*int(primorial % q) % q
    return signs, ((low % q)*coefficient) % q, high % q


def select(bases):
    """Codes 1..40 denote a negative sign. Bit seven marks a zero instead."""
    primorial = fmpz.primorial_ui(T)//2
    assert primorial.bit_length() == 1510927
    low = divisor_list(FACTORS[:7])
    high = divisor_list(FACTORS[7:])
    width = len(low)
    assert width == 4320 and width*len(high) == COUNT
    assert int(low[-1])*int(high[-1]) == W
    assert max(bases)**2 < 2**63
    tables = {}
    codes = np.zeros(COUNT, dtype=np.uint8)
    for start in range(0, COUNT, BLOCK):
        pending = np.arange(start, min(start+BLOCK, COUNT), dtype=np.int64)
        for index, q in enumerate(bases, 1):
            if not pending.size:
                break
            if q not in tables:
                tables[q] = prepare(q, primorial, low, high)
            signs, left, right = tables[q]
            residues = (1+left[pending % width]*right[pending//width]) % q
            outcomes = signs[residues]
            codes[pending[outcomes < 0]] = index
            codes[pending[outcomes == 0]] = index | FACTOR_FLAG
            pending = pending[outcomes > 0]
        assert not pending.size
    return codes


def divisor(label):
    """Independent scalar decoding for the verification pass."""
    h = 1
    for q, e in FACTORS:
        label, digit = divmod(label, e+1)
        h *= q**digit
    assert label == 0
    return h


def verify(bases, codes):
    """Recheck all chosen signs and earlier positives with a different split."""
    limit = bases[-1]
    prime = bytearray([1])*(limit+1)
    prime[:2] = bytes(2)
    for q in range(2, isqrt(limit)+1):
        if prime[q]:
            prime[q*q::q] = bytes(len(prime[q*q::q]))
    assert bases == [q for q in range(T+1, limit+1) if prime[q]]
    odd_primes = [q for q in range(3, T+1, 2) if prime[q]]
    width = prod(e+1 for _, e in FACTORS[:9])
    low = np.array([divisor(i) for i in range(width)], dtype=np.int64)
    high = np.array([divisor(i) for i in range(0, COUNT, width)], dtype=np.int64)
    assert width == 17280 and width*len(high) == COUNT
    assert int(low[-1])*int(high[-1]) == W

    tested = 0
    for index, q in enumerate(bases, 1):
        coefficient = int(pow(fmpz(2), M, q))
        for prime_factor in odd_primes:
            coefficient = coefficient*prime_factor % q

        # Enumerate the nonsquares independently as a nonsquare times the squares.
        witness = next(a for a in range(2, q) if pow(a, (q-1)//2, q) == q-1)
        opposite = np.ones(q, dtype=np.int8)
        opposite[0] = 0
        x = np.arange(1, (q+1)//2, dtype=np.int64)
        x *= x
        x %= q
        x *= witness
        x %= q
        opposite[x] = -1

        left = low % q
        right = ((high % q)*coefficient) % q
        for start in range(0, COUNT, BLOCK):
            active = start+np.flatnonzero((codes[start:start+BLOCK] & 127) >= index)
            if not active.size:
                continue
            residues = (1+left[active % width]*right[active//width]) % q
            expected = np.ones(active.size, dtype=np.int8)
            expected[codes[active] == index] = -1
            expected[codes[active] == index+FACTOR_FLAG] = 0
            assert np.array_equal(opposite[residues], expected)
            tested += active.size
    return tested


def main():
    began = process_time()
    bases = bases_above_cutoff()
    codes = select(bases)
    after_selection = process_time()
    counts = np.zeros(256, dtype=np.int64)
    for start in range(0, COUNT, BLOCK):
        counts += np.bincount(codes[start:start+BLOCK], minlength=256)
    totals = counts[:128]+counts[128:]
    last_index = int(np.flatnonzero(totals)[-1])
    assert totals[0] == 0 and last_index <= len(bases)
    tested = verify(bases[:last_index], codes)
    assert tested == int(np.dot(np.arange(128), totals))
    after_checks = process_time()
    zero = [(int(i), bases[int(codes[i] & 127)-1])
            for i in np.flatnonzero(codes & FACTOR_FLAG)]
    assert counts[1:41].sum()+len(zero) == COUNT
    print("bases", bases)
    print("negative counts", counts[1:41].tolist())
    print("zero (label, prime)", zero)
    print("negative / zero / verified tests", COUNT-len(zero), len(zero), tested)
    digest = sha256(codes).hexdigest()
    assert digest == "17d4f70fb9b326ea2a07f7369c4cf2e8bbd7b333532c84c83b1618d64918c48e"
    print("code SHA256", digest)
    print("selection / verification CPU seconds",
          round(after_selection-began, 4), round(after_checks-after_selection, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
