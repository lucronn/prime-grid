"""Evaluate every dyadic weight of one genuine prize-size divisor, modulo 2^128."""

from functools import lru_cache
from hashlib import sha256
from math import comb, factorial
from sys import argv
from time import process_time

from proth_cm58wrapfirst import BITS, J, M, Q, START, ctx, fmpz, prefix, random_tables, weight
from proth_cm58wrapfirst26 import FIRST, HIGH, MASK_HASH as PRIOR_HASH, mask as prior, np, segmented


P = 420_778_751
ORDER = 95
LABEL = 10_988_687
SEED = 2026121813
N = 12_824_928
MASK_HASH = "25bb366610cbe83a56bc79dc3b61dd36a29b547af8c8974a7a73f7e7136dc4c1"


def odd_product_function(a):
    """Interpolate odd products on each residue class of the count mod 2^a."""
    assert a >= 2
    width = 1 << a
    degree = 2*((BITS-1)//(a+1))
    maximum = factorial(degree)
    pad = (maximum & -maximum).bit_length()-1
    modulus = Q << pad
    values = [1]
    for t in range(1, width*(degree+1)):
        values.append(values[-1]*(2*t-1) % Q)
    coefficients = []
    for r in range(width):
        differences = values[r::width]
        row = []
        for t in range(degree+1):
            den = factorial(t)
            shift = (den & -den).bit_length()-1
            scalar = pow(den >> shift, -1, modulus) << (pad-shift)
            row.append(differences[0]*scalar % modulus)
            differences = [(b-c) % Q for b, c in zip(differences[1:], differences)]
        coefficients.append(row)

    @lru_cache(maxsize=65536)
    def evaluate(length):
        u, r = divmod(length, width)
        row = coefficients[r]
        value = row[-1]
        for t in range(degree-1, -1, -1):
            value = (row[t]+(u-t)*value) % modulus
        assert value % (1 << pad) == 0
        return value >> pad

    return evaluate


def odd_unit(n, odd):
    """Odd part of n!, using the complete group product of one modulo 2^128."""
    result = 1
    while n:
        result = result*odd(((n % Q)+1)//2) % Q
        n >>= 1
    return result


def choose(n, k, odd):
    v = k.bit_count()+(n-k).bit_count()-n.bit_count()
    if v >= BITS:
        return 0
    return ((odd_unit(n, odd) << v)*pow(odd_unit(k, odd)*odd_unit(n-k, odd), -1, Q)) % Q


def tail_start():
    assert fmpz(P).is_prime() and pow(2, ORDER, P) == 1
    assert all(pow(2, j, P) != 1 for j in range(1, ORDER))
    word = ((1 << ORDER)-1)//P
    overlap = min((word & ((word << j) | (word >> (ORDER-j)))).bit_count()
                  for j in range(ORDER))
    assert overlap == 3
    return ORDER*((BITS+overlap-1)//overlap)


def column(odd, stop):
    values = []
    # Every smaller modulus divides this common precision modulus.
    inverse = pow(P, -1, 1 << (stop+BITS))
    for j in range(START, stop):
        k = (1 << j)//P
        top = inverse % (1 << (j+BITS))-1
        assert top >= k
        x = choose(top, k, odd)
        values.append(P*(1-(-1)**k*x) % Q)
    return values


def check_column(values, stop):
    assert values[:3] == [0, 0, 1]
    assert stop == 4085 and J+BITS <= M
    for j in range(START, 42):
        # More digits than needed, using the exact binomial as the independent value.
        top = pow(P, -1, 1 << (j+BITS+50))-1
        k = (1 << j)//P
        assert values[j-START] == P*(1-(-1)**k*comb(top, k)) % Q
    nonconstant = [j for j, value in enumerate(values, START) if value != P]
    print("Stop, exceptional count, last exception", stop, len(nonconstant), max(nonconstant))
    digest = sha256(b"".join(v.to_bytes(16, "little") for v in values))
    print("Prefix SHA-256", digest.hexdigest())
    tables = random_tables(SEED)
    value = sum((v-P)*weight(tables, j) for j, v in enumerate(values, START))
    value += P*prefix(tables, J-START+1)
    print("Whole order contribution, fixed test seed", format(value % Q, "032x"))


def verify_least():
    s = FIRST+6*LABEL
    assert (1+29*s*s*pow(2, M, P)) % P == 0
    assert (1+29*s*s*pow(2, M, P*P)) % (P*P) != 0
    # The previous mask covers the primes through HIGH. Additional primes are
    # checked directly up to and including the first positive dyadic cutoff.
    hits = []
    tested = 0
    for low in range(HIGH, 1 << 29, 1 << 22):
        ps = segmented(low, low+(1 << 22))
        tested += len(ps)
        v = np.full(ps.shape, 2, dtype=np.uint64)
        for bit in bin(M)[3:]:
            v = (v*v << int(bit)) % ps
        hits.extend(ps[(1+(29*s*s % ps)*v) % ps == 0].tolist())
    assert hits == [P]
    print("Primes in additional three bands, divisors", tested, hits)


def mask():
    live = prior()
    assert sha256(live).hexdigest() == PRIOR_HASH and live[LABEL]
    assert (1+29*(FIRST+6*LABEL)**2*pow(2, M, P)) % P == 0
    live[LABEL] = 0
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    return live


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    stop = tail_start()
    odd = odd_product_function(7)
    values = column(odd, stop)
    print("Column CPU and cache", process_time()-start, odd.cache_info(), flush=True)
    check_column(values, stop)
    assert values == column(odd_product_function(4), stop)
    print("Through checks CPU", process_time()-start, flush=True)
    verify_least()
    if "--mask" in argv:
        live = mask()
        print("After exclusion", live.count(1), sha256(live).hexdigest())
    print("Total CPU", process_time()-start)
