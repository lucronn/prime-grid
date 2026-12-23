"""A phase counter removes the unknown odd order in the two-term equations."""

from hashlib import sha256
from math import gcd, lcm
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly
import numpy as np

from proth_cm58wrapcollision import FIRST, M, N, mask

Q = 16_777_213
CAP = 8
COUNT_BITS = 24
POWER_BITS = 27
WIDTH = COUNT_BITS+POWER_BITS*CAP
RING = 1 << WIDTH


def normalizer(bits):
    """Low bits of (5^(2^m)-1)/2^(m+2), for any m >= bits."""
    value = 1
    for j in range(bits):
        value = (value+(value*value << (j+1))) % (1 << bits)
    return value


def weight(rank):
    """Pack rank power sums with three spare bits per residue."""
    assert 0 <= rank < N
    return 1+sum(pow(rank, j, Q) << (COUNT_BITS+(j-1)*POWER_BITS)
                 for j in range(1, CAP+1))


def decode(code):
    """None means a known count above the decoding cap."""
    count = code % (1 << COUNT_BITS)
    if count > CAP:
        return None
    sums = [(code >> (COUNT_BITS+j*POWER_BITS)) % (1 << POWER_BITS) for j in range(count)]
    coefficients = [1]
    for j in range(1, count+1):
        total = sum(coefficients[j-i]*sums[i-1] for i in range(1, j+1))
        coefficients.append(-total*pow(j, -1, Q) % Q)
    poly = nmod_poly(coefficients[::-1], Q)
    roots = sorted(int(root) for root, multiplicity in poly.roots() if multiplicity == 1)
    assert len(roots) == count and sum(map(weight, roots)) == code
    return roots


def anchor(m, period, bits):
    """Return one low-precision solution to (5^period-1)y = 2^(m+2)."""
    scale = 1 << (m+2)
    modulus = scale << bits
    c = pow(5, period, modulus)-1
    low = c & -c
    assert 0 < low <= scale
    y = (scale//low)*pow(c//low, -1, modulus//low) % (modulus//low)
    assert (c*y-scale) % modulus == 0
    return y


def literal(m, k, bits):
    """Stream one full orbit in phase space, then check every equation on it."""
    n = 1+(k << m)
    scale = 1 << (m+2)
    modulus = scale << bits
    x = 1
    laps = 0
    while True:
        for _ in range(k):
            x = 3*x % n
        laps += 1
        if x == 1:
            break
    y = anchor(m, laps, bits)
    x, value = 1, y
    for _ in range(laps):
        for phase in range(k):
            x = 3*x % n
            if phase == k-1:
                value = (5*value-scale*(x == 1)) % modulus
    assert (x, value) == (1, y)
    return y % (1 << bits), laps


def folded(m, k, bits):
    """Eliminate the k phase equations, and stop at the first return of 1."""
    n = 1+(k << m)
    step = pow(3, k, n)
    period, x = 1, step
    while x != 1:
        x = x*step % n
        period += 1
    return anchor(m, period, bits) % (1 << bits), period


def small():
    for m in (5, 7, 9, 11):
        ks = list(range(5, min(32, 1 << m), 6))
        timings = []
        answers = []
        for method in (literal, folded):
            start = process_time()
            answers.append([method(m, k, 3) for k in ks])
            timings.append(process_time()-start)
        assert answers[0] == answers[1]
        for k, (value, length) in zip(ks, answers[0], strict=True):
            n = 1+(k << m)
            prime = bool(fmpz(n).is_prime())
            assert value % 2 == prime == (length == 1 << m)
            d, x = 1, 3
            while x != 1:
                x = x*3 % n
                d += 1
            assert lcm(k, d) == length*k and length == d//gcd(k, d)
        print("m, labels, primes, visited states, folded states, CPU", m, len(ks),
              sum(y % 2 for y, _ in answers[0]), sum(k*t for k, (_, t) in zip(ks, answers[0])),
              sum(t for _, t in answers[0]), timings)


def projected(m, k, n, prime_anchor):
    """Fast-forward by testing if the return period divides 2^m."""
    assert m >= WIDTH and 2*(m-WIDTH) >= m+k.bit_length()
    step = pow(fmpz(3), k, n)
    x = pow(step, 1 << (m-1), n)
    if x == 1 or x*x % n != 1:
        # In either case the period is not 2^m. The cofactor bound applies.
        return 0
    return prime_anchor


def test_batches(unit):
    digest = sha256()
    prime_anchor = pow(unit, -1, RING)
    for m, first, count in ((553, 0, 128), (607, 700109, 300), (659, 64500391, 512),
                            (607, 700109, 512), (659, 64500391, 1024)):
        assert anchor(m, 1 << m, WIDTH) % RING == prime_anchor
        ks = [29*(FIRST+6*i)**2 for i in range(first, first+count)]
        start = process_time()
        tags = list(map(weight, range(count)))
        tag_ms = 1000*(process_time()-start)
        ns = [fmpz(1)+(fmpz(k) << m) for k in ks]
        times = [[], []]
        for index in range(6):
            start = process_time()
            if index % 2:
                direct = [i for i, n in enumerate(ns) if pow(fmpz(3), (n-1)//2, n) == n-1]
            else:
                raw = sum(w*projected(m, k, n, prime_anchor)
                          for k, n, w in zip(ks, ns, tags, strict=True))
                packed = unit*raw % RING
                found = decode(packed)
            times[index % 2].append(process_time()-start)
        reference = [i for i, n in enumerate(ns) if n.is_prime()]
        assert direct == reference
        assert packed == sum(weight(i) for i in direct) % RING
        assert found == (direct if len(direct) <= CAP else None)
        digest.update(packed.to_bytes(WIDTH//8, "little"))
        print("m, first, count, actual ranks, readout, tags, projected and direct ms", m, first,
              count, direct, found, tag_ms, [1000*median(row) for row in times], flush=True)
    assert digest.hexdigest() == "710b9a0dd117ea6d5bed509364108c188f534fd26341c3bce0de8df2823f9a8b"
    print("Reduced SHA", digest.hexdigest())


def actual(unit):
    """Verify every scale and test the decoder with known artificial hit locations."""
    assert fmpz(Q).is_prime() and N < Q < 1 << COUNT_BITS and Q*CAP < 1 << POWER_BITS
    assert M > 2*WIDTH+63 and WIDTH == 240
    # Check normalization without constructing 2^M or a full-size label.
    for j in (WIDTH, WIDTH+1, 2*WIDTH, 2048):
        assert (pow(5, 1 << j, 1 << (j+2+WIDTH))-1) >> (j+2) == unit
    live = mask()
    ranks = np.flatnonzero(np.frombuffer(live, dtype=np.uint8))
    assert len(ranks) == N
    rng = Random(2026121859)
    cases = 0
    digest = sha256()
    for count in range(CAP+4):
        for j in range(100):
            subset = sorted(rng.sample(range(N), count))
            if j == 0 and count:
                subset = list(range(count-1))+[N-1]
            raw = sum(weight(i)*pow(unit, -1, RING) for i in subset) % RING
            code = unit*raw % RING
            digest.update(code.to_bytes(WIDTH//8, "little"))
            assert code % (1 << COUNT_BITS) == count
            result = decode(code)
            if count <= CAP:
                assert result == subset
                assert all(live[ranks[i]] for i in result)
            else:
                assert result is None
            cases += 1
    print("Unit in hex, decoder cases and SHA", hex(unit), cases, digest.hexdigest())
    print("Rank endpoints", int(ranks[0]), int(ranks[-1]))
    for mean in ("1.5", "1.78825", "2.2"):
        p = arb(mean)/N
        prob = (1-p)**N
        total = arb(0)
        for r in range(1, CAP+1):
            prob *= (N-r+1)*p/(r*(1-p))
            total += prob
        print("Mean and modeled probability of 1-8", mean, total.str(14))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start_time = process_time()
    scale_factor = normalizer(WIDTH)
    small()
    test_batches(scale_factor)
    actual(scale_factor)
    print("CPU", process_time()-start_time)
