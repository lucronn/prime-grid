"""Noise in translated Jacobi patterns, checked by finite CRT distributions."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod
from time import process_time

from proth_cm58shift import H, ctx, fmpz, jac, np
from proth_cm58octic import local

OFFSETS = [(c, side) for c in range(1, 4) for side in (1, -1)]
WIDTH = len(OFFSETS)
CASES = [(5, 1, [59_393]), (5, 469, [116_923, 111_731]),
         (3, 1489, [56_209, 146_417])]


def translates(p, w, offsets):
    residues = [(a+b*w) % p for a, b in offsets]
    assert len(set(residues)) == len(residues)
    heights = {0, *residues}
    # Find a dilation giving the shift set span below p/16.
    for h in range(1, min(p, 4097)):
        row = sorted(h*v % p for v in heights)
        gap = max(b-a for a, b in zip(row, row[1:]+[p]))
        if 16*(p-gap) < p:
            return residues, h
    raise AssertionError("no short span")


def histogram(p, w):
    offsets, scale = translates(p, w, OFFSETS)
    t = np.arange(p, dtype=np.int64)
    squares = np.zeros(p, dtype=bool)
    squares[t*t % p] = True
    val = np.zeros(p, dtype=np.int64)
    for coeff in reversed(H.coeffs()):
        val = (val*t+int(coeff)) % p
    assert np.count_nonzero(val == 0) == 16*local(p)
    neg = ~squares[val]
    zeros = val == 0
    missing = np.zeros(p, dtype=np.int64)
    signs = np.zeros(p, dtype=np.int64)
    for j, r in enumerate(offsets):
        missing += np.roll(zeros, -r).astype(np.int64) << j
        signs += np.roll(neg, -r).astype(np.int64) << j

    # Check every translated nonempty Walsh product independently of the zeros.
    for mask in range(1, 1 << WIDTH):
        parity = 1-2*(np.bitwise_count(signs & mask).astype(np.int64) % 2)
        total = int(parity[missing & mask == 0].sum())
        assert total**2 <= (16*mask.bit_count()-1)**2*p
    for start in range(0, p, 1009):
        for j, r in enumerate(offsets):
            actual = jac(H(start+r), p)
            assert bool(missing[start] >> j & 1) == (actual == 0)
            assert bool(signs[start] >> j & 1) == (actual == -1)
    counts = np.bincount((missing << WIDTH)+signs)
    return [(int(k >> WIDTH), int(k % (1 << WIDTH)), int(counts[k]))
            for k in np.flatnonzero(counts)], scale


def check(u, s, primes):
    S = s << u
    n = 1+58*S*S
    assert n == prod(primes) and len(set(primes)) == len(primes)
    assert all(fmpz(p).is_prime() and gcd(int(H.resultant(H.derivative())), p) == 1
               for p in primes)
    data = [histogram(p, 58*S % p) for p in primes]
    # Retain the complete root-hit mask at each prime, visible signs only elsewhere.
    joint = Counter()
    sizes = Counter()
    for group in product(*(rows for rows, _ in data)):
        pattern = tuple(row[0] for row in group)
        seen = code = 0
        for mask, bits, _ in group:
            seen |= mask
            code ^= bits
        weight = prod(row[2] for row in group)
        joint[pattern, code & ~seen] += weight
        sizes[pattern] += weight
    assert sum(sizes.values()) == n
    overlap = Fraction()
    for (pattern, code), total in joint.items():
        missing = 0
        for mask in pattern:
            missing |= mask
        ideal = Fraction(sizes[pattern], 1 << (WIDTH-missing.bit_count()))
        overlap += min(total, ideal)
    distance = 1-overlap/n
    clean = (0,)*len(data)
    collision = 1-Fraction(sizes[clean], n)
    print("n, local pass, scales, zero rate, TV, exact TV", n,
          all(local(p) for p in primes), [scale for _, scale in data],
          float(collision), float(distance), distance)


def target():
    assert max(int(p) for p, _ in H.resultant(H.derivative()).factor()) == 8293
    p = 1 << 24
    assert 59*64**2 < p
    assert 16*(64*4096*4097+64*p) < 4097*p
    assert 511+2*512/4096 < 512
    low = 2*166_096_403+1+(29*3073**2).bit_length()-1
    print("Minimum binary exponent, negative TV exponents", low, low/8-15, 1024/8-15)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    target()
    for row in CASES:
        check(*row)
    print("CPU", process_time()-start)
