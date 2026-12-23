"""Independent angle products for the first Eisenstein norm-family screen."""
from hashlib import sha256
from math import isqrt, prod
from time import process_time

import numpy as np

B = 65_536
M = 104_556_567
DIGEST = "f6d3f6286287a093c49ec6c5691ccb43a4d5ed2d38fb4230ab63fe92f725f3bf"


def parameters():
    prime = np.ones(4*B, dtype=bool)
    prime[:2] = False
    for q in range(2, isqrt(len(prime)-1)+1):
        if prime[q]:
            prime[q*q::q] = False
    small = np.flatnonzero(prime[:2*B+1])
    powers = []
    for p in small[2:].tolist():
        power = p
        while power*p <= 2*B:
            power *= p
        powers.append(power)
    a_lcm = prod(powers)
    assert a_lcm.bit_length() == 189091
    split = small[(small <= B) & (small % 3 == 1)]

    # Every split prime has one positive representation x² + 3y².
    x, y = np.mgrid[1:isqrt(B)+1, 1:isqrt(B//3)+1]
    norms = x*x + 3*y*y
    select = (norms <= B) & prime[norms]
    order = np.argsort(norms[select])
    assert len(split) == 3259 and np.array_equal(norms[select][order], split)
    trial = np.flatnonzero(prime)
    trial = trial[(trial > 2*B) & (trial % 3 == 1)]
    return a_lcm, split, x[select][order], y[select][order], trial.tolist()


def inverses(split, q):
    # All entries are less than q. Products reduced at each step fit in int64.
    value = split
    for bit in bin(q-2)[3:]:
        value = value*value % q
        if bit == "1":
            value = value*split % q
    return value


def coordinates(x, y, first, second, sign, unit):
    # Multiply (x_r+y_r h)(x_s+sign*y_s h)(-1+unit*h)/2 with h²=-3.
    real = x[first]*x[second] - 3*sign*y[first]*y[second]
    imag = x[first]*sign*y[second] + y[first]*x[second]
    return abs(real+3*unit*imag), abs(unit*real-imag)


def sieve(a_lcm, split, x, y, trial):
    """Return sorted distinct hits as a<<32 | b, with a,b positive odd."""
    n = len(split)
    offsets = np.arange(n, dtype=np.int32)
    table = np.empty(4*B, dtype=np.int32)
    hits = []
    for q in trial:
        z = pow(3, M, q)*pow(a_lcm % q, 2, q) % q
        if z == 0 or (z+1) % q == 0 or (2*z+1) % q == 0:
            continue
        # Nontrivial cube root w gives h=1+2w with h²=-3.
        base, w = 2, 1
        while w == 1:
            w = pow(base, (q-1)//3, q)
            base += 1
        h = (1+2*w) % q
        assert (h*h+3) % q == 0
        inv = inverses(split, q)
        positive = ((x-h*y) % q)**2 * inv % q
        negative = ((x+h*y) % q)**2 * inv % q
        assert (positive*negative % q == 1).all()
        table.fill(-1)
        table[positive] = offsets
        table[negative] = offsets+n
        assert np.array_equal(table[positive], offsets)
        assert np.array_equal(table[negative], offsets+n)

        # With E_r=bar(rho_r)/rho_r, match w^k E_r E_s^sign to either
        # orientation of -(1+Z)/Z. Keep r<s and the first sign positive.
        t = -(1+z)*pow(z, -1, q) % q
        other = pow(t, -1, q)
        factors = np.array([t*w*w, other*w*w, t*w, other*w], dtype=np.int64) % q
        match = table[factors[:, None]*negative % q]
        kind, first = np.nonzero(match >= 0)
        entry = match[kind, first]
        second = entry % n
        keep = first < second
        first, second = first[keep], second[keep]
        sign = np.where(entry[keep] < n, 1, -1)
        unit = np.where(kind[keep] < 2, 1, -1)
        a, b = coordinates(x, y, first, second, sign, unit)
        assert (a*a+3*b*b == 4*split[first]*split[second]).all()
        assert ((a % 2 == 1) & (b % 2 == 1)).all()
        assert ((((2*z+1)*a % q)**2 + 3*b*b) % q == 0).all()
        hits.append((a << 32) + b)
    combined = np.concatenate(hits)
    print("Divisors tested, hits with multiplicity", len(trial), len(combined))
    return np.unique(combined).astype("<u8")


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the angle replay")
    start = process_time()
    args = parameters()
    hits = sieve(*args)
    a, b = hits >> 32, hits & 0xffffffff
    assert len(hits) == 1_173_744 and max(a.max(), b.max()) < 2*B
    digest = sha256(hits.tobytes()).hexdigest()
    assert digest == DIGEST
    print("Distinct count, sums of a, b, a²+b²", len(hits), a.sum(), b.sum(),
          (a*a+b*b).sum())
    print("Little-endian packed SHA-256", digest)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
