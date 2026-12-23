"""Evaluate the actual compressed window by a 2-adic sum of squares at toy sizes."""

from math import isqrt, prod
from time import process_time

from flint import fmpz
import numpy as np

from proth_eta import WIDTH, decode, generator


def candidate(depth, t):
    return 1+((2+3*t) << (3+2*depth))


def projection(depth, start, stop, modulus):
    """Normalize labels to 1..stop-start, retaining a leading zero coefficient."""
    length = stop-start+1
    if length < WIDTH:
        raise ValueError("a full output window is required")
    # Pack the reciprocal of J with coefficient zero at the low end.
    reciprocal = modulus.inverse_series_trunc(length)
    digits = sum(int(bit) << i for i, bit in enumerate(reciprocal))
    exponent = 3+2*depth
    radius = isqrt(candidate(depth, stop-1))
    if not (4 <= exponent <= 62 and radius < 1 << (exponent-2)):
        raise ValueError("toy extractor needs one centered root per sign and 64-bit arithmetic")
    step = 1 << (exponent-1)
    packed = representations = 0
    block = 1 << 15
    for first in range(1, radius//4+1, block):
        b = np.arange(first, min(first+block, radius//4+1), dtype=np.uint64)
        v = 4*b[b % 3 != 0]
        # Unsigned wraparound gives the desired low bits of each Newton update.
        target = 1-v*v
        inverse = np.ones_like(v)
        for _ in range(5):
            inverse = (inverse*(3-target*inverse*inverse)) >> 1
        a = (target*inverse) & (step-1)
        assert np.all((a*a-target) & ((1 << exponent)-1) == 0)
        a = np.minimum(a, step-a)
        small = a <= radius
        for x, y in zip(a[small], v[small]):
            h, rem = divmod(int(x)**2+int(y)**2-1, 1 << exponent)
            assert rem == 0
            t, residue = divmod(h-2, 3)
            if residue == 0 and start <= t < stop:
                # Add the 52-bit window of q^(t-start+1)/J, without testing n_t.
                packed ^= ((digits << (t-start+1)) >> (length-WIDTH)) & ((1 << WIDTH)-1)
                representations += 1
    return packed, radius//4, representations


def audit(depth, start, stop, expected):
    modulus = generator()
    clock = process_time()
    window, size, representations = projection(depth, start, stop, modulus)
    elapsed = process_time()-clock
    bits = [(window >> i) & 1 for i in range(WIDTH)]
    recovered = decode(bits, stop-start+1, modulus)
    assert recovered is not None
    hits = [i+start-1 for i in recovered]

    # Independent ground truth. Neither factoring nor primality enters projection().
    truth = []
    primes = []
    for t in range(start, stop):
        n = fmpz(candidate(depth, t))
        if prod(order+1 for _, order in n.factor()) % 4 == 2:
            truth.append(t)
        if n.is_prime():
            primes.append(t)
    assert hits == truth == expected
    verified = []
    for t in hits:
        n = candidate(depth, t)
        if any(n % d == 0 for d in range(5, 257, 2)):
            continue
        assert 2+3*t < 1 << (2*depth+3)
        if pow(3, (n-1)//2, n) == n-1:
            verified.append(t)
    assert verified == primes
    print("Depth", depth, "range", (start, stop), "b bound", size, "representations",
          representations, "window", f"{window:013x}", "hits", hits, "proved", verified,
          "projection CPU seconds", round(elapsed, 4))


if __name__ == "__main__":
    audit(15, 1, 55, [37, 49])
    audit(15, 407, 465, [414, 433])
    audit(17, 1, 55, [6, 29])
