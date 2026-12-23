"""Test fixed short rational expressions for a marked witness at two proven primes."""
from math import gcd
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import jacobi, mpz

from grid_affine_word_gaussian_witness import A, B, label, produce, verify


SHIFTS = (167, 310)
BOUND = 16


def signs(moduli, powers):
    """Encode the two Legendre symbols of c*T+d, indexed by signed c,d."""
    size = 2*BOUND
    table = np.zeros((2*size+1, 2*size+1), dtype=np.uint8)
    for c in range(-size, size+1):
        for d in range(-size, size+1):
            if c == d == 0:
                continue
            for bit, (n, t) in enumerate(zip(moduli, powers, strict=True)):
                value = c*t+d
                assert 0 < abs(value) < n
                if jacobi(value, n) == -1:
                    table[c, d] |= 1 << bit
    return table


def scan(moduli, divisor):
    powers = [1 << (h//divisor) for h in SHIFTS]
    table = signs(moduli, powers)
    # Positive forms in increasing order for both values of T.
    forms = [(c, d) for c in range(BOUND+1) for d in range(-BOUND, BOUND+1)
             if c > 0 or d > 0]
    left, right = np.array(forms).T
    content = np.gcd(left, right)
    total = passed = checked = 0
    hits = [0]*len(moduli)
    for index, (a, b) in enumerate(forms):
        c, d = left[:index], right[:index]
        primitive = np.gcd(content[:index], gcd(a, b)) == 1
        total += np.count_nonzero(primitive)
        # For x=U/V, x and x±1 are squares exactly when all four signs agree.
        code = table[a, b]
        keep = primitive & (table[c, d] == code)
        keep &= (table[a+c, b+d] == code) & (table[a-c, b-d] == code)
        survivors = np.flatnonzero(keep).tolist()
        passed += len(survivors)
        for j in survivors:
            u, v = forms[j]
            for entry, (h, n, t) in enumerate(zip(SHIFTS, moduli, powers, strict=True)):
                w = (a*t+b)*pow(u*t+v, -1, n) % n
                assert all(jacobi(w+delta, n) == 1 for delta in (-1, 0, 1))
                hits[entry] += int(verify(B, A, h, w))
                checked += 1
    print("Divisor, primitive tuples, sign survivors, full checks, hits",
          divisor, total, passed, checked, hits)
    assert total > passed > 0 and not any(hits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    started = process_time()
    moduli = [mpz(label(h, B, A)) for h in SHIFTS]
    for h, n in zip(SHIFTS, moduli, strict=True):
        assert fmpz(int(n)).is_prime() and (1 << h) > A*A+B*B
        w = produce(B, A, h, 305)
        assert verify(B, A, h, w)
        assert verify(B, A, h, -w % n)
        assert verify(B, A, h, pow(w, -1, n))
        assert all(jacobi(w+delta, n) == 1 for delta in (-1, 0, 1))
    for divisor in (1, 2, 4):
        scan(moduli, divisor)
    print("CPU seconds", round(process_time()-started, 3))
