"""Cyclic quadratic traces, a common Lucas period, and a full-size singular trace."""

from hashlib import sha256
from itertools import product
from math import gcd, lcm, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from proth_cm58wrapradix import FIRST, M, N as OLD_N, mask as prior_mask
from proth_cm58wraptorus import HIGH


T = lcm(*range(1, 42))
WITNESSES = (
    (5_080_437, 5_996_506_823),
    (21_434_274, 1_200_129_041),
    (24_375_860, 3_037_191_767),
    (26_928_916, 2_445_174_601),
    (38_358_864, 3_183_780_601),
    (38_909_777, 5_322_259_801),
    (42_890_238, 1_277_574_481),
    (44_250_768, 5_653_980_361),
    (44_549_617, 6_239_890_801),
    (47_256_130, 2_428_413_601),
    (51_359_361, 1_064_081_201),
    (53_898_751, 1_261_547_561),
    (57_467_509, 5_810_279_903),
    (67_102_834, 2_234_723_041),
)
N = OLD_N - len(WITNESSES)
MASK_HASH = "30c4e098122edb1c50e1be7f652203dd9c427eb4505535aa9cbe5374d3f784a8"


def lucas_pair(j, x, modulus=None):
    """Return v_j, v_{j+1} for v_0=0, v_1=1 and v_{j+1}=x v_j−v_{j−1}."""
    a, b = fmpz(0), fmpz(1)
    for bit in bin(j)[2:]:
        even = a * (2 * b - x * a)
        odd = b * b - a * a
        if bit == "0":
            a, b = even, odd
        else:
            a, b = odd, x * odd - even
        if modulus is not None:
            a %= modulus
            b %= modulus
    return a, b


def trace(s, t):
    n = 1 + 58 * s * s
    w = 58 * s
    assert s % 2 == 0 and n % 31
    a, b = lucas_pair(t // 2, w, n)
    f, d = (a + b, w - 2) if t % 2 else (a, -62)
    g = gcd(n, f)
    if g == 1:
        local_sign = fmpz(62).jacobi(2 * s + 1) if t % 2 else fmpz(n).jacobi(31)
        assert local_sign == fmpz(d).jacobi(n)
    return g, g * int(fmpz(d).jacobi(n // g))


def dense_spectra(s):
    """Direct Fourier matrices after CRT, without a Lucas or Gauss evaluation."""
    n = 1 + 58 * s * s
    w = 58 * s
    spectra = []
    for p, e in fmpz(n).factor():
        d = int(p)**e
        u = pow(n // d, -1, d)
        x = np.arange(d, dtype=np.int64)
        phase = (w * pow(2, -1, d) * x[:, None]**2 - x[:, None] * x) * u % d
        matrix = np.exp(2j * np.pi * phase / d) / np.sqrt(d)
        spectra.append(np.linalg.eigvals(matrix))
    return spectra


def repeated_factor_check():
    # For t=3 the coordinates x+y+z, x-y and x+y−2z are orthogonal.
    s = 5252
    n = 1 + 58 * s * s
    w = 58 * s
    assert n == 59**2 * 459_593
    g, result = trace(s, 3)
    determinant_gcd = gcd(n, (w - 2) * (w + 1)**2)
    assert (g, determinant_gcd, result) == (59, 3481, 59)
    total = 1 + 0j
    for d in (59**2, 459_593):
        u = pow(n // d, -1, d)
        squares = np.arange(d, dtype=np.int64)**2 % d
        for coefficient, denominator in ((w - 2, 6), (w + 1, 4), (w + 1, 12)):
            c = coefficient * u * pow(denominator, -1, d) % d
            angles = (squares * c % d) * (2 * np.pi / d)
            total *= np.exp(1j * angles).sum() / np.sqrt(d)
    error = abs(total - result)
    assert error < 1e-7
    print("Repeated case, n, g, determinant gcd, trace, absolute error",
          n, g, determinant_gcd, result, error)


def checks():
    for s in (2, 8, 22):
        spectra = dense_spectra(s)
        peak = 0.
        regular = singular = 0
        for t in [*range(1, 241), 1840]:
            direct = prod((eigenvalues**t).sum() for eigenvalues in spectra)
            g, value = trace(s, t)
            regular += int(g == 1)
            singular += int(g != 1)
            peak = max(peak, abs(direct - value))
        assert peak < 1e-6
        print("Dense n, regular, singular, maximum absolute error",
              1 + 58 * s * s, regular, singular, peak)
    repeated_factor_check()


def period(w, p):
    """Reduce the Frobenius bound using only the first-kind trace recurrence."""
    order = p - int(fmpz(-62).jacobi(p))

    def at_identity(j):
        a, b = 2, w
        for bit in bin(j)[2:]:
            middle = (a * b - w) % p
            if bit == "0":
                a, b = (a * a - 2) % p, middle
            else:
                a, b = middle, (b * b - 2) % p
        return a == 2

    assert at_identity(order) and T % order == 0
    for prime, _ in fmpz(order).factor():
        q = int(prime)
        while order % q == 0 and at_identity(order // q):
            order //= q
    assert all(not at_identity(order // int(q)) for q, _ in fmpz(order).factor())
    return order


def search(live):
    powers = [[int(p)**j for j in range(e + 1)] for p, e in fmpz(T).factor()]
    divisors = candidates = 0
    hits = []
    assert HIGH == 947_918_838 and FIRST + 6 * (len(live) - 1) < HIGH
    for parts in product(*powers):
        divisors += 1
        d = prod(parts)
        if d % 2 or d <= HIGH:
            continue
        for c in (1, -1):
            p = d + c
            if not fmpz(p).is_prime():
                continue
            if fmpz(-62).jacobi(p) != c or fmpz(-58).jacobi(p) != 1:
                continue
            candidates += 1
            value = -pow(29 * pow(2, M, p), -1, p)
            r = int(fmpz(value).sqrtmod(p))
            assert (r * r - value) % p == 0
            for s in (r, p - r):
                index, offset = divmod(s - FIRST, 6)
                if not offset and 0 <= index < len(live) and live[index]:
                    hits.append((index, p))
    assert tuple(sorted(hits)) == WITNESSES
    print("Time, divisors, qualifying primes, new hits", T, divisors, candidates, len(hits))


def short_trace():
    index, p = WITNESSES[1]
    s = FIRST + 6 * index
    w = 58 * s * pow(2, (M - 1) // 2, p) % p
    t = period(w, p)
    assert t == 1_881_080 and t % 4 == 0
    start = process_time()
    a = abs(lucas_pair(t // 4, -60)[0])
    residue = (1 + 29 * s * s * pow(fmpz(2), M, a)) % a
    g = int(a.gcd(residue))
    assert g == p
    n31 = (1 + 29 * s * s * pow(2, M, 31)) % 31
    sign = fmpz(n31).jacobi(31) * fmpz(-62).jacobi(g)
    assert n31 == 4 and sign == 1
    print("Exact full-size trace, index, t, Lucas bits, gcd, trace, CPU",
          index, t, a.bit_length(), g, sign * g, process_time() - start)


def exclude(live, report=False):
    assert live.count(1) == OLD_N
    assert len({p for _, p in WITNESSES}) == len(WITNESSES)
    for index, p in WITNESSES:
        assert live[index] and fmpz(p).is_prime()
        s = FIRST + 6 * index
        r = (1 + 29 * s * s * pow(2, M, p * p)) % (p * p)
        v = lucas_pair(T // 4, -60, p * p)[0]
        assert r and v and r % p == v % p == 0
        w = 58 * s * pow(2, (M - 1) // 2, p) % p
        assert (w * w + 58) % p == 0
        if report:
            print("Index, prime divisor, exact period", index, p, period(w, p))
        live[index] = 0
    assert live.count(1) == N and sha256(live).hexdigest() == MASK_HASH
    return live


def mask():
    return exclude(prior_mask())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    checks()
    short_trace()
    live = prior_mask()
    search(live)
    exclude(live, report=True)
    print("Live, excluded, SHA-256", N, len(live) - N, MASK_HASH)
    print("CPU", process_time() - start)
