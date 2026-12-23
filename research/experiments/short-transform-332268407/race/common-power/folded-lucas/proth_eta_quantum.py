"""Ideal Fourier outcomes of Jacobi states and deterministic classical cleanup."""

from itertools import combinations
from math import gcd, isqrt, prod, sqrt
from time import process_time

from flint import fmpz
import numpy as np


def squarefree_part(n, d):
    """Given d from the ideal outcome, remove all even multiplicities."""
    remaining = n
    kernel = 1
    exponent = 1
    while d > 1:
        remaining, rem = divmod(remaining, d)
        if rem:
            raise ValueError("inconsistent measurement")
        shared = gcd(remaining, d)
        if exponent % 2:
            kernel *= d//shared
        d = shared
        exponent += 1
    return kernel


def divisors(factors):
    required = prod(p for p, e in factors if e % 2)
    optional = [p for p, e in factors if e % 2 == 0]
    for length in range(len(optional)+1):
        for selected in combinations(optional, length):
            d = required*prod(selected)
            yield d, required


def arithmetic():
    checked = 0
    for n in [*range(1, 50_000, 2), 3**1001, 3**64*5**33, 7**12*11**22*13**5]:
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        for d, kernel in divisors(factors):
            answer = squarefree_part(n, d)
            assert answer == kernel and isqrt(n//answer)**2 == n//answer
            checked += 1
    print("Ideal divisors checked", checked)


def fourier():
    largest = 0.0
    squarefree = repeated = primes = composites = 0
    for n in [*range(3, 1000, 2), 3**3*5**2, 3**4*7, 5**3*11, 3**2*5**2*7]:
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        state = np.array([int(fmpz(i).jacobi(n)) for i in range(n)], dtype=float)
        state /= np.linalg.norm(state)
        spectrum = np.fft.ifft(state)*sqrt(n)
        divisors_seen = n//np.gcd(np.arange(n), n)
        actual = np.bincount(divisors_seen, weights=np.abs(spectrum)**2, minlength=n+1)
        predicted = np.zeros(n+1)
        for d, _ in divisors(factors):
            predicted[d] = prod(1/p if d % p == 0 else 1-1/p
                                for p, e in factors if e % 2 == 0)
        largest = max(largest, np.max(np.abs(actual-predicted)))
        if all(e == 1 for _, e in factors):
            squarefree += 1
            phase = 1 if n % 4 == 1 else 1j
            assert np.linalg.norm(spectrum-phase*state) < 1e-12
            if n % 24 == 17:
                if len(factors) == 1:
                    primes += 1
                else:
                    composites += 1
        else:
            repeated += 1
            assert abs(np.vdot(state, spectrum)) < 1e-12
    assert largest < 1e-12
    print("Fourier cases", squarefree, repeated, "max absolute probability error", float(largest))
    print("Same +1 phase at 17 modulo 24", primes, "primes", composites, "squarefree composites")


if __name__ == "__main__":
    start = process_time()
    arithmetic()
    fourier()
    print("CPU seconds", round(process_time()-start, 3))
