"""Cubic symbol histogram from cyclic convolution of split-prime rotations."""
from itertools import combinations
from math import comb, gcd, lcm
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly

from grid_eisenstein_angles import inverses, parameters
from grid_eisenstein_monomial import direct_representations
from grid_eisenstein_wheel import build, M


def multiply(u, v, q):
    """Arithmetic in basis 1,h where h² = -3. Inputs may be scalars or arrays."""
    a, b = u
    c, d = v
    return (a*c-3*b*d) % q, (a*d+b*c) % q


def power(u, exp, q):
    v = (1, 0)
    for bit in bin(exp)[2:]:
        v = multiply(v, v, q)
        if bit == "1":
            v = multiply(v, u, q)
    return v


def rotations(q):
    """Enumerate the norm-one circle in cyclic order for an inert prime."""
    assert q % 3 == 2 and fmpz(q).is_prime()
    order = q+1
    factors = [int(p) for p, _ in fmpz(order).factor()]
    for t in range(1, q):
        inv = pow(t*t+3, -1, q)
        step = ((t*t-3)*inv % q, -2*t*inv % q)
        if all(power(step, order//p, q) != (1, 0) for p in factors):
            break
    real, imag = [], []
    point = (1, 0)
    for _ in range(order):
        real.append(point[0])
        imag.append(point[1])
        point = multiply(point, step, q)
    assert point == (1, 0)
    return np.array(real), np.array(imag)


def frequencies(split, x, y, circle, q):
    """Count theta_r^±1 theta_s^±1 once per unordered pair r < s."""
    inv = inverses(split, q)
    u, v = (x*x-3*y*y)*inv % q, -2*x*y*inv % q
    a, b = circle
    # Locate each bar(rho)/rho by a sorted lookup, then include its inverse.
    keys = a*q+b
    ordered = keys.argsort()
    idx = ordered[np.searchsorted(keys[ordered], u*q+v)]
    assert np.array_equal(keys[idx], u*q+v)
    n = q+1
    both = np.concatenate((idx, -idx % n))
    modulus = 998_244_353
    assert len(both)**2 < modulus
    coeff = np.bincount(both, minlength=n)
    poly = nmod_poly(coeff.tolist(), modulus)
    squared = poly*poly
    out = np.zeros(2*n, dtype=np.int64)
    out[:len(squared)] = squared.coeffs()
    cyclic = out[:n]+out[n:]
    # Remove both same-sign and both opposite-sign products for each r=s.
    cyclic -= np.bincount(2*both % n, minlength=n)
    cyclic[0] -= len(both)
    assert np.all(cyclic >= 0) and np.all(cyclic % 2 == 0)
    assert cyclic.sum() == 4*len(split)*(len(split)-1)
    return cyclic//2


def histogram(circle, counts, z, q):
    """Evaluate pi = 1+z+z*omega*theta over only occupied rotations."""
    active = counts > 0
    omega = (q//2, q//2+1)
    a, b = multiply(omega, tuple(t[active] for t in circle), q)
    pi = ((1+z+z*a) % q, z*b % q)
    x, y = power(pi, (q*q-1)//3, q)
    totals = tuple(int(counts[active][(x == u) & (y == v)].sum())
                   for u, v in ((1, 0), omega, (omega[0], q//2)))
    assert sum(totals) == counts.sum()
    return totals


def zero_kappa(x, y, q):
    """If 2z+1 vanishes, pi = b*h/(2*gamma) has inverse gamma character."""
    # For these two primes chi(omega)=1, and chi(h)=1 since h² is rational.
    assert (q+1) % 9 == 0
    u, v = power((x, y), (q*q-1)//3, q)
    a = int(np.count_nonzero((u == 1) & (v == 0)))
    b = len(x)-a
    # Each nontrivial rho supplies both nontrivial classes through conjugation.
    one = 4*comb(a, 2)+2*comb(b, 2)
    other = 2*a*b+comb(b, 2)
    print("Split primes by trivial and nontrivial class", a, b)
    return one, other, other


def direct_small(split, z, q):
    """Exhaust the odd norm representations, enforcing gamma ≡ omega mod 2."""
    result = [0, 0, 0]
    for r, s in combinations(split.tolist(), 2):
        for a, b in direct_representations(r*s):
            if (a+b) % 4:
                b = -b
            # Multiply pi by rational 4rs, which has trivial cubic character.
            pi = ((2*z+1)*a*a+3*b*b, -2*z*a*b)
            x, y = power(pi, (q*q-1)//3, q)
            roots = ((2, 0), (q-1, 1), (q-1, q-1))
            result[roots.index((2*x % q, 2*y % q))] += 1
    return tuple(result)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the rotation replay")
    ctx.threads = 1
    A, split, x, y, _ = parameters()
    small = lcm(*(a for a in range(1, 63) if gcd(a, 6) == 1))
    factor, _, _ = build()
    for q, B, m, multiplier in ((71, 31, 189, small**2),
                                 (131_111, 65_536, M, A*A*factor)):
        selected = split <= B
        z = pow(3, m, q)*int(multiplier % q) % q
        start = process_time()
        circle = rotations(q)
        counts = frequencies(split[selected], x[selected], y[selected], circle, q)
        print("q, z, occupied, total", q, z, np.count_nonzero(counts), counts.sum())
        print("Counts in order 1, omega, omega²", histogram(circle, counts, z, q))
        separated = zero_kappa(x[selected], y[selected], q)
        assert separated == histogram(circle, counts, q//2, q)
        print("Hypothetical kappa=0 counts", separated)
        print("CPU seconds", process_time()-start)
        if q == 71:
            for value in range(q):
                assert histogram(circle, counts, value, q) == direct_small(split[selected], value, q)
            print("All 71 small-grid residues agree with direct enumeration")


if __name__ == "__main__":
    main()
