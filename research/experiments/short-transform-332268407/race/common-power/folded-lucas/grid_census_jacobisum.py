"""Complete Jacobi sums and sparse Möbius orbits for odd prime Mersenne exponents."""
from math import prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

# Small controls with known prime factors. Prove the factors and products below.
FACTORS = {
    3: (7,), 5: (31,), 7: (127,), 11: (23, 89),
    13: (8191,), 17: (131071,), 19: (524287,),
    23: (47, 178481), 29: (233, 1103, 2089), 43: (431, 9719, 2099863),
}


def local_counts(p, q):
    """Count the two character indices on x and 1-x by direct field powers."""
    n = 2*p
    index = np.full(q, -1, dtype=np.int16)
    index[[pow(-2, j, q) for j in range(n)]] = np.arange(n)
    assert (index >= 0).sum() == n
    exponents = np.full(q, -1, dtype=np.int16)
    for start in range(1, q, 1 << 16):
        stop = min(q, start+(1 << 16))
        power = np.arange(start, stop, dtype=np.int64)
        x = np.ones(stop-start, dtype=np.int64)
        d = (q-1)//n
        while d:
            if d & 1:
                x = x*power % q
            power = power*power % q
            d >>= 1
        exponents[start:stop] = index[x]
    assert exponents[1:].min() == 0
    code = n*exponents[2:]+exponents[:1:-1]
    counts = np.bincount(code, minlength=n*n).reshape(n, n)
    return counts, exponents


def joint_counts(p, primes):
    """Combine local distributions by addition of both indices modulo 2p."""
    n = 2*p
    total = np.zeros((n, n), dtype=np.int64)
    total[0, 0] = 1
    direct = []
    for q in primes:
        counts, exponents = local_counts(p, q)
        if p == 11:
            direct.append((q, exponents))
        combined = np.zeros_like(total)
        for i, j in zip(*np.nonzero(total)):
            combined += total[i, j]*np.roll(counts, (i, j), axis=(0, 1))
        total = combined
    assert int(total.sum()) == prod(q-2 for q in primes)
    if p == 11:
        # Also sum over all x modulo 2047 independently of the convolution.
        check = np.zeros_like(total)
        for x in range(2, (1 << p)-1):
            left = [int(e[x % q]) for q, e in direct]
            right = [int(e[(1-x) % q]) for q, e in direct]
            if min(left+right) >= 0:
                check[sum(left) % n, sum(right) % n] += 1
        assert (check == total).all()
    return total


def selected(p, a, b, modulus):
    """One exponent j per conjugate pair, using the odd lift for modulus 2p."""
    roots = []
    for j in range(1, p):
        lift = j+p if modulus == 2*p and j % 2 == 0 else j
        k = pow(lift, -1, modulus)
        if a*k % modulus+b*k % modulus < modulus:
            roots.append(j)
    assert len(roots) == p//2 and all(p-j not in roots for j in roots)
    return roots


def predicted(p, a, b, parity):
    coeff = np.zeros(p, dtype=np.int64)
    sign = -parity if a % 2 and b % 2 else parity
    if a == 0 or b == 0 or (a+b) % (2*p) == 0:
        coeff[0] = sign
        return coeff
    roots = selected(p, a, b, 2*p)
    # Squaring in characteristic two leaves the untwisted character.
    shift = 0
    if a % p and b % p and (a+b) % p:
        shift = sum(selected(p, a, b, p))
    coeff[(shift-sum(roots)) % p] = sign
    for j in roots:
        coeff = 2*coeff-np.roll(coeff, j)
    return coeff


def all_sums(p, primes):
    n = 2*p
    joint = joint_counts(p, primes)
    x, y = np.indices(joint.shape)
    alternating = (-1)**np.arange(p)
    parity = (-1)**len(primes)
    plain = total = 0
    for a in range(n):
        for b in range(n):
            if a == b == 0:
                continue
            bins = np.zeros(n, dtype=np.int64)
            np.add.at(bins, (a*x+b*y) % n, joint)
            # (-zeta)^k has sign (-1)^k and exponent k modulo p.
            actual = (bins[:p]-bins[p:])*alternating
            expected = predicted(p, a, b, parity)
            delta = actual-expected
            assert delta.min() == delta.max()  # A multiple of Phi_p.
            if a % 2 == b % 2 == 0 and a*b and (a+b) % n:
                plain += 1
            total += 1
    assert plain == (p-1)*(p-2) and total == n*n-1
    return plain, total


def full_quadratic(factors):
    """Check the count of admissible x and the quadratic sum by direct Jacobi."""
    modulus = prod(q**e for q, e in factors)
    assert modulus % 8 == 7
    U = B = 0
    for x in range(2, modulus):
        ch = fmpz(x*(1-x)).jacobi(modulus)
        B += ch
        U += abs(ch)
    assert U == prod(q**(e-1)*(q-2) for q, e in factors)
    expected = 1
    for q, e in factors:
        sign = (-1)**(q//2)
        expected *= q**(e-1)*(-sign if e % 2 else q-2)
    assert B == expected and B % 4 == U % 4
    assert (B > 0) == (sum(e for q, e in factors) % 2 == 1)
    assert (abs(B) == 1) == all(e == 1 for q, e in factors)
    return U, B


def orbit(p):
    """Close the signed powers of two under inversion and x -> 1-x."""
    modulus = (1 << p)-1
    positive = {1 << i for i in range(1, p)}
    negative = {modulus-(1 << i) for i in range(p)}
    closure = positive | negative
    pending = list(closure)
    while pending:
        x = pending.pop()
        for y in (pow(x, -1, modulus), (1-x) % modulus):
            if y not in closure:
                closure.add(y)
                pending.append(y)
    terms = {x: fmpz(x*(1-x)).jacobi(modulus) for x in closure}
    assert 0 not in terms.values()
    epsilon = (-1)**(p//2)
    assert sum(terms[x] for x in positive) == 0
    assert sum(terms[x] for x in negative) == -epsilon
    assert len(closure) == 6*p-9 and sum(terms.values()) == 3-2*epsilon
    return len(closure), sum(terms.values())


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    plain = total = 0
    for p, primes in FACTORS.items():
        assert fmpz(p).is_prime() and all(fmpz(q).is_prime() for q in primes)
        assert len(set(primes)) == len(primes) and prod(primes) == (1 << p)-1
        one, two = all_sums(p, primes)
        plain += one
        total += two
        if p <= 19:
            print("Direct p, U, B", p, *full_quadratic([(q, 1) for q in primes]))
        print("p, factors, order-p, all, sign", p, primes, one, two, (-1)**len(primes))
    for factors in ([(7, 3)], [(7, 2), (23, 1)], [(7, 1), (17, 2)]):
        print("Repeated factors, U, B", factors, *full_quadratic(factors))
    checked = [p for p in range(5, 1024) if fmpz(p).is_prime()]
    for p in checked:
        orbit(p)
    assert (plain, total, len(checked)) == (3752, 16958, 170)
    print("Plain, total pairs, closures", plain, total, len(checked))
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
