"""Small, independent controls for the Lucas–Lehmer order and Jacobi arguments."""
import json
from math import gcd, prod


def factors(n):
    """Prime factors with multiplicity by trial division."""
    result = []
    d = 2
    while d*d <= n:
        while n % d == 0:
            result.append(d)
            n //= d
        d += 1
    if n > 1:
        result.append(n)
    return result


def jacobi(a, m):
    sign = 1
    a %= m
    while a:
        while a % 2 == 0:
            a //= 2
            if m % 8 in (3, 5):
                sign = -sign
        if a % 4 == m % 4 == 3:
            sign = -sign
        a, m = m % a, a
    return sign if m == 1 else 0


def legendre(a, q):
    value = pow(a, (q-1)//2, q)
    return -1 if value == q-1 else value


def alpha_power(e, q):
    """Return (2 + t)^e as two coefficients with t^2 = 3 modulo q."""
    x, y = 1, 0
    for bit in bin(e)[2:]:
        x, y = (x*x + 3*y*y) % q, 2*x*y % q
        if bit == "1":
            x, y = (2*x + 3*y) % q, (x + 2*y) % q
    return x, y


def order(q):
    eps = legendre(3, q)
    assert eps in (-1, 1) and legendre(2, q) == 1
    n = q - eps
    assert alpha_power(n//2, q) == (eps % q, 0)
    assert alpha_power(n, q) == (1, 0)
    for prime in factors(n):
        if n % prime == 0 and alpha_power(n//prime, q) == (1, 0):
            n //= prime
    if n & (n-1) == 0:
        assert q % (2*n) == (1 if eps == 1 else n-1)
    return n


def check(p, counts):
    m = (1 << p) - 1
    primes = factors(m)
    orders = {q: order(q) for q in set(primes)}
    assert prod(primes) == m
    counts["factor_occurrences"] += len(primes)
    zero_steps = []
    s = 4
    previous_product = 1
    first_factor_step = None
    for k in range(2*p + 1):
        if s == 0:
            zero_steps.append(k)
        if first_factor_step is None and 1 < gcd(s, m) < m:
            first_factor_step = k
        for q, n in orders.items():
            assert (s % q == 0) == (n == 1 << (k+2))
            assert ((s-2) % q == 0) == ((1 << k) % n == 0)
            assert ((s+2) % q == 0) == (n == 1 << (k+1))
            counts["order_checks"] += 3
        if k:
            assert (s+2) % m == previous*previous % m
            assert (s-2) % m == 12*previous_product % m
            previous_product = previous_product * previous*previous % m
            for offset, expected in [(-2, -1), (2, 1)]:
                value = s + offset
                symbol = jacobi(value, m)
                assert symbol == prod(legendre(value, q) for q in primes)
                assert symbol == (expected if gcd(value, m) == 1 else 0)
                counts["jacobi_checks"] += 1
                if symbol == 0:
                    counts["zero_symbols"] += 1
        previous, s = s, (s*s - 2) % m
    assert zero_steps == ([p-2] if len(primes) == 1 else [])
    return dict(p=p, prime_factors=primes, zero_steps=zero_steps,
                first_proper_gcd_with_trace=first_factor_step)


def witness(m, i, offset, expected):
    s = 4
    for _ in range(i):
        s = (s*s - 2) % m
    factor = gcd(s + offset, m)
    assert factor == expected and 1 < factor < m and jacobi(s + offset, m) == 0
    q = factors(factor)[0]
    return dict(modulus=m, step=i, trace=s, offset=offset, gcd=factor,
                q=q, legendre_3=legendre(3, q), alpha_order=order(q))


def main():
    counts = dict(factor_occurrences=0, order_checks=0, jacobi_checks=0, zero_symbols=0)
    rows = [check(p, counts) for p in range(3, 32, 2)]
    controls = [
        witness((1 << 9)-1, 2, 2, 7),
        witness((1 << 9)-1, 3, -2, 7),
        witness((1 << 21)-1, 2, 2, 49),
        # The last example isolates the q-1 branch, outside the odd-p theorem.
        witness((1 << 48)-1, 3, 2, 97),
    ]
    return dict(steps="0 through 2p inclusive", counts=counts, cases=rows,
                proper_factor_controls=controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions by running Python without -O.")
    print(json.dumps(main(), indent=2))
