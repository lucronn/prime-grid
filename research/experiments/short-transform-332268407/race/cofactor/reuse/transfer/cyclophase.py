"""Predict p-th residue symbols for Phi_d(2) and replay small local checks."""
from math import gcd, isqrt, prod
from pathlib import Path
import json
import sys


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n)+1))


def divisors(n):
    return [j for j in range(1, n+1) if n % j == 0]


def mobius(n):
    sign = 1
    for j in range(2, n+1):
        if n % j == 0:
            n //= j
            if n % j == 0:
                return 0
            sign = -sign
    return sign


def cyclotomic_bases(limit):
    bases = {}
    for d in range(1, limit+1):
        denominator = prod(bases[j] for j in divisors(d) if j < d)
        bases[d], remainder = divmod(2**d-1, denominator)
        assert remainder == 0
    return bases


def cyclic_product(x, y, modulus):
    d = len(x)
    result = [0]*d
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            result[(i+j) % d] += u*v
    return [a % modulus for a in result]


def phase(p, d):
    """Exponent of the product symbol, for a prime p >= 5 and d > 1 prime to p."""
    if p < 5 or d <= 1 or gcd(p, d) != 1:
        raise ValueError("Require prime p >= 5, d > 1 and gcd(p,d) = 1")
    modulus = p*p
    base = [2] + [0]*(d-1)
    base[pow(p, -1, d)] = -1
    value = [1] + [0]*(d-1)
    for bit in bin(p)[2:]:
        value = cyclic_product(value, value, modulus)
        if bit == "1":
            value = cyclic_product(value, base, modulus)
    value[0] -= 2
    value[1] += 1
    assert all(u % p == 0 for u in value)
    quotient = [u//p for u in value]
    # This inverse is for evaluation at a primitive d-th root.
    inverse_d = pow(d, -1, p)
    inverse = [(d-1-j)*inverse_d % p for j in range(d)]
    coefficients = cyclic_product(quotient, inverse, p)
    weights = [(j, j*mobius(d//j)) for j in divisors(d)]
    trace = [sum(w for j, w in weights if i % j == 0) for i in range(d)]
    return sum(x*t for x, t in zip(coefficients, trace)) % p


def jacobi(a, n):
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def predict(p, d, a):
    exponent = phase(p, d)
    # Reciprocity for odd a = Phi_d(2), M = -1 mod 4.
    sign = jacobi((pow(2, p, a)-1) % a, a)
    if a % 4 == 3:
        sign = -sign
    assert sign in (-1, 1)
    half = exponent * pow(2, -1, p) % p
    if d == 2:
        fermat = (pow(3, p-1, p*p)-1)//p
        assert half == 3*fermat*pow(4, -1, p) % p and sign == -1
    return [d, a, exponent, sign, half]


def factors(p):
    """Factor only small composites and verify the prime controls by LL."""
    n = 2**p - 1
    x = 4
    for _ in range(p-2):
        x = (x*x-2) % n
    if not x:
        return [(n, 1)]
    assert p <= 43
    result = []
    q = 2*p+1
    while q*q <= n:
        if n % q == 0:
            multiplicity = 0
            while n % q == 0:
                n //= q
                multiplicity += 1
            result.append((q, multiplicity))
        q += 2*p
    if n > 1:
        result.append((n, 1))
    assert all(prime(q) for q, _ in result)
    assert prod(q**e for q, e in result) == 2**p-1
    return result


def check(p, bases):
    n = 2**p - 1
    local_factors = factors(p)
    logs = {q: {pow(2, j, q): j for j in range(p)} for q, _ in local_factors}
    assert all(len(table) == p for table in logs.values())
    checks = 0
    matches = []
    ramified = []
    for d, a in bases.items():
        if d == 1 or d % p == 0:
            try:
                phase(p, d)
            except ValueError:
                continue
            raise AssertionError((p, d))
        assert gcd(a, n) == 1
        _, _, expected, sign, half = predict(p, d, a)
        if a % p == 0:
            ramified.append([d, a, expected])
        total = 0
        local_sign = 1
        for q, e in local_factors:
            assert (q-1) % (2*p) == 0
            symbol = pow(a, (q-1)//p, q)
            total += e*logs[q][symbol]
            legendre = pow(a, (q-1)//2, q)
            assert legendre in (1, q-1)
            if legendre == q-1:
                local_sign *= (-1)**e
        assert (total % p, local_sign) == (expected, sign), (p, d)
        if pow(a, (n-1)//(2*p), n) == sign*pow(2, half, n) % n:
            matches.append([d, a, a % n])
        checks += 1
    if local_factors == [(n, 1)]:
        assert len(matches) == checks
    return dict(p=p, factors=len(local_factors), local_products=checks,
                direct_half_matches=len(matches), p_divides_base=ramified,
                composite_matches=matches if len(local_factors) > 1 else [])


def exceptional_indices():
    bases = cyclotomic_bases(253)
    checked = 0
    nonunits = []
    for p in (5, 7, 11):
        n = 2**p-1
        for d in range(p, 254, p):
            b = d//p
            if b % p == 0:
                while b % p == 0:
                    b //= p
                expected = p if b == 1 else 1
            elif b == 1:
                expected = 0
            else:
                primes = [j for j in divisors(b) if prime(j)]
                numerator = primes[0] if len(primes) == 1 else 1
                expected = numerator*pow(bases[b], -1, n) % n
            assert bases[d] % n == expected
            if gcd(expected, n) > 1:
                nonunits.append([p, d, gcd(expected, n)])
            checked += 1
    return dict(checked=checked, nonunits=nonunits)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    bases = cyclotomic_bases(32)
    small = [p for p in range(5, 44) if prime(p)] + [61, 89, 107, 127, 521]
    controls = [check(p, bases) for p in small]
    targets = {}
    indices = (2, 3, 4, 5, 7, 8, 9, 10, 12, 14, 24)
    for p in (332268407, 337223773):
        assert prime(p)
        targets[str(p)] = [predict(p, d, bases[d]) for d in indices]
    result = dict(controls=controls, target_columns=["d", "base", "phase", "sign", "half"],
                  targets=targets, exceptional_indices=exceptional_indices())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == result
    for composite in (False, True):
        rows = [row for row in controls if (row["factors"] > 1) == composite]
        print("composite" if composite else "prime", len(rows),
              sum(row["local_products"] for row in rows),
              sum(row["direct_half_matches"] for row in rows),
              sum(len(row["p_divides_base"]) for row in rows))


if __name__ == "__main__":
    main()
