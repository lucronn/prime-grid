"""Exhaust the low-norm square-root screen defined in roots.md."""

from collections import defaultdict
from itertools import permutations, product
from math import gcd, isqrt


def vectors(dimension, budget):
    if dimension == 0:
        yield (), 0
        return
    limit = isqrt(budget)
    for a in range(-limit, limit + 1):
        for rest, cost in vectors(dimension - 1, budget - a*a):
            yield (a, *rest), cost + a*a


def search(base, degree):
    modulus = base**degree + 1
    buckets = defaultdict(list)
    total = checked = 0
    factors = set()
    for vector, cost in vectors(degree, base + 1):
        total += 1
        value = 0
        for a in reversed(vector):
            value = base * value + a
        if value <= 0 or gcd(value, modulus) != 1:
            continue  # retain one sign per unit vector
        bucket = buckets[value**2 % modulus]
        for other, old_cost in bucket:
            if cost + old_cost > base + 1:
                continue
            checked += 1
            if cost + old_cost <= base:
                raise AssertionError((base, degree, value, other, cost + old_cost))
            divisor = gcd(value - other, modulus)
            assert 1 < divisor < modulus and modulus % divisor == 0
            factors.add(divisor)
        bucket.append((value, cost))
    return total, checked, factors


def pell_check():
    """Out-of-sample Pell recurrence and direct gcd, without vector search."""
    u, v = 1, 0
    bases = set()
    for _ in range(48):
        u, v = 3*u + 4*v, 2*u + 3*v
        assert u*u - 2*v*v == 1
        for a in (u - v, -u - v):
            x = 2 * (a*a + v*v)
            root = a*(1 - x) + v*x*x*(1 + x)
            n = x**4 + 1
            assert x % 4 == 2 and root*root % n == 1
            left, right = gcd(root - 1, n), gcd(root + 1, n)
            assert min(left, right) > 1 and left * right == n
            bases.add(x)
    assert len(bases) == 96 and {x for x in bases if x <= 64} == {10, 58}
    print("Pell pairs verified:", len(bases), "largest modulus bits:", (max(bases)**4+1).bit_length())


def quartic_norm(vector):
    """Determinant in the basis 1, X, X^2, X^3 with X^4 = -1."""
    columns = [vector]
    for _ in range(3):
        a, b, c, d = columns[-1]
        columns.append((-d, a, b, c))
    total = 0
    for order in permutations(range(4)):
        term = 1
        for i, row in enumerate(order):
            term *= columns[i][row]
            for prior in order[:i]:
                if prior > row:
                    term *= -1
        total += term
    return total


def single_carry_check():
    squares = set()
    for a, b, c, d in product(range(16), repeat=4):
        coefficients = (a*a - 2*b*d - c*c, 2*a*b - 2*c*d,
                        2*a*c + b*b - d*d, 2*a*d + 2*b*c)
        squares.add(tuple(k % 16 for k in coefficients))
    exceptions = []
    for index in range(4):
        for sign in (-1, 1):
            target = [1, 0, 0, 0]
            if index == 3:
                target[0] += sign
            else:
                target[index + 1] -= sign
            if tuple(k % 16 for k in target) in squares:
                exceptions.append((index, sign))
    assert exceptions == [(3, -1), (3, 1)]
    witnesses = set()
    for x in range(16, 257, 16):
        norm = quartic_norm((2, 0, 0, x))
        assert norm == 16 + x**4 and isqrt(norm)**2 < norm
        # The other target is -x X^3. A nonsquare at any eighth root
        # modulo an odd prime disproves the integral square identity.
        for q in range(9, 10000, 16):
            if any(q % p == 0 for p in range(2, isqrt(q) + 1)):
                continue
            if pow(x, (q - 1)//2, q) != 1:
                continue
            z = next(v for v in range(2, q) if pow(v, 4, q) == q - 1)
            assert pow(-x * z**3, (q - 1)//2, q) == q - 1
            witnesses.add(q)
            break
        else:
            raise AssertionError(f"no witness at {x}")
    print("Square residues:", len(squares), "exceptions:", exceptions, "witnesses:", sorted(witnesses))


def main():
    for degree in (2, 4):
        total = pairs = 0
        examples = {}
        for base in range(4, 65, 2):
            count, collisions, factors = search(base, degree)
            total += count
            pairs += collisions
            if factors:
                examples[base] = min(factors)
        print(f"d={degree}: {total} vectors, {pairs} boundary pairs, factors {examples}")

    for a in range(2, 101):
        x = 2 * a*a
        modulus = x*x + 1
        value = a * (1 - x)
        small, large = x - 2*a + 1, x + 2*a + 1
        assert small * large == modulus and small > 1
        assert value * value % modulus == 1
        assert {gcd(value - 1, modulus), gcd(value + 1, modulus)} == {small, large}
    print("99 boundary factorizations verified")
    pell_check()
    single_carry_check()
    print("Target coefficient ceiling:", isqrt((3 << 78) // (2 << 22)))


if __name__ == "__main__":
    main()
