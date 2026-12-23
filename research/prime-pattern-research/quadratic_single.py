"""One-layer controls for the square-target family and its base-two proof."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod

from flint import ctx, fmpz

from character import jacobi
from quadratic_section import signed_index
from quadratic_theta_block import positive_pairs, theta
from structure import primes_through


def two_factors(n, f):
    """After the order test, recover a possible pair of factors congruent to 1 mod f."""
    assert 1 < n < f**3 and (n-1) % f == 0
    product, total = divmod((n-1)//f, f)
    discriminant = total**2 - 4*product
    if not product or discriminant < 0:
        return False
    difference = isqrt(discriminant)
    if difference**2 != discriminant or (total-difference) % 2:
        return False
    u, v = (total-difference)//2, (total+difference)//2
    return u > 0 and (1+f*u)*(1+f*v) == n


def order_proof(n, f):
    assert f >= 4 and f & (f-1) == 0
    assert n % (2*f) == 1 and 1 < n < f**3
    return pow(2, (n-1)//4, n) == n-1 and not two_factors(n, f)


def small_norms():
    counts = Counter()
    examples = []
    for a in range(1, 512, 2):
        for z in range(1, isqrt((a*a-1)//2)+1):
            n = a*a-2*z*z
            if n % 16 != 1 or gcd(a, z) != 1:
                continue
            sign = jacobi(-2, a)
            if n == 1:
                assert sign == 1
                continue
            assert jacobi(z, n) == 1 and jacobi(a, n) == sign
            root = a*pow(z, -1, n) % n
            assert root**2 % n == 2 and jacobi(root, n) == sign
            pairs = theta(n)
            assert all((-1)**y == sign for x, y in pairs)
            if a % 8 != 7:
                counts["alternative norms"] += 1
                counts["even y controls"] += sum(y % 2 == 0 for x, y in pairs)
                continue
            assert sign == -1 and isqrt(n)**2 != n
            assert len(pairs) % 2 == positive_pairs(n) % 2
            counts["target norms"] += 1
            counts["representations"] += len(pairs)
            counts["imprimitive"] += sum(gcd(x, y) > 1 for x, y in pairs)
            prime = bool(fmpz(n).is_prime())
            if prime:
                assert len(pairs) == 1 and pow(2, (n-1)//4, n) == n-1
            elif len(pairs) % 2:
                counts["false parity"] += 1
                if len(examples) < 3:
                    examples.append((a, z, n, pairs))
    print("Coordinate controls", dict(counts), examples)


def group_checks(a, z, count, values):
    # Independently index the signed AP and look up odd x² in the square series.
    odd = {x*x for x in range(1, a, 2)}
    first, stop = -(count//2), (count+1)//2
    checks = 0
    for width in (1, 2, 3, 4, 5, 8):
        for residue in range(width):
            predicted = sum(v for s, v in values.items() if signed_index(s) % width == residue)
            direct = 0
            for i in range(first+(residue-first) % width, stop, width):
                n = a*a-2*(z*(1+4*i))**2
                direct += sum(n-8*y*y in odd for y in range(1, isqrt(n//8)+1, 2))
            assert predicted % 2 == direct % 2
            checks += 1
    return checks


def blocks():
    counts = Counter()
    for m in (4, 6, 8, 10, 12):
        f = 1 << m
        for count in range(2, 10):
            primes = primes_through(2*count)[1:]
            wheel = prod(primes)
            unit = isqrt(f)*prod(p for p in primes if p % 8 in (1, 7))
            for multiplier in range(1, min(8, isqrt(f))+1):
                a = multiplier*f-1
                if gcd(a, wheel) != 1:
                    continue
                for z in range(unit, isqrt(a*a//2)//(2*count-1)+1, unit):
                    if gcd(a, z) != 1 or a*a >= 2*z*z*(2*count+1)**2:
                        continue
                    numbers = {s: a*a-2*(z*s)**2 for s in range(1, 2*count, 2)}
                    assert all(n > 1 and gcd(n, wheel) == 1 for n in numbers.values())
                    assert all(gcd(left, right) == 1 for left, right in combinations(numbers.values(), 2))
                    values = {}
                    for s, n in numbers.items():
                        assert jacobi(a, n) == -1 and jacobi(z*s, n) == 1
                        prime = bool(fmpz(n).is_prime())
                        assert order_proof(n, f) == prime
                        counts["slots"] += 1
                        counts["primes"] += prime
                        if m <= 8:
                            values[s] = positive_pairs(n)
                            if values[s] % 2 and not prime:
                                counts["small false hits"] += 1
                    if values:
                        counts["group checks"] += group_checks(a, z, count, values)
                    counts["blocks"] += 1
    print("Small screened blocks", dict(counts))


def factor_controls():
    pairs = inputs = 0
    for m in (3, 4, 5, 6, 7, 8):
        f = 1 << m
        products = {(1+f*u)*(1+f*v) for u in range(1, f) for v in range(u, f//u+1)
                    if (1+f*u)*(1+f*v) < f**3}
        for n in range(1+f, f**3, f):
            assert two_factors(n, f) == (n in products)
            inputs += 1
        pairs += len(products)
    print("Discriminant inputs and positive products", inputs, pairs)


if __name__ == "__main__":
    ctx.threads = 1
    small_norms()
    blocks()
    factor_controls()
