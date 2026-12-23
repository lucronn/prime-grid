"""Check cubic sums, their lifts, and the folded mod-four criterion."""
from itertools import product
import json
from math import gcd, isqrt, prod

from flint import fmpz


def multiply(left, right):
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c - b * d


def cubic_table(x, p):
    roots = {1: 0, -x % p: 1, (x - 1) % p: 2}
    return [None] + [roots[pow(i, (p - 1) // 3, p)] for i in range(1, p)]


def jacobi(table):
    counts = [0, 0, 0]
    for i, a in enumerate(table):
        b = table[(1 - i) % len(table)]
        if a is not None and b is not None:
            counts[(a + b) % 3] += 1
    return counts[0] - counts[2], counts[1] - counts[2]


def lift(table, h):
    p = len(table)
    c = next(i for i in range(2, p) if pow(i, (p - 1) // h, p) != 1)

    def norm(a, b, d=0):
        if h == 2:
            return (a * a - c * b * b) % p
        return (a**3 + c * b**3 + c * c * d**3 - 3 * c * a * b * d) % p

    counts = [0, 0, 0]
    for z in product(range(p), repeat=h):
        other = (1 - z[0], *(-i for i in z[1:]))
        a = table[norm(*z)]
        b = table[norm(*other)]
        if a is not None and b is not None:
            counts[(a + b) % 3] += 1
    return counts[0] - counts[2], counts[1] - counts[2]


def factorizations(n):
    return [(int(q), int(e)) for q, e in fmpz(n).factor()]


def sum_checks():
    lifted = set()
    collision = None
    direct_count = squarefree = sign_matches = repeated = 0
    for x in [*range(3, 300, 6), 6561]:
        n = x * x - x + 1
        factors = factorizations(n)
        local = [(cubic_table(x, p), e) for p, e in factors]
        combined = (1, 0)
        traces = []
        for table, e in local:
            p = len(table)
            one = jacobi(table)
            if p <= 37 and (p, table[2]) not in lifted:
                lifted.add((p, table[2]))
                assert lift(table, 2) == multiply((-1, 0), multiply(one, one))
                assert lift(table, 3) == multiply(multiply(one, one), one)
            if e % 3 == 1:
                factor = one
            elif e % 3 == 2:
                factor = (one[0] - one[1], -one[1])
            else:
                factor = (p - 2, 0)
            combined = multiply(combined, multiply((p ** (e - 1), 0), factor))
            squares = {i * i % p for i in range(1, p)}
            terms = [(i**3 + 1) % p for i in range(p)]
            if e % 2:
                total = sum(1 if a in squares else -1 for a in terms if a)
            else:
                total = sum(1 for a in terms if a)
            traces.append(p ** (e - 1) * total)

        assert sum(e * table[2] for table, e in local) % 3 == 1
        if x < 300:
            def character(i):
                if gcd(i, n) != 1:
                    return None
                return sum(e * table[i % len(table)] for table, e in local) % 3

            direct = jacobi([character(i) for i in range(n)])
            assert direct == combined
            mixed = sum(fmpz((i**3 + 1) % n).jacobi(n) for i in range(n))
            assert mixed == prod(traces)
            direct_count += 1

        if len(factors) == 1 and factors[0][1] == 1:
            assert prod(traces) == x + 1
        if len(factors) >= 2:
            assert prod(traces) % 4 == 0
        if all(e == 1 for p, e in factors):
            sign = (-1) ** len(factors)
            assert combined == (sign * (1 - x), -sign * x)
            squarefree += 1
            sign_matches += int(len(factors) > 1 and sign == -1)
        else:
            repeated += 1
        if x == 6561:
            collision = {"X": x, "N": n, "factors": factors, "J": combined,
                         "predicted_prime_J": [x - 1, x], "local_traces": traces,
                         "S": prod(traces), "predicted_prime_S": x + 1,
                         "power": pow(2, (n - 1) // 3, n), "prime_power_target": n - x}
    return {"direct_sums": direct_count, "squarefree": squarefree,
            "repeated": repeated, "odd_factor_collisions": sign_matches,
            "lifted_characters_each_degree": len(lifted), "collision": collision}


def positive_representations(x, folded):
    """Primitive a²+3b²=N, with a odd and b even, without factoring N."""
    n = x * x - x + 1
    known = (x + 1) // 2
    if folded:
        residues, step = {known % 96, -known % 96}, 96
    else:
        residues, step = {1}, 2
    pairs = set()
    for start in residues:
        for a in range(start, x, step):
            value, rem = divmod(n - a * a, 3)
            if rem:
                continue
            b = isqrt(value)
            if b * b == value and b % 2 == 0 and gcd(a, b) == 1:
                pairs.add((a, b))
    return pairs


def slope_convergent(num, den, width):
    """Last continued-fraction convergent within the denominator bound."""
    previous_p, p = 0, 1
    previous_q, q = 1, 0
    while den:
        term, remainder = divmod(num, den)
        next_q = term * q + previous_q
        if next_q > width:
            break
        previous_p, p = p, term * p + previous_p
        previous_q, q = q, next_q
        num, den = den, remainder
    return p, q


def arc_representations(x):
    """Cover the ellipse with short arcs, then intersect seven lines per arc."""
    n = x * x - x + 1
    height = max(1, (x - 1) // 9)
    width = 1 << ((height.bit_length() - 1) // 3)
    scale = width * width
    pairs = set()
    arcs = 0
    for alpha, beta in ((1, 3), (3, 1)):
        limit = isqrt(n // (2 * alpha))
        for start in range(1, limit + 1, width):
            arcs += 1
            v0 = isqrt((n - alpha * start * start) * scale * scale // beta)
            num, den = -alpha * start * scale, beta * v0
            p, q = slope_convergent(num, den, width)
            assert abs(q * num - p * den) * width <= den
            center = q * v0 // scale - p * start
            coeff = alpha * q * q + beta * p * p
            for k in range(center - 3, center + 4):
                disc = coeff * n - alpha * beta * k * k
                if disc < 0:
                    continue
                root = isqrt(disc)
                if root * root != disc:
                    continue
                for sign in (-1, 1):
                    u, rem = divmod(-beta * p * k + sign * q * root, coeff)
                    if rem or u < start or u >= start + width or u > limit:
                        continue
                    v, rem = divmod(p * u + k, q)
                    if rem or v <= 0:
                        continue
                    a, b = (u, v) if alpha == 1 else (v, u)
                    if b % 2 == 0 and gcd(a, b) == 1:
                        assert a * a + 3 * b * b == n
                        pairs.add((a, b))
    return pairs, arcs


def representation_checks():
    tested = primes = prime_powers = repeated = 0
    sample = []
    largest = {}
    # Include the known triple collision and numbers with repeated factors.
    for x in [*range(9, 20001, 24), 120369, 541281, 799617]:
        n = x * x - x + 1
        factors = factorizations(n)
        if any(q % 24 != 1 for q, _ in factors):
            continue
        full = positive_representations(x, False)
        reduced = positive_representations(x, True)
        arcs, count = arc_representations(x)
        assert full == reduced == arcs
        assert len(reduced) == 2 ** (len(factors) - 1)
        assert ((x + 1) // 2, (x - 1) // 2) in full
        is_prime = bool(fmpz(n).is_prime())
        assert (len(reduced) % 2 == 1) == (len(factors) == 1)
        primes += int(is_prime)
        prime_powers += int(len(factors) == 1 and not is_prime)
        repeated += int(any(e > 1 for q, e in factors))
        tested += 1
        if x == 6561:
            sample = sorted(reduced)
        largest = {"X": x, "N": n, "arcs": count, "lines": 7 * count,
                   "representations": len(arcs)}
    assert len(sample) == 4
    return {"inputs": tested, "primes": primes, "prime_power_composites": prime_powers,
            "repeated_inputs": repeated, "collision_representations": sample,
            "largest": largest}


if __name__ == "__main__":
    print(json.dumps({"sums": sum_checks(), "representations": representation_checks()}, indent=2))
