"""Small-extension and permutation tests for the principal phase count."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from math import factorial, gcd, prod

from flint import fmpz, fq_default_ctx

from grid_heritage_phase import combine, field_counts, predicted, root_indices


def principal(n, k):
    return ((n-1)**k-(-1)**k)//n


def check_coefficients(n, primes):
    """Compare two expansions before the first denominator and at it."""
    first = min(primes)
    limit = first+3
    raw = [Fraction(1)]
    counts = [principal(n, k) for k in range(1, limit+1)]
    numerator = 1
    denominator = 1
    for k in range(1, limit+1):
        raw.append(sum(x*y for x, y in zip(counts, reversed(raw)))/k)
        numerator *= 1+(k-1)*n
        rest = k
        for p in primes:
            while rest % p == 0:
                rest //= p
        denominator *= k//rest
        assert Fraction(numerator, factorial(k)).denominator == denominator
        if k <= first:
            assert raw[k].denominator == (first if k == first else 1)
    return limit


def check_extensions(n):
    stats = Counter()
    for p, degree in [(2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 4), (7, 2)]:
        assert n % p
        size = p**degree
        field = fq_default_ctx(p, degree, "x")
        elements = [field(list(c)) for c in product(range(p), repeat=degree)]
        powers = {x**n for x in elements if not x.is_zero()}
        misses = 0
        values = set()
        for t in elements + [None]:
            if t is None:
                top, bottom = field(1), field(1-n)
            else:
                top, bottom = 1+t, 1-(n-1)*t
            if not top.is_zero() and not bottom.is_zero():
                value = top/bottom
                values.add(value)
                misses += int(value not in powers)
        assert len(values) == size-1
        divisor = gcd(n, size-1)
        assert misses == size-1-(size-1)//divisor
        stats["field pairs"] += 1
        stats["all soluble"] += int(misses == 0)
        stats["field values"] += len(values)
        stats["missing roots"] += misses
    return stats


def fourier_counts(base, m, k):
    """Invert the prime prediction in Z[X]/(X^(m/2)+1) at the constant term."""
    n = base**(m//2)+1
    tuples = list(product(range(m), repeat=k))
    spectrum = [(a, predicted(base, m, a, -1)) for a in tuples if any(a)]
    counts = {}
    for b in tuples:
        out = principal(n, k)
        for a, poly in spectrum:
            index = sum(x*y for x, y in zip(a, b)) % m
            term = poly[index % (m//2)]
            out += term if index < m//2 else -term
        counts[b], rem = divmod(out, m**k)
        assert rem == 0
    return counts


def cycles(permutation):
    used = set()
    for i in permutation:
        if i in used:
            continue
        block = []
        while i not in used:
            used.add(i)
            block.append(i)
            i = permutation[i]
        yield block


def correction(n, m, factors):
    """Powers whose signed sum gives N times the principal offset."""
    terms = Counter({(n-1)//m: 1})
    for selected in product((0, 1), repeat=len(factors)):
        if any(selected):
            sign = (-1)**sum(selected)
            x = prod(q-1 for use, q in zip(selected, factors) if use)
            terms[-sign*x//m] += sign
    return terms


def falling(x, counts):
    return prod(x-j for count in counts for j in range(count))


def check_symmetries(base, m, limit, factors):
    n = base**(m//2)+1
    logs = {q: root_indices(base, m, q) for q in factors}
    phases = {v: sum(logs[q][v] for q in factors) % m for v in range(1, limit+1)}
    assert min(factors) > limit
    terms = correction(n, m, factors)
    eta = (-1)**(len(factors)+1)
    stats = Counter()
    actual = {}
    prime = {}
    for k in range(1, limit+1):
        prime[k] = fourier_counts(base, m, k)
        actual[k] = Counter({(0,)*k: 1})
        for q in factors:
            actual[k] = combine(actual[k], field_counts(logs[q], k), m)
        choices = [tuple(cycles(p)) for p in permutations(range(k))]
        for weights in combinations_with_replacement(range(1, limit+1), k):
            if sum(weights) > limit:
                continue
            for colors in prime[k]:
                value = reference = 0
                for blocks in choices:
                    if any(len({colors[i] for i in block}) > 1 for block in blocks):
                        continue
                    bins = tuple((colors[b[0]]+phases[sum(weights[i] for i in b)]) % m
                                 for b in blocks)
                    h = len(blocks)
                    value += (-1)**(k-h)*prime[h][bins]
                    reference += (-1)**(k-h)*eta**(h-1)*actual[h][bins]
                counts = Counter(colors).values()
                extra = sum(c*falling(x, counts) for x, c in terms.items())
                assert n*(value-reference) == extra
                symmetry = prod(factorial(v) for v in Counter(zip(colors, weights)).values())
                assert value % symmetry == 0
                assert 0 <= value <= falling((n-1)//m, counts)
                stats["orbit bins"] += 1
                stats["nontrivial symmetry"] += int(symmetry > 1)
                stats["weighted"] += int(max(weights) > 1)
    return stats


if __name__ == "__main__":
    total = Counter()
    for base, m, limit in [(8, 4, 4), (16, 4, 2), (32, 4, 4),
                           (72, 4, 4), (8, 8, 3), (8, 16, 2)]:
        n = base**(m//2)+1
        factors = [int(q) for q, e in fmpz(n).factor() for _ in range(e)]
        assert prod(factors) == n and all(fmpz(q).is_prime() for q in factors)
        total["series coefficients"] += check_coefficients(n, set(factors))
        total.update(check_extensions(n))
        total.update(check_symmetries(base, m, limit, factors))
    print(dict(total))
