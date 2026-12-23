"""Small integer and circuit controls for nearly split and sparse square chains."""

from collections import Counter
from itertools import product
from math import factorial, isqrt, prod


def primes(limit):
    return [p for p in range(2, limit+1) if all(p % d for d in range(2, isqrt(p)+1))]


def inverse_tree(chain):
    """Count paths with multiplicities, keeping integer children only."""
    paths = Counter([0])
    for c in reversed(chain):
        previous = Counter()
        for y, count in paths.items():
            if c+y < 0:
                continue
            x = isqrt(c+y)
            if x*x == c+y:
                previous[x] += count
                previous[-x] += count
        paths = previous
    return paths


def evaluate(chain, x):
    for c in chain:
        x = x*x-c
    return x


def first_coefficient(chain):
    """Track constant and lowest positive-degree term of the running composition."""
    value, lead = 0, 1
    for c in chain:
        lead = 2*value*lead if value else lead*lead
        value = value*value-c
    return value or lead


def expanded(chain):
    """Independent check by composing full polynomials from the outside inward."""
    coefficients = [0, 1]
    for c in reversed(chain):
        result = [0]*(2*len(coefficients)-1)
        for a in reversed(coefficients):
            # Horner substitution of x^2-c. The extra leading terms stay zero.
            result = [-c*result[0]+a, -c*result[1]] + [
                u-c*v for u, v in zip(result, result[2:])]
        coefficients = result
    return next(a for a in coefficients if a)


def check(chain, paths, verify_expansion=False):
    k = len(chain)
    m = len(paths)
    deficit = (1 << k)-sum(paths.values())
    assert 0 < m <= sum(paths.values()) <= 1 << k
    assert all(evaluate(chain, x) == 0 for x in paths)
    checks = Counter(chains=1, repeated=int(m < sum(paths.values())),
                     incomplete=int(deficit > 0), split=int(deficit == 0))
    if m > 1:
        j = (m-1).bit_length()-1
        size = factorial(1 << j)
        assert max(abs(evaluate(chain[:j], x)) for x in paths) >= size
        assert max(map(abs, chain[j:])) >= size*(size-1)
        checks["height"] += 1

    for j, c in enumerate(chain, 1):
        if not deficit:
            assert c % factorial(1 << (j-1)) == 0
            assert c % (1 << ((1 << j)-2)) == 0
            checks["full_coefficients"] += 1
        for p in primes((1 << (j-1))-deficit):
            if p == 2:
                continue
            s = (p+deficit-1).bit_length()
            assert c % (p**(1 << (j-s))) == 0
            checks["near" if deficit else "full"] += 1

    tails = [first_coefficient(chain[i:]) for i in range(k)]
    if verify_expansion:
        assert tails == [expanded(chain[i:]) for i in range(k)]
        checks["expanded"] += k
    assert all(tails)
    value = prod(tails)
    assert value % factorial(m-1)**2 == 0
    if m >= 6 and m % 2 == 0:
        assert value % factorial(m)**2 == 0
        checks["upgrade"] += 1
    for p in primes(m-1):
        for j in range(k):
            if m < p+(1 << j):
                break
            assert any(t % p == 0 for t in tails[j:])
            checks["suffix"] += 1
    return checks


def lifted_examples():
    full = (65, 1696, 1440**2)
    assert sorted(inverse_tree(full)) == [-11, -9, -7, -3, 3, 7, 9, 11]
    yield full
    # The original branches and the extra pair +-r all hit the new target.
    for r in range(13, 40, 2):
        y = evaluate(full, r)
        assert y % 2 == 0
        partial = full[:-1]+(full[-1]+y//2, (y//2)**2)
        assert len(inverse_tree(partial)) >= 10
        yield partial
        yield partial+(0,)
    for chain in ((2, 4), (5, 16), full):
        for scale in (2, 3, 5, 7, 11):
            yield tuple(c*scale**(1 << j) for j, c in enumerate(chain, 1))
    for x in range(2, 12):
        yield (x, x*x, 0, 0)


def replay():
    stats = Counter()
    for k in range(1, 6):
        for prefix in product(range(-1, 7), repeat=k-1):
            for c in (0, 1, 4, 9, 16):
                chain = prefix+(c,)
                paths = inverse_tree(chain)
                # From |x| >= 5 the value increases in absolute value forever here.
                assert set(paths) == {x for x in range(-4, 5) if not evaluate(chain, x)}
                stats["enumerated"] += 1
                if paths:
                    stats.update(check(chain, paths, k <= 3))
    for chain in lifted_examples():
        stats.update(check(chain, inverse_tree(chain), True))
    assert abs(prod(first_coefficient((5, 16)[i:]) for i in range(2))) == 144
    assert first_coefficient((1, 0)) == 1
    print("Chain checks", dict(stats))

    # A chain of degree >= 2^b+1 with that many distinct roots needs a
    # coefficient above (2b-4)*2^b bits. A fresh additive gate also costs height.
    b = 48
    cutoff = 1 << b
    low = (2*b-4)*cutoff
    assert (1 << (56-2))*(1+1/32) < low
    print("Coefficient bit lower bound, decimal TB", low, low/(8*10**12))


if __name__ == "__main__":
    replay()
