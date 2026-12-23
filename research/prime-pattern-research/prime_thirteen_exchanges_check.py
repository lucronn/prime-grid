"""Independent integer check of the five- and six-term ideal exchanges.

If n terms change and the first n-1 power sums agree, the new positions b
in row units satisfy F(b) = C != 0, F(X) = prod(X-a) for the old positions.
At each denominator prime, v_p(C) = n v_p(b) < 0, so all b have the same
reduced denominator d. It divides the row step. Write T = C d^n, a unit at
each p dividing d. The numerator polynomial reduces to X^n - T modulo p.
Splitting forces p = 1 mod n unless p divides n.

For n=5, at p=5 all numerators are r mod 5. Their square and cube sums
mod 25 give 2 d sum(a) = 5r and 3 d sum(a) = 10r, impossible for a unit.
For n=6, six odd squares cannot sum to 0 mod 4. At p=3 the sum of
(numerator^2 - 1)^2 is both 0 and 6 mod 9 by the second and fourth sums.
"""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, prod


def factors(value):
    result = Counter()
    for p in range(2, isqrt(value) + 1):
        while value % p == 0:
            value //= p
            result[p] += 1
    if value > 1:
        result[value] += 1
    return result


def denominators(n):
    result = set()
    for m in range(1, 1490):
        allowed = {1}
        for p, e in factors(30030 * m).items():
            if p % n == 1:
                allowed = {d * p**j for d in allowed for j in range(e + 1)}
        result.update(allowed)
    return sorted(result)


def shapes(n):
    for tail in combinations(range(1, 13), n - 1):
        a = (0, *tail)
        reflected = tuple(a[-1] - x for x in reversed(a))
        if a <= reflected:
            yield a, a == reflected


def level_bound(a):
    """A horizontal line meeting F n times must hit every lobe of its sign."""
    bounds = []
    for lo, hi in zip(a, a[1:]):
        others = (max(abs(lo - x), abs(hi - x)) for x in a if x not in (lo, hi))
        # Four times |F| on this gap, using (t-lo)(hi-t) <= (hi-lo)^2/4.
        bounds.append((hi - lo)**2 * prod(others))
    return max(min(bounds[::2]), min(bounds[1::2]))


def forced_divisor(a, p):
    """Return a factor of d*T using the sizes of nonzero fibers of F mod p."""
    counts = [0] * p
    for x in range(p):
        value, slope = 1, 0
        for r in a:
            value, slope = value * (x - r), slope * (x - r) + value
        value %= p
        if value == 0:
            continue
        multiplicity = 1
        if slope % p == 0:
            # Coefficients of F(x+t) retain multiplicities in small characteristic.
            coeffs = [1]
            for r in a:
                coeffs = [u * (x - r) + v for u, v in zip(coeffs + [0], [0] + coeffs)]
            multiplicity = next(j for j in range(1, len(a) + 1) if coeffs[j] % p)
        counts[value] += multiplicity
        if counts[value] == len(a):
            return 1
    if p % len(a) == 1:  # d might absorb this prime.
        return p
    # Otherwise p|T, so old and new positions agree as multisets mod p.
    # Evaluate F at a new root in the most populated residue class.
    return p ** max(Counter(x % p for x in a).values())


def sieve(rows, max_d, limit):
    primes = [p for p in range(2, limit + 1) if factors(p) == {p: 1}]
    survivors = []
    last = 0
    for a in rows:
        bound = level_bound(a) * max_d ** (len(a) + 1)
        divisor = 1
        for p in primes:
            divisor *= forced_divisor(a, p)
            if 4 * divisor > bound:
                last = max(last, p)
                break
        else:
            survivors.append(a)
    print(f"Forced divisors excluded {len(rows) - len(survivors)}/{len(rows)} through {last}")
    return survivors


def multiply(left, right):
    """Eisenstein integers in the basis 1, w with w^2+w+1=0."""
    a, b = left
    c, d = right
    return a*c - b*d, a*d + b*c - b*d


def split_prime(p):
    for a in range(1, isqrt(4*p // 3) + 1):
        disc = 4*p - 3*a*a
        b = (a + isqrt(disc)) // 2
        if a*a - a*b + b*b == p:
            return (a, b), (a - b, -b)
    raise AssertionError(p)


def triples(d):
    """All reduced triples of sum 19d and sum of squares 181d^2.

    Writing a=x-z, b=y-z gives a^2-ab+b^2 = 91d^2. Every prime in
    this norm splits. In the Euclidean Eisenstein ring a solution takes
    the whole exponent on one side of each conjugate pair. Taking both
    sides would give p|a,b, hence p|d and p|x,y,z since p differs from 3.
    """
    elements = {(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)}
    norm = factors(d)
    for p in norm:
        norm[p] *= 2
    norm.update([7, 13])
    for p, exponent in norm.items():
        powers = []
        for base in split_prime(p):
            power = (1, 0)
            for _ in range(exponent):
                power = multiply(power, base)
            powers.append(power)
        elements = {multiply(x, y) for x in elements for y in powers}
    assert len(elements) == 6 * 2**len(norm)
    for a, b in elements:
        z, remainder = divmod(19*d - a - b, 3)
        x, y = z + a, z + b
        if not remainder and x < y < z and all(gcd(t, d) == 1 for t in (x, y, z)):
            assert x*x + y*y + z*z == 181*d*d
            yield x, y, z


def check_exception(ds):
    # F = G(G-72), G=X^3-19X^2+90X. A split translate thus consists
    # of two triples with these same first two sums. Their products add to 72.
    count = 0
    matches = []
    for d in ds:
        products = {prod(t): t for t in triples(d)}
        # The norm is (a+b)^2 = 1 mod 3, so precisely one of each pair
        # +/- gives integral z. Equal entries would make the norm a
        # square, so every unordered triple occurs in six permutations.
        assert len(products) == 2 ** (len(factors(91*d)) - 1)
        count += len(products)
        for u, t in products.items():
            v = 72*d**3 - u
            if v > u and v in products:
                matches.append((d, t, products[v]))
    assert matches == [(1, (0, 9, 10), (1, 6, 12))], matches
    print(f"Exceptional shape: {count} primitive triples, only the original pair")


def moments(radii):
    return sum(x*x for x in radii), sum(x**4 for x in radii)


def recover(u, v, squares):
    """Recover absolute radii from u=x+y+z, v=-x+y+z and their squares."""
    if (u - v) % 2:
        return None
    x, total = (u - v) // 2, (u + v) // 2
    disc = 2 * (squares - x*x) - total*total
    if disc < 0 or isqrt(disc)**2 != disc or (total - isqrt(disc)) % 2:
        return None
    y = (total - isqrt(disc)) // 2
    return tuple(sorted((abs(x), abs(y), abs(total - y))))


def check_symmetric(rows, ds):
    """Even centered polynomials give three pairs about the original center.

    Use doubled distances so all scaled radii are integral. The product
    of the four signed sums up to sign has magnitude |A^2 - 2B| d^4,
    where A,B are the original square and fourth sums of the radii.
    For p|d all new radii are units, so at most one signed sum vanishes
    mod p. Thus some sum carries the whole p^(4e), e=v_p(d). Every sum
    has magnitude <= d sqrt(3A). For the surviving nontrivial d, the
    two largest prime powers must be carried by distinct signed sums.
    """
    radii = [tuple(2*x - a[-1] for x in a[3:]) for a in rows]
    test = [(a, b, c) for a, b, c in radii if a + b != c]
    bound = 3 * max(moments(r)[0] for r in test)
    pairs = {}
    for d in ds[1:]:
        powers = sorted((p**(4*e) for p, e in factors(d).items()), reverse=True)
        if powers[0]**2 <= bound*d*d:
            first, second = powers[:2]
            assert (first * second)**2 > bound*d*d
            pairs[d] = first, second
    assert sorted(pairs) == [53599, 63973, 104377, 121303]
    attempts = 0
    for r in test:
        a, b = moments(r)
        integral = [s for s in combinations(range(1, isqrt(a) + 1), 3) if moments(s) == (a, b)]
        assert integral == [r], integral
        for d, (first, second) in pairs.items():
            cap = isqrt(3*a*d*d)
            for u, v in product(range(first, cap+1, first), range(second, cap+1, second)):
                # Flip signs to make the first sum positive. The other
                # differs in one sign after possibly negating it.
                for signed in (v, -v):
                    attempts += 1
                    candidate = recover(u, signed, a*d*d)
                    if candidate:
                        assert moments(candidate)[1] != b*d**4, (r, d, candidate)
    print(f"Symmetric: checked {len(test)} shapes, {attempts} signed pairs, "
          f"excluded {len(rows) - len(test)} known a+b=c shapes from the claim")


def controls():
    left = (-9, -5, -1, 7, 8)
    right = tuple(-x for x in left)
    assert {prod(x - a for a in left) for x in right} == {5040}
    assert prod(right[0] + 1 - a for a in left) != 5040
    for p in range(2, 350):
        if factors(p) == {p: 1}:
            assert 5040 % forced_divisor(left, p) == 0
    assert moments((6, 23, 25)) == moments((10, 19, 27))
    assert recover(56, 36, 1190) == (10, 19, 27)
    assert recover(56, 36, 1191) is None
    assert moments((13, 26, 39)) == moments((6, 31, 37))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    controls()
    five = [a for a, _ in shapes(5)]
    six = list(shapes(6))
    asymmetric = [a for a, symmetric in six if not symmetric]
    symmetric = [a for a, symmetric in six if symmetric]
    assert (len(five), len(asymmetric), len(symmetric)) == (255, 376, 40)
    ds5, ds6 = denominators(5), denominators(6)
    assert (len(ds5), max(ds5), len(ds6), max(ds6)) == (129, 16291, 577, 135499)
    print(f"Steps 30030*m, m=1..1489: {len(ds5)} five-term and {len(ds6)} six-term denominators")
    assert not sieve(five, max(ds5), 349)
    assert sieve(asymmetric, max(ds6), 113) == [(0, 1, 6, 9, 10, 12)]
    check_exception(ds6)
    check_symmetric(symmetric, ds6)
    print("Independent checks passed")


if __name__ == "__main__":
    main()
