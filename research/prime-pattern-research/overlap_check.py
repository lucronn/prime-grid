"""Permutation lifts, character bounds and factor-assisted controls for overlap.md."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, prod
from random import Random

from binary_rank import timed
from character import jacobi
from order_check import population, report
from structure import primes_through


def factor(n, primes):
    result = []
    for p in primes:
        if p*p > n:
            break
        exponent = 0
        while n % p == 0:
            exponent += 1
            n //= p
        if exponent:
            result.append((p, exponent))
    if n > 1:
        result.append((n, 1))
    return result


def local_bits(a, odd_factors):
    return sum((pow(a, (q-1)//2, q) == q-1) << i for i, q in enumerate(odd_factors))


def disagreement(x, y):
    return ((x & y).bit_count() + x.bit_count()*y.bit_count()) % 2


def transpositions(permutation):
    seen = set()
    swaps = []
    for i in range(len(permutation)):
        if i in seen:
            continue
        seen.add(i)
        j = permutation[i]
        while j != i:
            seen.add(j)
            swaps.append((i, j))
            j = permutation[j]
    return swaps[::-1]


def clifford(left, right):
    """Multiply the reflection words ghg^-1h^-1 in the real Clifford algebra."""
    word = left + right + left[::-1] + right[::-1]
    coefficients = {0: 1}
    for p, q in word:
        result = Counter()
        for mask, coefficient in coefficients.items():
            for index, orientation in ((p, 1), (q, -1)):
                sign = -1 if (mask >> (index+1)).bit_count() % 2 else 1
                result[mask ^ (1 << index)] += coefficient * orientation * sign
        coefficients = {mask: v for mask, v in result.items() if v}
    assert set(coefficients) == {0} and abs(coefficients[0]) == 2**(len(word)//2)
    return int(coefficients[0] < 0)


def common_minus(left, right):
    """One simultaneous (-1,-1) eigenline per bipartite joint orbit."""
    colors = [-1]*len(left)
    dimension = 0
    for root in range(len(left)):
        if colors[root] >= 0:
            continue
        colors[root] = 0
        stack = [root]
        consistent = True
        while stack:
            i = stack.pop()
            for j in (left[i], right[i]):
                if colors[j] < 0:
                    colors[j] = 1 - colors[i]
                    stack.append(j)
                elif colors[j] == colors[i]:
                    consistent = False
        dimension += consistent
    return dimension


def spin_controls(counts):
    for n in range(3, 66, 2):
        factors = factor(n, primes_through(11))
        odd = [q for q, e in factors if e % 2]
        radical = [q for q, _ in factors]
        powers = {q**j for q, e in factors for j in range(1, e+1)}
        units = [i for i in range(n) if gcd(n, i) == 1]
        signs = {a: local_bits(a, odd) for a in units}
        all_signs = {a: local_bits(a, radical) for a in units}
        assert all(jacobi(a, n) == (-1)**signs[a].bit_count() for a in units)
        rank = len(odd) - len(odd) % 2
        failures = sum(disagreement(signs[a], signs[b]) for a, b in product(units, repeat=2))
        assert failures * 2**(rank+1) == len(units)**2 * (2**rank-1)
        counts["unit_pairs"] += len(units)**2
        counts["mismatches"] += failures
        sets = {"full": range(n), "folded": range(n//2+1), "units": units,
                "axes": [i for i in range(n) if n//gcd(i, n) in powers]}
        for name, domain in sets.items():
            indices = {v: i for i, v in enumerate(domain)}
            permutations = {}
            words = {}
            for a in units:
                values = [a*v % n for v in domain]
                if name == "folded":
                    values = [min(v, n-v) for v in values]
                permutations[a] = [indices[v] for v in values]
                words[a] = transpositions(permutations[a])
            for a, b in combinations_with_replacement(units, 2):
                dot = common_minus(permutations[a], permutations[b])
                bit = (dot + len(words[a])*len(words[b])) % 2
                if n <= 9 or (n, a, b) == (15, 2, 7):
                    assert bit == clifford(words[a], words[b])
                    counts["clifford"] += 1
                target = disagreement(signs[a], signs[b])
                expected = 0
                if name == "axes":
                    expected = target
                if name == "units" and len(factors) == 2:
                    expected = disagreement(all_signs[a], all_signs[b])
                assert bit == expected
                counts[name + "_errors"] += (bit != target)*(1 if a == b else 2)


def query_controls():
    # For rank two use determinant on two-bit columns as the symplectic form.
    outcomes = []
    for x, y in product(range(8), repeat=2):
        passing = 0
        for i, vectors in enumerate(product(range(4), repeat=3)):
            a = b = 0
            for j, value in enumerate(vectors):
                if x >> j & 1:
                    a ^= value
                if y >> j & 1:
                    b ^= value
            if (a & 1)*(b >> 1) == (a >> 1)*(b & 1):
                passing |= 1 << i
        outcomes.append(passing)
    sizes = Counter((x & y).bit_count() for x, y in product(outcomes, repeat=2))
    assert min(sizes) >= 25
    print("two-query all-pass counts out of 64, strategy frequencies", dict(sizes))


def moment_controls():
    arguments = range(1, 8, 2)
    passed = 0
    for power in (2, 8):
        products = Counter({1: 1})
        for _ in range(power):
            updated = Counter()
            for v, count in products.items():
                for a in arguments:
                    updated[v*a] += count
            products = updated
        for step, start in product((4, 8, 32), (3, 5, 7, 9)):
            moduli = range(start, start + 64*step, step)
            direct = sum(sum(jacobi(a, d) for a in arguments)**power for d in moduli)
            expanded = 0
            for v, count in products.items():
                sign = -1 if v % 4 == start % 4 == 3 else 1
                partial = sign * sum(jacobi(d, v) for d in moduli)
                if isqrt(v)**2 != v:
                    assert partial**2 <= v*(1+v.bit_length())**2
                expanded += count*partial
            assert direct == expanded
            passed += 1
    print("moment expansions", passed)


def variance_control():
    primes = (3, 5, 7, 11, 13)
    period = prod(primes)
    flags = [gcd(i, period) == 1 for i in range(period)]
    for length in (1, 2, 31, 127, 1024):
        count = sum(flags[:length])
        first = second = 0
        for i in range(period):
            first += count
            second += count**2
            count += flags[(i+length) % period] - flags[i]
        prediction = sum((length-h)*prod(p-1 if h % p == 0 else p-2 for p in primes)
                         for h in range(1, length))
        assert second == first + 2*prediction and first == length*sum(flags)
        assert second*period - first*first <= first*period
    print("sieve shifts", 5*period)


def small_populations():
    cost, counts, totals = Counter(), Counter(), Counter()
    with timed(cost, "stage1"):
        rng = Random(20261216)

    def screen(initial, m, sign, cost, counts):
        with timed(cost, "stage1"):
            pairs = {n: [(2*rng.getrandbits(12)+1, 2*rng.getrandbits(12)+1)
                         for _ in range(12)] for n in initial}
            one = {n for n, rows in pairs.items() if all(gcd(n, a*b) == 1 for a, b in rows)}
        with timed(cost, "stage2"):
            primes = primes_through(1 << m)
            both = set()
            for n in one:
                odd = [p for p, e in factor(n, primes) if e % 2]
                for a, b in pairs[n]:
                    x, y = local_bits(a, odd), local_bits(b, odd)
                    bit = (x & y).bit_count() % 2
                    counts["pairs_after_gcd"] += 1
                    if bit != ((jacobi(a, n) < 0) and (jacobi(b, n) < 0)):
                        break
                else:
                    both.add(n)
        with timed(cost, "labels_and_replay"):
            for n in initial:
                factors = factor(n, primes)
                if factors == [(n, 1)]:
                    assert n in both
                    continue
                odd = [q for q, e in factors if e % 2]
                rank = len(odd) - len(odd) % 2
                counts["blind"] += rank == 0
                counts["uniform_mean_false"] += float(Q(2**rank+1, 2**(rank+1))**12)
                for a, b in pairs[n]:
                    counts["early_pairs"] += 1
                    if gcd(n, a) != 1 or gcd(n, b) != 1:
                        counts["early_gcd"] += 1
                        break
                    x = sum((jacobi(a, p) < 0) << i for i, p in enumerate(odd))
                    y = sum((jacobi(b, p) < 0) << i for i, p in enumerate(odd))
                    if disagreement(x, y):
                        counts["early_overlap"] += 1
                        break
                else:
                    assert n in both
                    counts["false_pass"] += 1
                    continue
                assert n not in both
        return one, both

    for m, sign in product((10, 12, 14), (1, -1)):
        totals.update(population(m, sign, cost, counts, screen))
    report(totals, cost, counts)


def main():
    counts = Counter()
    spin_controls(counts)
    print("spin", dict(counts))
    query_controls()
    moment_controls()
    variance_control()
    small_populations()


if __name__ == "__main__":
    main()
