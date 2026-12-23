"""Recover all-class moments by exact mod-two Hecke actions."""

from collections import Counter, defaultdict
from math import isqrt
from time import process_time

from quadratic_line_radius_strip_singular_grid_cmcheck import (
    hilbert, multiply, powers, trace_polynomial,
)
from quadratic_line_radius_strip_singular_grid_cmfold import indices, quotient_traces


def positions(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length()-1
        bits ^= bit


def apply(operator, vector):
    answer = 0
    for i in positions(vector):
        answer ^= operator[i]
    return answer


def discriminants(degree, bound):
    # Δ(q) = Σ_{j odd > 0} q^{j²}.
    shifts = [j*j for j in range(1, isqrt(bound)+1, 2)]
    mask = (1 << (bound+1))-1
    powers = [1]
    for _ in range(degree):
        previous = powers[-1]
        current = 0
        for j in shifts:
            current ^= previous << j
        powers.append(current & mask)
    return powers


def hecke(p, basis, degree):
    images = {}
    for i in range(1, degree+1, 2):
        series = basis[i]
        row = 0
        for j in range((p*i) % 8, i+1, 8):
            value = series >> (p*j) & 1
            if j % p == 0:
                value ^= series >> (j//p) & 1
            row ^= value << j
        coordinates = 0
        while row:
            first = row & -row
            coordinates ^= first
            row ^= basis[first.bit_length()-1] & ((1 << (i+1))-1)
        assert coordinates.bit_length() <= i
        images[i] = coordinates
    return images


def solve(limit, degree, primes=(3, 5)):
    basis = discriminants(degree, degree*max(primes))
    operators = {p: hecke(p, basis, degree) for p in primes}
    pivots = {}
    for exponent in range(15, degree+1, 8):
        column = 1 << exponent
        row = 0
        for p in (3, 5):
            op = operators[p]
            row = row << (degree+1) | apply(op, op[exponent])
        while row:
            index = row.bit_length()-1
            if index not in pivots:
                pivots[index] = row, column
                break
            a, b = pivots[index]
            row ^= a
            column ^= b
        assert row
    answers = {}
    for i in range(1, limit+1, 2):
        row = 0
        for p in (3, 5):
            row = row << (degree+1) | apply(answers, operators[p][i])
        column = 1 << 7
        while row:
            index = row.bit_length()-1
            assert index in pivots, ("no solution", i, degree)
            a, b = pivots[index]
            row ^= a
            column ^= b
        answers[i] = column
        assert column.bit_length()-1 == 4*i+3
        for p in primes:
            op = operators[p]
            assert apply(op, apply(op, column)) == apply(answers, op[i])
    return answers


def simple_guess(i):
    # Lucas's rule for the row of the binomial expansion.
    half = (i-1)//2
    return sum(1 << (7+8*r) for r in range(half+1) if r & half == r)


def check_coefficients(answers, series, bound):
    counts = Counter()
    for label in range(7, bound+1, 8):
        poly, word = trace_polynomial(label, counts)
        predicted = 0
        for i in range(1, 32):
            odd = i//(i & -i)
            predicted |= ((series[odd] >> label) & 1) << i
        assert predicted == word
        counts["predictions"] += 31
        counts["even classes"] += (poly.bit_length()-1) % 2 == 0
        counts["primitive errors"] += powers(hilbert(label)) != predicted
        counts["multiple contents"] += poly != hilbert(label)
        for p in (3, 5, 7, 11):
            if label % p:
                continue
            # The incorrect unramified middle term would add the original word.
            if label % (p*p) == 0:
                counts["prime square cases"] += 1
            else:
                counts["ramified cases"] += 1
                counts["wrong middle term"] += bool(predicted)
    misses = [i for i in answers if answers[i] != simple_guess(i)]
    assert misses[0] == 7
    assert counts["wrong middle term"] and counts["primitive errors"]
    print("First guess failure and total", misses[0], len(misses))
    print("Coefficient checks", dict(counts))


def check_layers(answers, basis):
    layers = {}
    for s, layer in sorted(indices().items()):
        if s > 9:
            continue
        polynomial = 0
        for i in layer:
            polynomial ^= answers[i]
        assert polynomial.bit_length()-1 == (1 << (s-1))+7
        print("Layer", s, "powers", layer, "Delta", list(positions(polynomial)))
        layers[s] = apply(basis, polynomial)
    counts = Counter()
    for n in (5, 7, 9):
        bound = isqrt(4 << n)
        products = defaultdict(lambda: 1)
        answers_by_parent = defaultdict(Counter)
        for x in range(-bound, bound+1):
            if x % 4 != 1:
                continue
            label = (4 << n)-x*x
            poly, _ = trace_polynomial(label, counts)
            for r in range(n-1):
                key = r, x % (4 << r)
                products[key] = multiply(products[key], poly)
                for s, series in layers.items():
                    answers_by_parent[key][s] ^= series >> label & 1
        for key, poly in products.items():
            expected = quotient_traces(poly, len(layers))
            assert [answers_by_parent[key][s] for s in layers] == expected
            counts["parents"] += 1
            counts["comparisons"] += len(expected)
            counts["ones"] += sum(expected)
    print("Parent checks", dict(counts))


if __name__ == "__main__":
    start = process_time()
    answers = solve(127, 511, (3, 5, 7, 11))
    print("Solutions, nonzero terms, CPU", len(answers),
          sum(x.bit_count() for x in answers.values()), round(process_time()-start, 6))
    bound = 2047
    basis = discriminants(511, bound)
    series = {i: apply(basis, word) for i, word in answers.items()}
    check_coefficients(answers, series, bound)
    check_layers(answers, basis)
