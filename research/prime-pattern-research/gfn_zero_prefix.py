"""Square relations for binary prefixes with an optional zero exponent."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, gcd, prod

from flint import fmpz, fmpz_poly
from gmpy2 import jacobi

from gfn_additive_inputs import ARMS
from gfn_base_twists import predecessor
from gfn_four_ratios import reduced, reverse
from structure import primes_through


def streams(length):
    for choices in product((0, 1), repeat=length - 1):
        sequence = [1]
        for bit in choices:
            sequence.append(2 * sequence[-1] + bit)
        yield tuple(sequence)


def signed_rows(sequence):
    for length in range(3, len(sequence) + 1):
        for support in combinations(sequence, length):
            for signs in product((1, -1), repeat=length - 1):
                yield tuple(zip(support, (1, *signs), strict=True))


def shifted(row):
    return tuple((i - row[0][0], a) for i, a in row)


@cache
def obstruction(terms):
    core = reduced(terms)
    if core == (1,):
        return (), 0
    _, factors = fmpz_poly(list(core)).factor()
    pairs = []
    for factor, power in factors:
        assert abs(factor[0]) == abs(factor.leading_coefficient()) == 1
        normalized = tuple(map(int, factor * int(factor[0])))
        dual = reverse(normalized)
        assert normalized != dual
        if power % 2:
            pairs.append(min(normalized, dual))
    assert len(set(pairs)) == len(pairs)
    return tuple(sorted(pairs)), sum(power for _, power in factors)


def lag_check(terms):
    powers = [i for i, _ in terms]
    differences = Counter(b - a for a, b in combinations(powers, 2))
    doubles = sum(b == 2 * a for a, b in zip(powers, powers[1:]))
    size = len(powers)
    odd = sum(value % 2 for value in differences.values())
    assert odd == comb(size, 2) - 2 * doubles > comb(size - 2, 2)
    return odd <= comb(size - 1, 2)


def gaussian_ratio(first, second):
    """Canonical exact rational real and imaginary coordinates of first / second."""
    x, y = first
    u, v = second
    real = x * u + y * v
    imag = y * u - x * v
    norm = u * u + v * v
    assert norm > 0
    divisor = gcd(real, imag, norm)
    return real // divisor, imag // divisor, norm // divisor


def ratio_label(terms):
    """Phases are powers of i, indexed modulo four."""
    values = [0, 0]
    reflected = [0, 0]
    degree, last = terms[-1]
    for power, phase in terms:
        other = (last - phase) % 4
        values[phase % 2] += (-1)**(phase // 2) * 17**power
        reflected[other % 2] += (-1)**(other // 2) * 17**(degree - power)
    if values == reflected:
        return None
    return min(gaussian_ratio(values, reflected), gaussian_ratio(reflected, values))


def predict(terms, field):
    if len(terms) == 4 and field != "unsplit":
        (_, _), (x, a), (y, b), (z, c) = terms
        if x % 2 == 0 and y == 2 * x and z == 4 * x and b == c == -1:
            # t = X^(x/2) or i X^(x/2). The latter requires Gaussian coefficients.
            if a == -1 or field == "gaussian":
                phase = int(a == 1)
                factors = [
                    ((0, 0), (x, (2 + 2 * phase) % 4), (3 * x // 2, (sign + 3 * phase) % 4))
                    for sign in (0, 2)
                ]
                pair = tuple(ratio_label(factor) for factor in factors)
                assert None not in pair and pair[0] != pair[1]
                return pair
    phases = tuple((i, 0 if a == 1 else 2) for i, a in terms)
    key = ratio_label(phases)
    if key is None:
        assert len(terms) == 3 and terms[2][0] == 2 * terms[1][0] and terms[2][1] == 1
        return ()
    return (key,)


def relations(rows, field):
    labels = {}
    basis = {}
    counts = Counter()
    dependencies = []
    for index, row in enumerate(rows):
        terms = shifted(row)
        if field == "factored":
            pairs, count = obstruction(terms)
            assert count == len(pairs) == len(predict(terms, "rational"))
            counts["parity needed"] += lag_check(terms)
        else:
            pairs = predict(terms, field)
            count = len(pairs)
        counts["rows"] += 1
        counts["split"] += count > 1
        counts["constant"] += row[0][0] == 0
        bits = sum(1 << labels.setdefault(pair, len(labels)) for pair in pairs)
        selected = 1 << index
        while bits:
            pivot = bits.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = bits, selected
                break
            previous, witness = basis[pivot]
            bits ^= previous
            selected ^= witness
        if not bits:
            dependencies.append(selected)
    counts["rank"] = len(basis)
    assert len(rows) == len(basis) + len(dependencies)
    return counts, dependencies


def census():
    totals = Counter()
    sizes = Counter()
    ranks = Counter()
    for sequence in streams(6):
        rows = list(signed_rows((0, *sequence)))
        counts, deps = relations(rows, "factored")
        for field in ("rational", "gaussian"):
            predicted, comparison = relations(rows, field)
            assert comparison == deps, (sequence, field)
        counts["Gaussian splits"] = predicted["split"]
        unsplit, _ = relations(rows, "unsplit")
        counts["missed"] = unsplit["rank"] - counts["rank"]
        assert counts["missed"] >= 0
        classes = Counter(bits.bit_count() for bits in deps)
        if sequence in ((1, 2, 4, 8, 16, 32), (1, 2, 4, 9, 18, 36)):
            print("Pilot", sequence, dict(counts), dict(classes))
        else:
            totals.update(counts)
            sizes.update(classes)
            ranks[counts["rank"]] += 1
    print("Other streams, witness sizes, ranks", dict(totals), dict(sizes), dict(sorted(ranks.items())))
    print("Distinct polynomials", obstruction.cache_info().currsize)


def identities():
    x = fmpz_poly([0, 1])
    cases = [
        (1 - x**2 - x**4 - x**8, (1 + x**2) * (1 - x**2 - x**3) * (1 - x**2 + x**3)),
        (1 + x - x**4 - x**9, (1 - x**4) * (1 + x + x**2) * (1 - x**2 + x**3)),
        (1 + x + x**2 - x**5, (1 + x**2) * (1 + x - x**3)),
        (1 - x - x**5, (1 - x + x**2) * (1 - x**2 - x**3)),
        (1 - x - x**3 + x**6, (1 - x + x**2 - x**3) * (1 - x**2 - x**3)),
        (1 + x + x**2 + x**4 + x**8, (1 + x + x**2 + x**3 + x**4) * (1 - x**3 + x**4)),
    ]
    for sign in (1, -1):
        e = sign
        cases.append((1 + x - e * x**2 + e * x**4, (1 + x) * (1 - e * x**2 + e * x**3)))
    for j, (left, right) in enumerate(cases):
        assert left == right, (j, left, right)
    print("Polynomial identities", len(cases))


def literal():
    shift, r, length, start, _ = ARMS[0]
    sieve = prod(p for p in primes_through(2**20) if p % (2 * length) == 1)
    counts = Counter()
    for u in range(start + (1 - start) % 6, start + 100000, 6):
        if u % r == 0:
            continue
        odd = r * u
        base = odd << shift
        n = base**length + 1
        if gcd(n, sieve) != 1:
            continue
        prime = predecessor(n, base)
        h = odd**length // prod(int(p) for p, _ in fmpz(odd).factor())
        t = pow(3, h, n)
        left = (1 - t**2 - t**4 - t**8) % n
        factors = (1 + t**2, 1 - t**2 - t**3, 1 - t**2 + t**3)
        assert prod(factors) % n == left
        signs = [int(jacobi(f, n)) for f in factors]
        assert prod(signs) == jacobi(left, n)
        counts["rows"] += 1
        counts["primes"] += prime
        counts["zeros"] += 0 in signs
        if signs[1] * signs[2] != jacobi(left, n):
            counts["wrong on primes" if prime else "wrong on composites"] += 1
        if counts["rows"] == 256:
            assert u == 355783 and counts["primes"] == 19
            break
    assert counts["rows"] == 256
    print("Literal split check", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    identities()
    census()
    literal()
