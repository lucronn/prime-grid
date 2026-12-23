"""Exact trit histograms and orbit representatives for three ideal factors."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial, gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from quadratic_line_character import ANCHOR, generator, norm, weight
from quadratic_line_power import Line
from quadratic_line_start import K_BITS, data
from quadratic_line_supply import errors
from quadratic_line_visible import prefix
from quadratic_line_window import RAW
from structure import primes_through


MODES = ("ordinary", "primitive", "pairwise")


def allocations(e):
    return [(i, j, e-i-j) for i in range(e+1) for j in range(e-i+1)]


def literal(factors, mode="ordinary"):
    """Each factor is (exponent, character trit). Keep the IJ exponents per row."""
    histogram, rows = Counter(), Counter()
    choices = []
    for e, _ in factors:
        triples = allocations(e)
        if mode == "primitive":
            triples = [a for a in triples if min(a) == 0]
        if mode == "pairwise":
            triples = [a for a in triples if max(a) == e]
        choices.append(triples)
    for split in product(*choices):
        labels = tuple(sum(a[i]*v for a, (_, v) in zip(split, factors)) % 3
                       for i in range(3))
        histogram[labels] += 1
        if labels[0] == labels[1]:
            rows[tuple(i+j for i, j, _ in split)] += 1
    return histogram, rows


def convolve(left, right):
    result = Counter()
    for x, a in left.items():
        for y, b in right.items():
            result[tuple((u+v) % 3 for u, v in zip(x, y))] += a*b
    return result


def local_series(e, trits):
    """Coefficient after separating the three geometric denominators in u^3."""
    result = Counter()
    for residues in product(range(3), repeat=3):
        remainder = e-sum(residues)
        if remainder >= 0 and remainder % 3 == 0:
            label = tuple(i*v % 3 for i in residues for v in trits)
            result[label] += comb(remainder//3+2, 2)
    return result


def reduced(histogram, modulus):
    return {x: n % modulus for x, n in histogram.items() if n % modulus}


def moment(factors, row, mode):
    """Sum the equal-trit selector over all ways of splitting a supplied U."""
    total, second = 1, 0
    for (power, v), e in zip(factors, row):
        if not e:
            continue
        if mode == "pairwise" and e != power:
            return 0, 0
        if mode == "pairwise" or (mode == "primitive" and e < power):
            count = 2
            squares = 2*e**2*v**2
        else:
            count = e+1
            squares = e*(e+1)*(e+2)//3*v**2
        second = (second*count+total*squares) % 3
        total = total*count % 3
    return total, second


def compare(factors, stats):
    s = sum(e*v for e, v in factors) % 3
    series = Counter({(0, 0, 0): 1})
    for e, v in factors:
        series = convolve(series, local_series(e, (v,)))
    counts = (prod(comb(e+2, 2) for e, _ in factors),
              prod(3*e for e, _ in factors), 3**len(factors))
    answers = []
    for mode, expected in zip(MODES, counts):
        histogram, rows = literal(factors, mode)
        assert histogram.total() == expected
        if mode == "ordinary":
            assert histogram == series
        all_counts = squarefree_sum = 0
        for row in product(*(range(e+1) for e, _ in factors)):
            total, second = moment(factors, row, mode)
            all_counts += total
            value = (total-second) % 3
            assert value == rows[row] % 3
            if mode != "pairwise" and all(e <= 1 for e in row):
                active = sum(e*bool(v) for e, (_, v) in zip(row, factors))
                assert value == (-1)**sum(row)*(1-active) % 3
                squarefree_sum -= second
            stats["rows"] += 1
        if mode == "primitive" and factors:
            assert all_counts % 3 == 0
            if s:
                assert squarefree_sum % 3 == int(len(factors) == 1)
                stats["squarefree checks"] += 1
        if s:
            assert 3*rows.total() == expected
            answers.append(rows.total() % 3)
    stats["cases"] += 1
    if s:
        stats["nonzero total"] += 1
        stats["ordinary vs primitive"] += answers[0] != answers[1]
        stats["ordinary false marks"] += len(factors) > 1 and bool(answers[0])
        assert answers[1] == (factors[0][0] % 3 if len(factors) == 1 else 0)
        assert answers[2] == int(len(factors) == 1)
    return answers


def collision_checks():
    collisions = Counter()
    for u, v, e in product((1, 2), range(3), range(28)):
        prime = literal([(1, u)])[0]
        actual = literal([(1, u), (e, v)])[0]
        assert actual == convolve(prime, local_series(e, (v,)))
        assert (actual == prime) == (e == 0)
        for modulus in (3, 9):
            match = reduced(actual, modulus) == reduced(prime, modulus)
            period = 3*modulus if v else 3
            assert match == (e % period == 0)
            if e and match:
                collisions[modulus, bool(v)] += 1
    print("Nontrivial collisions (modulus, visible)", dict(collisions))

    spectra = []
    for factors in ([(1, 1)], [(1, 2), (1, 2)], [(1, 1), (3, 1)]):
        hist = literal(factors)[0]
        spectra.append(tuple(hist[r, r, (r+1) % 3] % 3 for r in range(3)))
    for weights in product(range(3), repeat=3):
        answers = [sum(x*y for x, y in zip(row, weights)) % 3 for row in spectra]
        assert answers != [1, 0, 0]
    print("Three spectra, failed linear maps", spectra, 3**3)
    for trits in product(range(3), repeat=2):
        cube = local_series(3, trits)
        identity = {(0,)*6: 1}
        assert reduced(convolve(convolve(cube, cube), cube), 3) == identity
        for modulus in (3, 9):
            for e in range(3*modulus):
                assert reduced(local_series(e, trits), modulus) == reduced(
                    local_series(e+3*modulus, trits), modulus)
    print("Vector trits, period checks, cube triples", 9, 9*(9+27), 9)


def ideals_and_line():
    examples = {}
    counts = Counter()
    for p in primes_through(4096):
        if p % 16 not in (1, 15):
            continue
        root = int(fmpz(2).sqrtmod(p))
        x = generator(p, root)
        v = weight(x)
        assert weight(generator(p, -root)) == -v % 3
        examples.setdefault(bool(v), (p, x, v))
        counts[bool(v)] += 1
    p, q = examples[True], examples[False]
    prime = literal([(1, p[2])])[0]
    contaminated = literal([(1, p[2]), (3, q[2])])[0]
    assert contaminated == Counter({x: 10*n for x, n in prime.items()})
    print("Fully split by visibility, concrete p and q", dict(counts), p, q)

    stats = Counter()
    for sign, m in product((-1, 1), range(17, 32, 2)):
        n, a, b, d, den = Line(33, 7, m, sign).candidate()
        if gcd(a, d) != 1 or gcd(den, b-2**33) != 1:
            stats["gcd failures"] += 1
            continue
        factors = []
        for prime, e in fmpz(n).factor():
            p = int(prime)
            r = -a*pow(d, -1, p) % p
            factors.append((int(e), weight(generator(p, r))))
        assert sum(e*v for e, v in factors) % 3 == weight((a, d)) != 0
        answers = compare(factors, stats)
        prime = int(fmpz(n).is_prime())
        assert answers[1:] == [prime, prime]
        stats["prime labels"] += prime
    print("k=33", dict(stats))


def split_count(bits):
    lower, upper = arb(2)**bits, arb(2)**(bits+1)
    theta = (upper-lower)/8-(upper/upper.log()+lower/lower.log())/160
    removed = (4*K_BITS+4)//bits
    return 2*int((theta/upper.log()).lower().floor().unique_fmpz())-removed


def nonempty_rows():
    primes = split_count(59)
    pairs = comb((primes+1)//2, 2)
    assert primes > 2**51 and pairs > 2**98 and 2**120*2**132 <= RAW
    a, den, _ = data(pow(2, K_BITS, ANCHOR))
    x = (432_239, 32_764)
    assert norm(x) == ANCHOR and weight(x) == 1
    assert ANCHOR == 43*2**32+1 and pow(3, (ANCHOR-1)//2, ANCHOR) == ANCHOR-1
    assert a*den % ANCHOR and 2**36 < ANCHOR < 2**38
    toggled = split_count(82)
    assert toggled > 2**74 and ANCHOR*2**83*2**131 <= RAW
    for shift, visible in product(range(3), range(2)):
        assert (shift-visible) % 3 or (shift-visible-1) % 3
    density, low, high, classes = prefix()
    x = Fraction("2.352727")-low
    base = 1-x+(x*x-x/16384)/2-x**3/6
    orders = (9, 8, 5, 2)
    loss = sum(x**j*high**(d+1)/(factorial(j)*factorial(d+1))
               for j, d in enumerate(orders))
    endpoints = sum(comb(2**33, j)*errors(classes, d) for j, d in enumerate(orders))
    print("Split primes for pairs", primes)
    for lifts, rows in ((132, pairs), (131, toggled)):
        survival = density*base-loss-Fraction(endpoints, 2**lifts)
        assert survival > Fraction("0.02101257")
        print("Lift exponent, rows, surviving fraction, one-bit stream years",
              lifts, rows, float(survival), rows/(8*320*10**9*365*86400))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    collision_checks()
    stats = Counter()
    for a, b, u, v in product(range(7), range(7), range(3), range(3)):
        compare([(e, t) for e, t in ((a, u), (b, v)) if e], stats)
    assert stats["ordinary false marks"]
    print("Synthetic allocations", dict(stats))
    ideals_and_line()
    nonempty_rows()
    print("CPU excluding imports", process_time()-start)
