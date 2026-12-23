"""Check adaptive Jacobi expansions and the price of twists beyond the anchor period."""

from cmath import exp
from itertools import product
from fractions import Fraction as F
from math import ceil, gcd, log, pi, prod, sqrt

from character import jacobi
from prime_trace_symbols import totient_prefix
from probe import LO, HI, exp_upper


def questions(answers):
    # N_0 and N_1 coincide modulo seven but differ modulo eleven.
    yield 0, -7*11
    yield (1, 7*13**2) if answers[0] else (2, -11**2)
    yield (0, 11*13) if answers[1] == 1 else (1, -2*7*11)


def local(numerator, label):
    # Here 2, -1 have known signs and all odd factors are listed.
    sign = -1 if numerator < 0 else 1
    rest = abs(numerator)
    while rest % 2 == 0:
        rest //= 2
    for p in (7, 11, 13):
        while rest % p == 0:
            sign *= jacobi(label, p)*(-1 if p % 4 == 3 else 1)
            rest //= p
    assert rest == 1
    return sign


def reconstruction():
    expansion = {0: ((0, 1), (2, -1)), 1: ((2, F(1, 2)), (1, F(1, 2))),
                 -1: ((2, F(1, 2)), (1, F(-1, 2)))}
    charge = 0
    coefficients = {}
    for path in product((0, 1, -1), repeat=3):
        terms = [(tuple(power for power, _ in entry), prod(weight for _, weight in entry))
                 for entry in product(*(expansion[a] for a in path))]
        charge += sum(abs(coef) for _, coef in terms)
        coefficients[path] = terms
    assert charge == 4**3
    seen = set()
    checks = 0
    # Cache the small output polynomials by their ternary input.
    indicator = {}
    for path, terms in coefficients.items():
        for signs in product((0, 1, -1), repeat=3):
            value = sum(w*prod(x**power for x, power in zip(signs, powers)) for powers, w in terms)
            assert value == (path == signs)
            indicator[path, signs] = value
    for anchor in range(7*11*13):
        labels = [31+120*(anchor+offset) for offset in (0, 7, 3)]
        answers = []
        for slot, num in questions(answers):
            answers.append(jacobi(num, labels[slot]))
        seen.add(tuple(answers))
        for path in coefficients:
            values = tuple(local(num, labels[slot]) for slot, num in questions(path))
            assert indicator[path, values] == (path == tuple(answers))
            checks += 1
    assert sum(jacobi(x, 7)*jacobi(x+7, 7) for x in range(7)) == 6 > sqrt(7)
    print("reconstructed indicator checks, observed paths, coefficient charge", checks, len(seen), charge)


def twist_control():
    cases = 0
    for c in (7, 11, 77, 143):
        signs = [jacobi(3*j+2, c) for j in range(c)]
        for h in range(c):
            value = sum(v*exp(2j*pi*h*j/c) for j, v in enumerate(signs))
            assert abs(value) <= sqrt(c)+1e-9
        for q in (2, 5, 17):
            for h in (1, q-1):
                phase = [exp(2j*pi*h*j/q) for j in range(q)]
                total = 0
                for j in range(2*c*q):
                    total += signs[j % c]*phase[j % q]
                    assert abs(total) < sqrt(c)*(q+1+log(c))
                    cases += 1
                assert abs(total) < 1e-9
    resonant = sum(jacobi(j, 7)*exp(2j*pi*(j % 7)/7) for j in range(700))
    assert abs(resonant) > sqrt(7)*(7+1+log(7))
    print("twisted partial sums, resonant magnitude", cases, abs(resonant))


def adaptive_refinement():
    # First take signs modulo 7 and 11. Opposite signs request a second
    # slot modulo 7. Equal signs request the refinement modulo 11 instead.
    weights = {}
    classes = {}
    for p in (7, 11, 13, 17):
        weights[p] = {0: 1, 1: (sqrt(p)+2)/2, -1: (sqrt(p)+2)/2}
        for sign, mass in weights[p].items():
            values = [a for a in range(p) if jacobi(31+120*a, p) == sign]
            assert len(values) == (1 if sign == 0 else (p-1)//2)
            assert len(values) <= mass*sqrt(p)
            classes[p, sign] = values
        assert abs(sum(weights[p].values())-sqrt(p)-3) < 1e-12
    leaf_sum = reference = 0
    leaves = set()
    for x, y in product((0, 1, -1), repeat=2):
        p = 11 if x == y else 7
        sign = y if p == 11 else x
        allowed = classes[p, sign]
        initial = weights[7][x]*weights[11][y]
        ratio = initial/((sqrt(7)+3)*(sqrt(11)+3))
        for r in allowed:
            leaf_sum += initial/weights[p][sign]
            reference += ratio/len(allowed)
            leaves.add((x, y, p, r, jacobi(31+120*(r+3), p), jacobi(31+120*(r+5), p)))
    actual = set()
    for a in range(77):
        x, y = (jacobi(31+120*a, p) for p in (7, 11))
        p = 11 if x == y else 7
        actual.add((x, y, p, a % p, jacobi(31+120*(a+3), p), jacobi(31+120*(a+5), p)))
    assert actual == leaves and abs(reference-1) < 1e-12
    assert leaf_sum < (sqrt(7)+3)*(sqrt(11)+3)*sqrt(11)
    print("refined leaves, total weight, reference", len(leaves), leaf_sum, reference)


def twist_average():
    # Square the normalized sieve on all squarefree indices through 15.
    signs = {1: 1, 2: -1, 3: -1, 5: -1, 6: 1, 7: -1, 10: 1,
             11: -1, 13: -1, 14: 1, 15: 1}
    series = {}
    for d, sign in signs.items():
        units = [j for j in range(d) if gcd(j, d) == 1]
        for h in units:
            series[F(h, d)] = F(sign, len(units))
    normalizer = sum(abs(v) for u, v in series.items() if u.numerator == 1 or not u)
    square = {}
    for a, x in series.items():
        for b, y in series.items():
            freq = (a+b) % 1
            square[freq] = square.get(freq, 0)+x*y/normalizer**2
    assert square[0] == 1/normalizer
    assert sum(map(abs, square.values())) <= 15**2
    groups = set(u.denominator for u in square)
    for q in groups:
        values = {square.get(F(h, q), 0) for h in range(q) if gcd(h, q) == 1}
        assert len(values) == 1
    tests = 0
    for q in range(2, 101):
        units = [j for j in range(1, q) if gcd(j, q) == 1]
        average = sum(F(q, 2*min(j, q-j)) for j in units)/len(units)
        assert average <= (1+q.bit_length())**2
        for multiplier in units:
            assert sorted(multiplier*h % q for h in units) == units
            tests += 1
    assert {2*h % 10 for h in (1, 3, 7, 9)} != {1, 3, 7, 9}
    print("sieve denominator groups, primitive permutations", len(groups), tests)


def physical():
    size = 11_264
    total = totient_prefix(2*size)
    bits = ceil(F(19, 10)*(total-1)+(2*size-1)/(12*LO))
    n, budget, z = 166_096_853, 300_000_000, 3_000_000
    assert n < bits < budget and 4*size <= 1_000_000
    assert F(19, 10)*(7*2**24+1)+1 < 223_136_976
    assert 223_136_976+75_000_000 < budget
    assert 1+budget*HI < 2**30
    assert 26*HI*F("1.782")*(1+1/(2*(26*LO)**2))*exp_upper(F(budget, 26*2**26)) < 39
    # At most 2^54 prefix pieces, 4^t absolute expansion weight,
    # and 2^2,000,000 independent redraws.
    error = 54+2*1_000_000+2_000_000+budget//2+4*z+3-n
    assert error < -96_000
    upper = 39/(z*LO)+F(1, 2**200)
    assert 6*upper < F(".00012")
    attempts = ceil(1/(2*upper))
    print("totient sum, period bits, error exponent, six upper, necessary positions",
          total, bits, error, float(6*upper), attempts)
    assert 28*HI*F("1.782")*(1+1/(2*(28*LO)**2))*exp_upper(F(budget, 28*2**28)) < 37
    assert 4*(budget//10) < 11_000**2 and 3*11_000 < 48_000*LO
    z = 3_500_000
    error = 54+48_000+2_000_000+budget//2+4*z+3-n
    assert error < -48_000
    upper = 37/(z*LO)+F(1, 2**200)
    assert 6*upper < F(".000097")
    attempts = ceil(1/(2*upper))
    print("refined error, six upper, necessary positions", error, float(6*upper), attempts)
    z = 7_000_000
    assert (1+2*z)*(1+2*z*HI)+2+budget*HI < 2**50
    error = 54+48_000+2_000_000+budget//2+2*z+50-n
    assert error < -48_000
    upper = 37/(z*LO)+F(1, 2**200)
    assert 6*upper < F(".000046")
    attempts = ceil(1/(2*upper))
    print("averaged error, six upper, necessary positions", error, float(6*upper), attempts)
    for linear in (F(0), F(".001")):
        path = 498_291_255*F(".0066899224")+830_488_157*linear
        years = ((attempts+1)*path+75*86400+7200)/(86400*F("365.25"))
        print("full-list T4 years", float(years))


if __name__ == "__main__":
    reconstruction()
    twist_control()
    adaptive_refinement()
    twist_average()
    physical()
