"""Ternary normalization and exact counts on supplied divisibility rows."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat

from quadratic_line_ideal import interval_count
from quadratic_line_masks import lines
from quadratic_line_power import ONE, multiply, norm
from quadratic_line_start import K_BITS, data
from quadratic_line_stride import sample
from quadratic_line_supply import errors
from quadratic_line_visible import partial, prefix
from quadratic_line_window import RAW, WINDOW


@dataclass(frozen=True)
class SparseLine:
    bits: int
    j: int
    sign: int

    @property
    def period(self):
        return 1 << (self.j-4)

    def parameters(self, modulus):
        k = pow(2, self.bits, modulus)
        x = pow(2, self.bits-self.j, modulus)
        start = self.sign-k-((1 << (self.j-3))+1)*x
        return k, start, -2*x

    def polynomial(self, modulus):
        k, start, step = self.parameters(modulus)
        a, _, radius = data(k)

        def value(i):
            c = (start+step*i) % modulus
            return (a*a-2*(radius-c*c)**2) % modulus

        return value


def lift(line):
    """Partition all raw positions by the first nonzero digit of N+1."""
    period = line.period
    live = list(range(3))
    size = 3
    groups = []
    for level in range(1, 193):
        value = line.polynomial(3*size)
        pending = []
        for root in live:
            for i in range(root, min(period, 3*size), size):
                digit, remainder = divmod(value(i)+1, size)
                assert remainder == 0
                if digit == 3:
                    pending.append(i)
                else:
                    assert digit in (1, 2)
                    groups.append((i, 3*size, level, digit))
        if not pending:
            break
        live = pending
        size *= 3
    else:
        raise AssertionError("Further digit needed")
    assert sum(1+(period-1-r)//step for r, step, _, _ in groups) == period
    return level, [(r, step, d*3**(level-v)) for r, step, v, d in groups]


def sqrt_three(n, modulus):
    root = 1
    power = 3
    while power < modulus:
        power = min(modulus, power*power)
        root = (root+(n-root*root)*pow(2*root, -1, power)) % power
    assert root*root % modulus == n % modulus and root % 3 == 1
    return root


def independent_roots(line, level):
    modulus = 3**level
    k, start, step = line.parameters(modulus)
    a, _, radius = data(k)
    d = sqrt_three((a*a+1)//2, modulus)
    eta = sqrt_three(radius-d, modulus)
    inverse = pow(step, -1, modulus)
    return [((c-start)*inverse) % modulus for c in (eta, -eta)]


def power_log(d, level):
    precision = 3**level
    value = pow(d, 2*(precision//3), precision**2)-1
    assert value % precision == 0
    return value//precision


def series_log(d, level):
    modulus = 3**level
    arg = (d*d-1)//3
    total = 0
    for j in range(1, 2*level+2):
        coeff = (-3)**(j-1)
        unit = j
        while unit % 3 == 0:
            coeff //= 3
            unit //= 3
        total += coeff*pow(arg, j, modulus)*pow(unit, -1, modulus)
    return total % modulus


def unit_vector(a):
    x = ONE
    for digit in bin(80)[2:]:
        x = multiply(x, x)
        if digit == "1":
            x = multiply(x, a)
        x = tuple(y % 9 for y in x)
    assert tuple(y % 3 for y in x) == ONE
    return tuple(y//3 for y in x)


def log_checks():
    count = 0
    for level in range(1, 9):
        for i in range(1, 129):
            if i % 3 == 0:
                continue
            assert power_log(i, level) == series_log(i, level)
            assert power_log(2*i, level) == (power_log(2, level)+power_log(i, level)) % 3**level
            count += 1
    generators = [(1, 1, 0, 0), (1, 0, 0, 1), (1, 0, 1, 0)]
    assert all(abs(norm(a)) == 1 for a in generators)
    units = [unit_vector(a) for a in generators]
    assert nmod_mat(units, 3).rank() == 3
    assert all(u[0] == 0 for u in units)
    trials = []
    for c in range(9):
        gamma = (3, c, 1, 0)
        u = unit_vector(gamma)
        trials.append(u[0])
    nonzero = []
    for vector in product(range(3), repeat=4):
        def evaluate(x):
            return sum(a*b for a, b in zip(vector, x)) % 3

        if all(evaluate(unit_vector((3, c, 1, 0))) for c in range(9)):
            assert any(map(evaluate, units))
            nonzero.append(vector)
    assert nonzero and 0 in trials
    print("Log comparisons, unit columns, nonvanishing element functionals", count, units, len(nonzero))


def signed_squarefree(factors):
    primes = [int(p) for p, _ in factors]
    for j in range(1, len(primes)+1):
        for group in combinations(primes, j):
            yield prod(group), (-1)**(j+1)


def row_weight(period, query, q, root, groups):
    a, s, length = query
    if not length or not interval_count(period, a, s, length, q, root, 0, period):
        return 0
    total = 0
    for r, modulus, weight in groups:
        raw = root+q*((r-root)*pow(q, -1, modulus) % modulus)
        total += weight*interval_count(period, a, s, length, q*modulus, raw, 0, period)
    return total


def miniature_rows(line, rows, level, groups, factors, counts):
    period = line.period
    weights = [0]*period
    for r, step, weight in groups:
        for i in range(r, period, step):
            assert weights[i] == 0
            weights[i] = weight
    # Raw rows have no assumption of unique or unramified roots.
    supplied = {(q, i % q, sign) for i, case in enumerate(factors)
                for q, sign in signed_squarefree(case)}
    terms = [(q, root, sign*power_log(q, level)) for q, root, sign in supplied]
    counts["supplied"] += len(terms)
    for a, s in ((0, 1), (period//3, period-3)):
        order = sample(period, a, s, period)
        for length in range(period+1):
            query = a, s, length
            answer = sum(coeff*row_weight(period, query, q, root, groups)
                         for q, root, coeff in terms)
            target = sum(rows[i][2] for i in order[:length])*3**(level-1)
            assert (answer-target) % 3**level == 0
            counts["prefixes"] += 1
            if period == 64:
                for q in (5, 17, 35):
                    root = length % q
                    got = row_weight(period, query, q, root, groups)
                    assert got == sum(weights[i] for i in order[:length] if i % q == root)
                    counts["synthetic"] += 1


def miniature():
    counts = Counter()
    for (k, sign), (_, rows) in zip(product((12, 14, 16, 18), (-1, 1)), lines()):
        line = SparseLine(k, k-4, sign)
        level, groups = lift(line)
        factors = []
        for i, (n, keep, prime) in enumerate(rows):
            case = fmpz(n).factor()
            factors.append(case)
            assert n % 3 == 2 and len(case) >= 1
            assert (len(case) == 1) == prime
            v = 1
            while (n+1) % 3**(v+1) == 0:
                v += 1
            leading = (n+1)//3**v % 3
            step = 3**(v-1)
            full = cut = 0
            for q, mu in signed_squarefree(case):
                value = mu*power_log(q, v)
                full += value
                if q*q < n:
                    cut += value
                counts["terms"] += 1
            assert (leading*full-step*prime) % (3*step) == 0
            triples = prod(3*int(e) for _, e in case)
            ordinary = prod(comb(int(e)+2, 2) for _, e in case)
            assert triples % 9 == 3*prime
            for group in ("raw", "kept") if keep else ("raw",):
                counts[group] += 1
                counts[group+" primes"] += prime
                counts[group+" high"] += v > 1
                counts[group+" high primes"] += v > 1 and prime
                counts[group+" ordinary errors"] += ordinary % 9 != 3*prime
                counts[group+" truncated errors"] += (leading*cut-step*prime) % (3*step) != 0
        if k <= 14:
            miniature_rows(line, rows, level, groups, factors, counts)
    assert (counts["kept"], counts["kept primes"]) == (1406, 222)
    # An odd fifth power retains a nonzero prime-base term.
    n = 5**5
    assert n % 3 == 2 and (n+1) % 9 and power_log(5, 1) != 0
    print("Miniature", dict(counts))


def target():
    query = RAW//3, (RAW//7)|1, 22_213_033
    for sign in (-1, 1):
        line = SparseLine(K_BITS, 256, sign)
        start = process_time()
        highest, groups = lift(line)
        setup = process_time()-start
        assert highest <= 192
        for v in range(2, highest+2):
            roots = independent_roots(line, v)
            value = line.polynomial(3**v)
            assert all((value(i)+1) % 3**v == 0 for i in roots)
            actual = sum(1+(RAW-1-i)//3**v for i in roots if i < RAW)
            covered = sum(1+(RAW-1-i)//mod for i, mod, _ in groups if mod > 3**v)
            assert actual == covered
            if v in (19, 22, 25):
                print("Sign, levels retained, residual mean", sign, v-1, WINDOW*actual/RAW)
        for r, step, weight in sorted(groups, key=lambda row: row[1])[-4:]:
            n = line.polynomial(step)(r)
            assert power_log(n, highest) == series_log(n, highest)
            assert (weight*power_log(n, highest)-3**(highest-1)) % 3**highest == 0
        print("Sign, maximum v, precision bits, nonempty cells, setup CPU",
              sign, highest, (3**highest).bit_length(), len(groups), setup)
        cases = []
        for q in (7, 17, 31, 47, 79, 97):
            value = line.polynomial(q)
            cases.extend((q, i) for i in range(q) if not value(i))
        start = process_time()
        sums = [row_weight(RAW, query, q, i, groups) for q, i in cases]
        elapsed = process_time()-start
        assert all(sums) and not any(row_weight(RAW, (*query[:2], 0), q, i, groups) for q, i in cases)
        print("Supplied rows, nonzero counts, total and mean CPU",
              len(cases), sum(map(bool, sums)), elapsed, elapsed/len(cases))


def table_bound():
    """Count distinct, nontrivial prime rows surviving somewhere on the line."""
    lower, upper = arb(2)**116, arb(2)**117
    theta = (upper-lower)/48-(upper/upper.log()+lower/lower.log())/160
    count = theta/upper.log()
    removed = (4*K_BITS+4+41_963)//116
    rows = 4*(int(count.lower().floor().unique_fmpz())-removed)
    assert rows > 2**106 and 9*2**117*2**131 <= RAW
    assert 31 % 16 == 15 and power_log(31, 1) != 0
    orders = (9, 8, 5, 2)
    failures = 0
    for small, large in product(range(33), repeat=2):
        terms = [(-1)**j*comb(large, j)*partial(small, d) for j, d in enumerate(orders)]
        assert sum(terms) <= int(small+large == 0)
        failures += sum(terms[:-1]) > int(small+large == 0)
    assert failures
    density, low, high, classes = prefix()
    x = Fraction("2.352727")-low
    eta = Fraction(1, 16384)
    base = 1-x+(x*x-eta*x)/2-x**3/6
    loss = sum(x**j*high**(d+1)/(factorial(j)*factorial(d+1))
               for j, d in enumerate(orders))
    endpoints = sum(comb(2**33, j)*errors(classes, d) for j, d in enumerate(orders))
    survival = density*base-loss-Fraction(endpoints, 2**131)
    assert survival > Fraction(1, 50)
    print("Pointwise, failed with last term removed, endpoint bits, survival",
          33**2, failures, endpoints.bit_length(), float(survival))
    print("Excluded primes at most, remaining rows at least, one-bit stream years",
          removed, rows, rows/(8*320*10**9*365*86400))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    log_checks()
    target()
    table_bound()
    miniature()
    print("CPU excluding imports", process_time()-start)
