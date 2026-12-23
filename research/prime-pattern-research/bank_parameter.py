"""Sum-of-roots certificates, pole controls and grouped TF28 budgets."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb, gcd

from bank_rank import resultant
from binary_rank import timed
from binomial_bounds import probability
from character import jacobi
from cubic_lift import pool
from cubic_sign_price import ROOM
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import SUPPLY
from quotient_packing import ATOM
from signed_price import SHORT_ERROR, budget
from signed_root import factors, run_controls
from structure import primes_through


BANK = (17, 19, 23, 29, 31)


def evaluate(poly, x, modulus):
    value = 0
    for coefficient in reversed(poly):
        value = (value*x+coefficient) % modulus
    return value


def square(poly):
    out = [0]*(2*len(poly)-1)
    for i, x in enumerate(poly):
        if x:
            for j, y in enumerate(poly):
                out[i+j] += x*y
    return out


def split(poly, d):
    """Write F(X-u) as A(X)-u B(X) modulo u^2=d."""
    a = [0]*len(poly)
    b = [0]*(len(poly)-1)
    for i, coefficient in enumerate(poly):
        for j in range(i+1):
            row = b if j % 2 else a
            row[i-j] += coefficient*comb(i, j)*d**(j//2)
    return a, b


def polynomial(ds):
    poly = [0, 1]
    for d in ds:
        a, b = split(poly, d)
        poly = [x-d*y for x, y in zip(square(a), square(b)+[0, 0])]
    return poly


def newton(ds):
    """Use exact power sums of all sign tuples, without eliminating variables."""
    degree = 1 << len(ds)
    sums = [1]+[0]*degree
    for d in ds:
        sums = [2*sum(comb(i, j)*d**(j//2)*sums[i-j] for j in range(0, i+1, 2))
                for i in range(degree+1)]
    coeffs = [1]
    for i in range(1, degree+1):
        next_term, rem = divmod(-sum(sums[j]*coeffs[i-j] for j in range(1, i+1)), i)
        assert not rem
        coeffs.append(next_term)
    return coeffs[::-1]


def balanced(ds, theta):
    middle = len(ds)//2
    left = polynomial(ds[:middle])
    right = polynomial(ds[middle:])
    shifted = [sum(c*comb(i, j)*theta**(i-j)*(-1)**j
                   for i, c in enumerate(right) if i >= j) for j in range(len(right))]
    return resultant(left, shifted)


def certificate(poly, theta, n):
    value = derivative = 0
    for coefficient in reversed(poly):
        derivative = (theta*derivative+value) % n
        value = (theta*value+coefficient) % n
    return value, derivative


def signed(n, bank):
    return tuple(q*jacobi(q, n) for q in bank)


def all_tuples(n, bank, counts):
    ds = signed(n, bank)
    roots = tuple(pow(q, (n+1)//4, n) for q in bank)
    assert all((x*x-d) % n == 0 for x, d in zip(roots, ds))
    poly = polynomial(ds)
    assert poly == newton(ds)
    assert balanced(ds, sum(roots)) == sum(c*sum(roots)**i for i, c in enumerate(poly))
    counts["polynomials"] += 1
    maps = [split(polynomial(ds[:i]+ds[i+1:]), d) for i, d in enumerate(ds)]
    grouped = defaultdict(list)
    for row in product(*((x, n-x) for x in roots)):
        grouped[sum(row) % n].append(row)
    for theta, rows in grouped.items():
        value, derivative = certificate(poly, theta, n)
        assert not value and bool(derivative) == (len(rows) == 1)
        for row in rows:
            counts["tuples"] += 1
            counts["colliding tuples"] += len(rows) > 1
            for i, (a, b) in enumerate(maps):
                numerator = evaluate(a, theta, n)
                denominator = evaluate(b, theta, n)
                assert (numerator-row[i]*denominator) % n == 0
                assert (not denominator) == any(other[i] != row[i] for other in rows)
                counts["fractions"] += 1
                counts["poles"] += not denominator
                if denominator:
                    assert numerator*pow(denominator, -1, n) % n == row[i]


def controls(cases):
    primes = [n for n in cases if factors(n) == [(n, 1)]]
    for name, numbers in (("auxiliary", (7, 79, 103, 127)), ("TF64", primes)):
        counts = Counter()
        for n in numbers:
            for length in range(2, 6):
                all_tuples(n, BANK[:length], counts)
        print(name, dict(counts))
        if name == "auxiliary":
            assert counts["poles"] == 244 and counts["colliding tuples"] == 60
    dependent = Counter()
    all_tuples(127, (17, 17), dependent)
    assert dependent["colliding tuples"] == 2
    print("repeated argument", dict(dependent))

    for ds, theta in (((17, 127), 0), ((59, 331), 3)):
        value, derivative = certificate(polynomial(ds), theta, 55)
        roots = [[i for i in range(55) if (i*i-d) % 55 == 0] for d in ds]
        assert not value
        if theta == 0:
            assert not derivative and not any(roots)
        else:
            assert derivative == 48 and (2, 1) in product(*roots)
        print("N=55", ds, theta, derivative, roots)


def screen(n, bank, mode, counts):
    ds = signed(n, bank)
    exponent = (n+1)//4
    if mode == "literal":
        for q, d in zip(bank, ds):
            counts["powers"] += 1
            if (pow(q, exponent, n)**2-d) % n:
                return False
        return True
    counts["powers"] += len(bank)
    if mode == "pair":
        d, e = ds
        cross = pow(d*e, exponent, n)
        theta = pow(d+e+2*cross, exponent, n)
    else:
        roots = [pow(q, exponent, n) for q in bank]
        theta = sum(roots) % n
    with timed(counts, "verification seconds"):
        value, derivative = certificate(polynomial(ds), theta, n)
        if value:
            return False
        if gcd(n, derivative) == 1:
            return True
        counts["singular"] += 1
        return mode != "pair" and all((x*x-d) % n == 0 for x, d in zip(roots, ds))


def benchmark():
    times = Counter()
    with timed(times, "setup"):
        cases = pool()
    controls(cases)
    run_controls(cases, "uniform", lambda n, c: True, times["setup"])
    with timed(times, "trial"):
        trial = primes_through(997)
    run_controls(cases, "TF997", lambda n, c: all(n == p or n % p for p in trial),
                 times["setup"]+times["trial"])
    for size in range(2, 6):
        for mode in ("literal", "sum", "pair"):
            if mode == "pair" and size != 2:
                continue
            run_controls(cases, f"{mode} {size}",
                         lambda n, c: screen(n, BANK[:size], mode, c), times["setup"])


def prices():
    # Each group is reached only after all its predecessors pass.
    for size in (22, 23):
        bits = (96+(size-1).bit_length())*2**(size-1)
        print("norm exponent upper", size, bits)
        assert (bits < N_BITS-1) == (size == 22)
    failure = Q((3**32-1)//2, 2**192-1)
    assert failure < Q(1, 2**142)
    bad_arguments = (comb(32, 2)+32*2**28)*ATOM
    assert bad_arguments < Q(1, 2**145)
    supply = probability()
    delta = 32*SHORT_ERROR
    false = SUPPLY*(Q(1, 2**32)+delta)
    for size in (1, 2, 3, 4, 5, 8, 16, 32):
        reach = [Q(1, 2**j) for j in range(0, 32, size)]
        mean = sum(reach)
        second = sum((2*i+1)*p for i, p in enumerate(reach))
        if len(reach) == 1:
            cap, over = 1, 0
        else:
            cap, over = budget(mean, second, len(reach), delta, 1, Q(9, 1000))
        loss = failure if size == 32 else 0
        lower = supply-over-false-Q(1, 2**65)-loss-bad_arguments
        assert lower > Q(1, 2)
        print("group, mean, cap, over, lower, seconds, product slots", size,
              *map(float, (mean, cap, over, lower, ROOM/cap)), int(ROOM/cap/SQUARE_SECONDS))


if __name__ == "__main__":
    benchmark()
    prices()
