"""A single sparse coefficient of a fixed sum of 3-adic binomial series."""

from cmath import exp
from fractions import Fraction
from math import comb, lcm, pi
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import fmpz, fq_default_ctx

from proth_binary_interval import COUNT, LIMIT, POWER, offset
from proth_interval_nodes import interval


def correction(n, u, digits):
    return (u * pow(n, -1, 3**digits) - 1) % 3**digits


def direct(n, u, digits, k):
    """Read the selected trits by literal integer division in Z/3^(k+s)."""
    q = 3**digits
    c = 3*q - 1
    w = correction(n, u, digits)
    grid = 3**k
    numerator = c*u - n*w
    denominator = c*n
    residue = numerator * pow(denominator, -1, grid*q) % (grid*q)
    return residue // grid


def jump(n, u, digits, k):
    """Compute the same word using a modular power instead of k ternary digits."""
    q = 3**digits
    c = 3*q - 1
    w = correction(n, u, digits)
    assert k % (digits + 1) == 0 and 0 < u < n
    assert k > (n*c).bit_length() and u*c + n*w < n*c
    h = -u * pow(3, -k, n) % n
    carry, part = divmod(c*h + n*w, n*c)
    assert part > 0
    error = h - u - carry*n
    assert -n < error < n
    word = (carry - h * pow(n, -1, q) + w) % q
    assert (word == q-1) == (error % q == 0)
    return word, carry, error


def literal_checks():
    checks = 0
    for n in (17, 41, 65, 161):
        for u in range(2, n//2, 3):
            for k in (2, 4, 6):
                numerator = 8*u - n*correction(n, u, 1)
                top = numerator * pow(8*n, -1, 3**(k+1)) % 3**(k+1)
                assert comb(top, 2*3**k) % 3 == (direct(n, u, 1, k) == 2)
                checks += 1
    print("Ordinary binomial checks", checks)
    for digits in (4, 24, 49):
        tested = primes = false = carries = 0
        for y, size in [(800, 1), (3200, 1), (12800, 1), (17600, 2)]:
            k = y//2
            for i in range(size):
                n = y//offset(i) + 1
                prime = bool(fmpz(n).is_prime())
                assert prime == (pow(3, (n-1)//2, n) == n-1)
                spurious = 0
                for seed in range((n-1)//5):
                    u = 2 + 3*seed
                    result, carry, error = jump(n, u, digits, k)
                    assert direct(n, u, digits, k) == result
                    assert prime == (error == 0)
                    spurious += not prime and result == 3**digits-1
                    carries += carry
                    primes += prime
                    tested += 1
                assert spurious <= 2*((n-1)//3**digits)
                false += spurious
        print("Trit length, direct tests, prime cases, false passes, carries",
              digits, tested, primes, false, carries)


def encode(field, i):
    coefficients = []
    while i:
        i, digit = divmod(i, 3)
        coefficients.append(digit)
    return field(coefficients or [0])


def decode(count, first, second):
    if count == 0:
        assert first.is_zero() and second.is_zero()
        return []
    if count == 1:
        assert first**2 == second
        return [first]
    delta = (2*second - first**2).sqrt()
    return [(first+delta)/2, (first-delta)/2]


def tags():
    field = fq_default_ctx(3, 15, "a")
    rng = Random(20261218)
    for i in range(1000):
        positions = rng.sample(range(COUNT), i % 3)
        values = [encode(field, j) for j in positions]
        moments = [sum((x**e for x in values), field.zero()) for e in (1, 2)]
        roots = decode(len(values), *moments)
        assert len(roots) == len(values) and all(x in roots for x in values)
    print("Synthetic decodes", 1000, "alphabet", 3**15, "packed trits", 31)


def cost_bound():
    # Explicit Rosser-Schoenfeld inequalities with 0.693 < ln(2) < 0.694.
    for digits in [24, 49]:
        limit = 2**160
        population = (Fraction(limit*1000, 160*694)
                      - Fraction(125506*limit*1000, 2*100000*159*693))
        assert population > 3*10**45
        bias = Fraction(115*((332192842+161)//159), 3*10**45)
        loss = 5*COUNT*bias*(3+332192842)
        # Bound the residual 5K/min(n) term loosely with 5K/2^256.
        bound = Fraction(10*COUNT, 3**digits) + loss + Fraction(5*COUNT, 2**256)
        assert bound < (Fraction(298, 10**6) if digits == 24 else Fraction(3506, 10**19))
        print("160-bit prime seed, digits, batch error bound, added error",
              digits, float(bound), float(loss))
    assert 5**6 <= LIMIT
    assert 3**2 > 2**3 and 3*(5**12-1)//2 > 332_192_842
    assert pow(3, 2**10, 2**12) == 1 and pow(3, 2**9, 2**12) != 1


def short_seed(y, label, prime, seed, digits):
    q = 3**digits
    # Both input residues are common to all labels.
    y_mod = int(y % (prime*q))
    n_mod = (1 + y_mod * pow(label, -1, prime*q)) % (prime*q)
    scaled = (n_mod * seed % (prime*q)) // prime
    return correction(n_mod, 2+3*scaled, digits)


def seed_checks():
    tests = 0
    for p in (11, 17, 31, 47):
        for n in (17, 41, 65, 161):
            for h in range(1, n):
                lhs = sum(exp(2j*pi*h*(n*u//p)/n) for u in range(p)) / p
                if n % p == 0:
                    rhs = int(h % p == 0)
                else:
                    j = p//2 - (h*pow(n, -1, p)+p//2) % p
                    assert (h+j*n) % p == 0
                    rhs = sum(exp(-2j*pi*(h/n+j)*v/p) for v in range(p)) / p
                assert abs(lhs-rhs) < 1e-11
                tests += 1
    p = 2**160-47
    assert fmpz(p).is_prime()
    cases = 0
    for y in (3200, 17600, 61952000):
        for a in (5, 11):
            if y % a:
                continue
            n = y//a + 1
            prime = fmpz(n).is_prime()
            for u in range(0, p//5, p//1000+1):
                seed = 2 + 3*(n*u//p)
                for digits in (24, 49):
                    assert short_seed(y, a, p, u, digits) == correction(n, seed, digits)
                    word, _, error = jump(n, seed, digits, y//2)
                    assert (word == 3**digits-1) == (error == 0) == bool(prime)
                    cases += 1
    print("Fourier checks, compact seed examples", tests, cases)


def half_degrees():
    assert 3**1000 < 2**1585
    assert 332_192_815 > 2*(158_500_000 + 7_596_407)
    for y, a in [(7040, 5), (7040, 11), (17600, 11), (61952000, 5), (61952000, 11)]:
        p = y//a+1
        assert fmpz(p).is_prime()
        gamma = pow(3, -(y//4), p)
        assert (gamma**2 + 1) % p == 0
        degree = min(gamma, p-gamma)
        assert degree**2 >= p-1
        if p < 10_000:
            # Compare the exponent classes of numerator and shifted denominator.
            before = set(range(degree))
            after = {(gamma+j) % p for j in before}
            assert not before.intersection(after)
            assert (gamma+degree) % p == 0 or degree == gamma
        print("Half jump, prime and minimum degree", p, degree)


def check_periods():
    # The 5-trit period divides both exponents, retaining four data trits.
    for y, count in ((7040, 2), (17600, 2), (800, 1), (3200, 1)):
        m = (y & -y).bit_length()-1
        moduli = [y//offset(i)+1 for i in range(count)]
        primes = sum(int(fmpz(n).is_prime()) for n in moduli)
        sequences = []
        k = y//2
        for n in moduli:
            order = 1
            residue = 3**5 % n
            while residue != 1:
                residue = residue * 3**5 % n
                order += 1
            sequences.append([jump(n, 2, 4, k+5*t)[0] == 80 for t in range(order)])
        length = lcm(*(len(sequence) for sequence in sequences))
        values = [sum(row[i % len(row)] for row in sequences) % 3 for i in range(length)]
        period = next(d for d in range(1, length+1) if length % d == 0
                      and all(values[i] == values[i % d] for i in range(length)))
        if primes % 3:
            assert period & -period == 2**m
            assert (values[0] - values[length//2]) % 3 == primes % 3
        print("Y, primes, total period, observed period, 2^m", y, primes, length, period, 2**m)


def census(binary, size, y):
    radix = 3**25
    y1, y0 = divmod(y % (radix**2), radix)
    v1, v0 = divmod((3*y//10) % (radix**2), radix)
    inputs = f"{size} {y0} {y1} {v0} {v1}"
    start = perf_counter()
    result = run([binary], input=inputs, text=True, capture_output=True, check=True)
    table = [tuple(map(int, row.split())) for row in result.stdout.splitlines()]
    print("Native input and elapsed seconds", inputs, round(perf_counter()-start, 4))
    assert len(table) == 24
    return table


def early():
    # Directly sample the same full-size input and public, nonrandom seed.
    _, y = interval()
    assert y % (10*LIMIT) == 0 and POWER == 186_964_201
    assert (y//2) % 50 == 0
    assert (y//2) % (5**12) == 0
    squarings = (y//2).bit_length() - 1
    min_bits = (y//LIMIT+1).bit_length()
    state_bytes = (min_bits+7)//8
    operations = COUNT*squarings
    year = 365*86400
    print("Direct squarings, budget in ns, dense reads per second",
          operations, year*1e9/operations, operations*state_bytes/year)
    p = 2**160-47
    for digits in (24, 49):
        sample = [short_seed(y, a, p, 2**156+1, digits)
                  for a in (5, 11, LIMIT)]
        print("Actual correction trits, first two and last", digits, sample)
    radix = 3**25
    reduced_y = int(y % (10*radix**2))
    with TemporaryDirectory() as folder:
        binary = str(Path(folder) / "trits")
        source = str(Path(__file__).with_suffix(".cpp"))
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", source, "-o", binary],
            check=True)
        small = 8193
        result = census(binary, small, y)
        reference = []
        for j in range(small):
            a = offset(j)
            # n, u are exact modulo R^2, using 10 A | Y at all labels.
            n = (1+reduced_y*pow(a, -1, radix**2)) % (radix**2)
            u = (2+3*(reduced_y//10)*pow(a, -1, radix**2)) % (radix**2)
            reference.append(direct(n, u, 24, 25))
        for s, total, indices in result:
            winners = [j for j, value in enumerate(reference) if (value+1) % 3**s == 0]
            assert (total, indices) == (len(winners), sum(winners))
        data = census(binary, COUNT, y)
        assert data[13] == (14, 1, 2857871)
        assert data[14:] == [(s, 0, 0) for s in range(15, 25)]
        print("Matched low trits, population, sum of zero-based labels")
        for row in data:
            print(*row)


if __name__ == "__main__":
    literal_checks()
    tags()
    cost_bound()
    seed_checks()
    half_degrees()
    check_periods()
    early()
