"""Test common binary Euler prefixes among neighboring survivors on four rows."""
from dataclasses import dataclass
from itertools import combinations
from math import gcd, prod
from random import Random
from statistics import median
from time import process_time, process_time_ns

from flint import ctx, fmpz
from gmpy2 import mpz, powmod

from grid_order_new_theta36_rowjump import DOMAIN, N, WIDTH, prove
from grid_strip_holdout import small_primes


ALLOWANCE = 20 * 2**20 * 8
SIZES = (2, 4, 8)
WHEEL = prod(small_primes(3001))


@dataclass
class Charge:
    free: int
    gates: int = 0
    bits: int = 0

    def record(self, x, y):
        self.gates += 1
        self.bits += max(0, x.bit_length() - self.free, y.bit_length() - self.free)


def walk(x, exponent, length, modulus, charge=None):
    """Read exactly length low bits from the left, including zero padding."""
    for j in reversed(range(length)):
        y = ((x*x) << exponent.bit_test(j)) % modulus
        if charge is not None:
            charge.record(x, y)
        x = y
    return x


def together(numbers, accelerated, charge=None):
    """The sorted exponents have a common prefix above their last differing bit."""
    low, high = numbers[0] >> 1, numbers[-1] >> 1
    remaining = (low ^ high).bit_length()
    prefix = low >> remaining
    modulus = prod(numbers)
    if accelerated:
        assert charge is None
        state = powmod(2, prefix, modulus)
        step = mpz(1) << remaining
        mask = step - 1
        return [powmod(state, step, n)*powmod(2, (n >> 1) & mask, n) % n for n in numbers]
    state = walk(mpz(1), prefix, prefix.bit_length(), modulus, charge)
    if not remaining:
        return [state % n for n in numbers]
    # The first separate gate receives the entire shared state, before projection.
    return [walk(state, n >> 1, remaining, n, charge) for n in numbers]


def run(rows, size, accelerated, charge=None):
    if size == 1:
        if accelerated:
            return [powmod(2, n >> 1, n) for row in rows for n in row]
        return [walk(mpz(1), n >> 1, n.bit_length()-1, n, charge) for row in rows for n in row]
    results = []
    for row in rows:
        for i in range(0, len(row), size):
            results.extend(together(row[i:i+size], accelerated, charge))
    return results


def sample(rng, factor_bits, per_row):
    """Four independent starts, one sampled physical row at each start."""
    factors = []
    while len(factors) < 3:
        p = rng.randrange((1 << (factor_bits-1))+1, 1 << factor_bits, 2)
        if p not in factors and fmpz(p).is_prime():
            factors.append(p)
    q = prod(factors)*factors[0]
    target = 1 << (3*q.bit_length()-6)
    d = (target+q-1)//q
    step = rng.randint(1, d >> 48)
    rows = []
    for _ in range(4):
        start = d + rng.randrange(d)
        t = rng.randrange(DOMAIN)
        numbers = []
        for i in range(WIDTH):
            n = 1 + q*(start + t*step + i)
            if gcd(n, WHEEL) == 1:
                assert target < n < 2*target < 3*target < q**3
                numbers.append(mpz(n))
                if len(numbers) == per_row:
                    break
        assert len(numbers) == per_row
        rows.append(numbers)
    assert len({n for row in rows for n in row}) == 4*per_row
    return factors, rows


def references(rows, factors):
    reference = []
    primes = passes = proofs = 0
    for row in rows:
        for value in row:
            n = int(value)
            residue = pow(2, (n-1)//2, n)
            reference.append(residue)
            prime = bool(fmpz(n).is_prime())
            passed = residue == (1 if n % 8 in (1, 7) else n-1)
            assert passed or not prime
            primes += prime
            if passed:
                passes += 1
                certified = any(prove(n, factors, 1, base) for base in (2, 3, 5, 7))
                assert certified == prime
                proofs += certified
    assert primes == proofs
    print("Labels, primes, Euler passes, proofs", len(reference), primes, passes, proofs)
    return reference


def charges(rows, reference):
    length = rows[0][0].bit_length()-1
    free = ALLOWANCE*length//N
    single = Charge(free)
    assert run(rows, 1, False, single) == reference
    assert single.gates == length*len(reference)
    print("Label bits, allowance, individual gates, charged bits",
          length+1, free, single.gates, single.bits)
    for size in SIZES:
        shared = Charge(free)
        assert run(rows, size, False, shared) == reference
        # Independent count using string prefixes rather than xor.
        common = []
        for row in rows:
            for i in range(0, len(row), size):
                digits = [bin(int(n)//2)[2:] for n in row[i:i+size]]
                common.append(next(j for j, group in enumerate(zip(*digits, strict=True))
                                   if len(set(group)) != 1))
        saved = single.gates - shared.gates
        assert saved == (size-1)*sum(common) and min(common) > 0
        print("Size, prefix range, gates, saved, percent saved, charged bits, ratio",
              size, min(common), max(common), shared.gates, saved,
              round(100*saved/single.gates, 3), shared.bits, round(shared.bits/single.bits, 5))


def benchmark(rows, reference, rng):
    methods = [(size, accelerated) for size in (1, *SIZES) for accelerated in (False, True)]
    samples = {key: [] for key in methods}
    for _ in range(5):
        rng.shuffle(methods)
        for size, accelerated in methods:
            start = process_time_ns()
            answers = run(rows, size, accelerated)
            elapsed = process_time_ns() - start
            assert answers == reference
            samples[size, accelerated].append(elapsed/1e6)
    for accelerated in (False, True):
        base = median(samples[1, accelerated])
        times = [median(samples[size, accelerated]) for size in SIZES]
        print("GMP" if accelerated else "Binary", "median CPU ms 1/2/4/8, ratios 2/4/8",
              *(round(t, 5) for t in (base, *times)), *(round(t/base, 4) for t in times))


def boundary_checks():
    # Include unequal bit lengths, shared divisors, repeats and a zero suffix.
    cases = [(9, 11, 13, 15), (15, 21, 33, 35), (65, 67, 69, 71), (25, 25), (9, 9, 11, 11)]
    for values in cases:
        expected = [pow(2, n//2, n) for n in values]
        for accelerated in (False, True):
            assert together(list(map(mpz, values)), accelerated) == expected


def charge_checks():
    """Recompute every tiny intermediate directly from the represented exponent."""
    checked = 0
    for size in SIZES:
        for numbers in combinations(range(65, 81, 2), size):
            digits = [bin(n//2)[2:] for n in numbers]
            shared = next(j for j, column in enumerate(zip(*digits)) if len(set(column)) > 1)
            x = 1
            gates = []
            for j in range(shared):
                y = pow(2, int(digits[0][:j+1], 2), prod(numbers))
                gates.append((x, y))
                x = y
            for n, bits in zip(numbers, digits, strict=True):
                previous = x
                for j in range(shared, len(bits)):
                    value = pow(2, int(bits[:j+1], 2), n)
                    gates.append((previous, value))
                    previous = value
            for free in (0, 3, 6, 10, 100):
                charge = Charge(free)
                result = together(list(map(mpz, numbers)), False, charge)
                assert result == [pow(2, n//2, n) for n in numbers]
                assert charge.gates == len(gates)
                assert charge.bits == sum(max(0, max(a, b).bit_length()-free) for a, b in gates)
                checked += 1
    print("Independent tiny charge checks", checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    boundary_checks()
    charge_checks()
    draws = Random(23_414_729)
    trials = Random(81_341)
    for bits, count in ((16, 64), (32, 32), (65, 16), (129, 8)):
        factors, rows = sample(draws, bits, count)
        expected = references(rows, factors)
        charges(rows, expected)
        benchmark(rows, expected, trials)
    print("CPU seconds", round(process_time()-started, 3))
