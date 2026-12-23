"""A weighted mean hitting time and the finite-observation obstruction."""

from fractions import Fraction
from itertools import combinations
from math import comb, gcd
from random import Random
from time import process_time

from flint import ctx, fmpq_mat, fmpz, fmpz_mod_poly_ctx

SIZE = 1 << 26
FIELD = 67_108_879
WIDTH = 29
COUNT = 27
BITS = COUNT+4*WIDTH
MOD = 1 << BITS
RING = fmpz_mod_poly_ctx(FIELD)


def weight(i):
    return 1+sum(pow(i, j+1, FIELD) << (COUNT+WIDTH*j) for j in range(4))


def decode(value):
    amount = value % (1 << COUNT)
    if amount > 4:
        return amount, None
    if amount == 0:
        return 0, []
    sums = [(value >> (COUNT+WIDTH*j)) % (1 << WIDTH) for j in range(amount)]
    coefficients = [1]
    for d in range(1, amount+1):
        total = sum(coefficients[d-j]*sums[j-1] for j in range(1, d+1))
        coefficients.append(-total*pow(d, -1, FIELD) % FIELD)
    roots = RING(coefficients[::-1]).roots()
    labels = sorted(int(i) for i, e in roots if e == 1)
    assert len(labels) == amount and labels[-1] < SIZE
    assert sum(map(weight, labels)) % MOD == value
    return amount, labels


def waiting(labels):
    """Solve the exact hitting-time equations on the nonabsorbing states."""
    size = len(labels)
    matrix = fmpq_mat(size, size)
    vector = fmpq_mat(size, 1)
    for j, (i, n, units) in enumerate(labels):
        matrix[j, j] = units
        vector[j, 0] = weight(i)*(n-1)
    solution = matrix.solve(vector)
    total = sum(solution[j, 0] for j in range(size))
    return Fraction(int(total.p), int(total.q))


def readout(x):
    assert x.denominator % 2
    return (x.numerator*pow(x.denominator, -1, MOD)) % MOD


def direct():
    # All nonzero residues on small inputs, including the old trace and zero-profile examples.
    ns = (233, 14849, 17*233*127, 59393, 237569)
    controls = [(i, n, sum(gcd(x, n) == 1 for x in range(1, n))) for i, n in enumerate(ns)]
    result = waiting(controls)
    assert result == sum(Fraction(weight(i)*(n-1), int(fmpz(n).euler_phi()))
                         for i, n, _ in controls)
    assert waiting(controls[:1]) == weight(0)
    assert gcd(31, 14849) == 31 and ns[2] % 127 == 0
    print("Direct gcd counts, n and phi", [(n, units) for _, n, units in controls])


def counterexamples():
    for u, s, p, gap in [(64, 2317794331, 17135747, 127),
                          (71, 85445899, 17135747, 141),
                          (147, 106917859, 16788067, 293)]:
        n = 1+58*(s << u)**2
        q, rem = divmod(n, p)
        assert not rem and fmpz(p).is_prime() and fmpz(q).is_prime()
        ratio = Fraction(n-1, (p-1)*(q-1))
        assert ratio.denominator % 2 == 1
        assert (ratio.numerator & -ratio.numerator) == 1 << gap
        print("Semiprime bits, gap, 143-bit residue", n.bit_length(), gap, readout(ratio))


def batches():
    # Deliberately constructed controls with verified factorizations at one reduced exponent.
    prime_ids = [73, 89, 167, 168, 173]
    composites = [(773, 37), (789, 61), (17819131, 16788067)]
    data = {}
    for i, p in [(i, 0) for i in prime_ids]+composites:
        n = 1+(29*(3073+6*i)**2 << 295)
        if p:
            q, rem = divmod(n, p)
            assert not rem and fmpz(p).is_prime() and fmpz(q).is_prime() and p != q
            units = (p-1)*(q-1)
        else:
            assert fmpz(n).is_prime()
            units = n-1
        assert (pow(3, (n-1)//2, n) == n-1) == (p == 0)
        data[i] = i, n, units
    checked = 0
    for length in range(1, len(data)+1):
        for ids in combinations(data, length):
            expected = sorted(set(ids).intersection(prime_ids))
            rows = [data[i] for i in ids]
            total = waiting(rows)
            # Absorb successfully with probability 2^-351, otherwise probe for a nonunit.
            hold = (1 << 351)-1
            absorbed = sum(Fraction(weight(i)*(n-1), n-1+hold*(n-1-units))
                           for i, n, units in rows)
            target = sum(map(weight, expected))
            assert 0 <= absorbed-target < Fraction(1, 16)
            assert readout(absorbed) == readout(total) == round(absorbed) % MOD
            amount, recovered = decode(readout(total))
            assert amount == len(expected)
            assert recovered == (expected if amount <= 4 else None)
            checked += 1
    # The 354-bit member has a uniquely dominant failure term in this batch.
    for i, n, units in data.values():
        if i in prime_ids:
            continue
        failure = Fraction(n-1-units, n-1)
        gap = 293 if i == 17819131 else 291
        assert (failure.denominator & -failure.denominator) == 1 << gap
    for length in (2, 3, 8, 16):
        partial = 0
        for i, n, units in data.values():
            failure = Fraction(n-1-units, n-1)
            partial += weight(i)*sum(failure**t for t in range(length))
        assert (partial.denominator & -partial.denominator) == 1 << (293*(length-1))
    print("Reduced subset checks", checked)


def planted():
    rng = Random(58332192807)
    for length in range(7):
        for j in range(128):
            if j == 0:
                labels = [0, SIZE-1, 1, SIZE-2, 2, SIZE-3][:length]
            else:
                labels = rng.sample(range(SIZE), length)
            noise = Fraction((1 << 51353)*rng.getrandbits(40), rng.getrandbits(40) | 1)
            total = sum(map(weight, labels))+noise
            assert decode(readout(total)) == (length, sorted(labels) if length <= 4 else None)
    print("Planted sets", 7*128)


def limits():
    assert fmpz(FIELD).is_prime() and FIELD > SIZE and 4*(FIELD-1) < 1 << WIDTH
    assert BITS == 143 and 51353 > BITS
    for h in range(6):
        assert h*(5-h) <= 6*(1 <= h <= 4)
    lower = min((4*x-Fraction(11, 10)*x*x)/6 for x in (Fraction(3, 2), Fraction(11, 5)))
    print("Supply moment lower bound", lower, float(lower))
    # Polynomial expectation check by finite differences on smaller grids.
    for r in range(2, 10):
        period = 1 << r
        assert all(comb(period, j) % 2 == 0 for j in range(1, period))
        for x in range(period, 3*period):
            y = Fraction(1)
            for j in range(period+1, 2*period):
                y *= Fraction(x-j, -j)
            assert y.denominator % 2 and y.numerator % 2 == int(x % period == 0)
    print("Polynomial checks passed")


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    limits()
    direct()
    counterexamples()
    batches()
    planted()
    print("CPU seconds", process_time()-start)
