"""Parity of paths of a lazy walk on the cubic profiles of squarefree divisors."""

from functools import cache
from itertools import product
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz
from proth_cm58cubic import B, LOGS, MODULI, equations, period, prepare, profile, residue, test_at_prime

GROUP = tuple(product(range(3), repeat=2))
GRID = 63


def pair(n):
    return LOGS[0][n % 7], LOGS[1][n % 9]


def paths(steps):
    """Unnormalized walk. A point is present if the path count is odd."""
    odd = {(0,)*len(steps[0])}
    for step in steps:
        shifted = {tuple((a+b) % 3 for a, b in zip(x, step, strict=True)) for x in odd}
        odd ^= shifted
    return odd


def prediction(v):
    return {(0,)*len(v)} ^ {v}


def line_rule(v, steps):
    """Fourier characterization for a nonzero input profile."""
    assert any(v)
    opposite = tuple(-a % 3 for a in v)
    if any(step not in (v, opposite) for step in steps):
        return False
    return tuple(sum(col) % 3 for col in zip(*steps)) == v


def cell_rows():
    """Parity of ordinary interval sizes as functions of an odd argument mod 126."""
    reps = [r for r in range(1, 2*GRID, 2) if gcd(r, GRID) == 1]
    rows = []
    for k in range(GRID//2):
        counts = [((k+1)*r//GRID - k*r//GRID) % 2 for r in reps]
        rows.append(sum(value << j for j, value in enumerate(counts)))
    return reps, rows


@cache
def masks():
    """Return the cells and eight output bits updated by each cell."""
    reps, rows = cell_rows()
    basis = {}
    for k, row in enumerate(rows):
        cells = 1 << k
        while row:
            j = row.bit_length()-1
            if j not in basis:
                basis[j] = row, cells
                break
            row ^= basis[j][0]
            cells ^= basis[j][1]
    assert len(basis) == 18

    outputs = [0]*len(rows)
    for bit, target in enumerate(GROUP[1:]):
        row = sum(1 << j for j, r in enumerate(reps) if pair(r) == target)
        cells = 0
        while row:
            vector, combination = basis[row.bit_length()-1]
            cells ^= combination
            row ^= vector
        for k in range(len(rows)):
            if cells >> k & 1:
                outputs[k] |= 1 << bit
    return tuple((k, bits) for k, bits in enumerate(outputs) if bits)


def observe(n):
    """Only n is supplied. Do not stop on a nonunit or retain a divisor."""
    assert n > 1 and gcd(n, 126) == 1
    out = samples = 0
    for k, bits in masks():
        low = k*n//GRID
        high = (k+1)*n//GRID
        samples += high-low
        if sum(gcd(n, x) == 1 for x in range(low+1, high+1)) % 2:
            out ^= bits
    remaining = {v for bit, v in enumerate(GROUP[1:]) if out >> bit & 1}
    if len(remaining) % 2:
        remaining.add((0, 0))
    a, b = pair(n)
    return {((a-x) % 3, (b-y) % 3) for x, y in remaining}, samples


def direct():
    start = process_time()
    print("Grid and shared cells", GRID, masks())
    accepted = primes = repeated = total = 0
    for n in range(3, 4096, 2):
        if gcd(n, GRID) != 1:
            continue
        out, _ = observe(n)
        factors = fmpz(n).factor()
        steps = [pair(int(p)) for p, e in factors]
        assert out == paths(steps)
        v = pair(n)
        passed = out == prediction(v)
        if any(v):
            assert passed == line_rule(v, steps)
        prime = bool(fmpz(n).is_prime())
        assert passed or not prime
        accepted += passed
        primes += prime
        repeated += any(e > 1 for p, e in factors)
        total += 1
    print("Direct grid inputs, primes, repeated, composite passes, CPU",
          total, primes, repeated, accepted-primes, process_time()-start)

    for u in (5, 6, 7, 8):
        n = 1+58*4**u
        start = process_time()
        out, samples = observe(n)
        elapsed = process_time()-start
        start = process_time()
        for _ in range(2000):
            prime = pow(3, (n-1)//2, n) == n-1
        power = (process_time()-start)/2000
        assert prime == bool(fmpz(n).is_prime())
        assert out == paths([pair(int(p)) for p, _ in fmpz(n).factor()])
        print("Direct n, samples, passes, CPU, Proth CPU", n, samples,
              out == prediction(pair(n)), elapsed, power)


def deck():
    """The action on the three conjugates depends only on the total profile."""
    counts = [1, 0, 0]
    for _ in range(6):
        counts = [counts[j] + counts[j-1] for j in range(3)]
    for n, expected in ((233, 3), (14849, 0)):
        assert pair(n) == (2, 0) and n % GRID == 44
        trace64 = 3*counts[-pair(n)[1]]
        roots = sum((x**3-3*x+1) % n == 0 for x in range(n))
        out, _ = observe(n)
        assert trace64 == 66 and roots == expected
        assert (out == prediction(pair(n))) == bool(roots)
        print("Deck n, trace times 64, roots, odd endpoints", n, trace64, roots, sorted(out))


def controls(bad, u, first, size):
    start = process_time()
    data = []
    for i in range(first, first+size):
        s = 3073+6*i
        n = 1+58*(s << u)**2
        if gcd(n, bad) != 1:
            continue
        assert 29*s*s < 1 << (2*u+1)
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        assert prod(p**e for p, e in factors) == n
        prime = bool(fmpz(n).is_prime())
        assert prime == (pow(3, (n-1)//2, n) == n-1)
        data.append((n, factors, prime))
    prepared = process_time()
    first_cubic = first_walk = six = full = both = primes = zeros = 0
    for n, factors, prime in data:
        v = profile(n)
        steps = [profile(p) for p, _ in factors]
        checks = [all(residue(form, p) == 0 for p, _ in factors) for form in equations(v)]
        small = paths([step[:2] for step in steps]) == prediction(v[:2])
        passed = paths(steps) == prediction(v)
        if any(v):
            assert passed == line_rule(v, steps)
            assert not passed or all(checks)
        else:
            zeros += 1
        if any(v[:2]):
            assert small == line_rule(v[:2], [step[:2] for step in steps])
            assert not small or checks[0]
        if prime:
            assert all(checks) and small and passed
            primes += 1
            continue
        first_cubic += checks[0]
        first_walk += small
        six += all(checks)
        full += passed
        both += passed and all(checks)
    print("u, rows, primes, zero profiles, composite passes (first, pair, six, full, joint)",
          u, len(data), primes, zeros, first_cubic, first_walk, six, full, both)
    print("CPU prep with factors, comparisons", prepared-start, process_time()-prepared)


def witnesses():
    for u, s, p, passes in [(64, 2317794331, 17135747, False),
                            (71, 85445899, 17135747, False),
                            (147, 106917859, 16788067, True)]:
        n = 1+58*(s << u)**2
        q, rem = divmod(n, p)
        assert not rem and B < p < q and fmpz(p).is_prime() and fmpz(q).is_prime()
        steps = [profile(p), profile(q)]
        assert (paths(steps) == prediction(profile(n))) == passes
        out = paths([pair(p), pair(q)])
        assert (out == prediction(pair(n))) == passes
        assert 29*s*s < 1 << (2*u+1) and pow(3, (n-1)//2, n) != n-1
        for form in equations(profile(n)):
            poly = period(form)[1]
            assert test_at_prime(poly, p) == test_at_prime(poly, q) == 3
        print("Witness bits, p, q, steps, pass", n.bit_length(), p, q, steps, passes)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    deck()
    direct()
    witnesses()
    bad = prepare()
    controls(bad, 18, 0, 4096)
    controls(bad, 23, 58117, 1024)
    print("CPU", process_time()-start)

