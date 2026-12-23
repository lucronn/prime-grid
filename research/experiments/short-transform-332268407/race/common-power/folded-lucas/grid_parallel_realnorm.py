"""Direct real cyclotomic generation, aggregate readout, and exact size checks."""
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz, fmpz_mat, fmpz_poly

from grid_strip_holdout import small_primes

X = fmpz_poly([0, 1])
M = 160_044_210
STEPS = 148
SLOTS = 1 << 20


def constants():
    raw = (STEPS+1)*SLOTS
    projective = (STEPS+1+64)*(SLOTS//2)
    rank_bits = max(raw, projective)
    assert rank_bits+1+1_000_000 < M
    assert rank_bits+62 < M
    assert 332_192_871 < 3*M-1
    assert 4*3_026_094+75 < M-5
    assert 2*(166_096_406-M)+26 < M-5
    assert 332_192_810 >= 2*M
    # Constants of the relative height argument, all in base-two logs.
    copies = 1 << 24
    twists = copies**2
    limit = 1 << 56
    assert limit-57 > 56*(2*twists+M)
    assert M+49 < 1 << 28
    margin = 48*copies*twists - (twists+copies**2)*(1 << 27)
    loss = (copies+twists)*(copies+twists*limit)
    assert margin*(1 << 80) > loss
    assert (1 << (STEPS-80))-M > 1 << 67
    print("Rank bits, relative log measure lower bound, resulting log size",
          rank_bits, margin/loss, 1 << (STEPS-80))
    # A tighter check for signed sums on the enlarged smooth grid.
    twists = list(small_primes(50_000))[1:5001]
    copies = 110
    assert len(twists) == 5000 and sum(twists) == 114_503_876
    theta = prod(twists).bit_length()-1
    assert theta == 69689
    degree_bound = (2*7**3) << (7*(56+1+30))
    log_dimension = (degree_bound*(copies+len(twists))).bit_length()
    assert log_dimension == 631
    margin = 2*theta*copies-log_dimension*(len(twists)+copies**2)
    loss = 2*(copies+len(twists))*(copies+sum(twists))
    minimum_bits = (margin << 56)//loss
    ceiling = 1 << 38
    minimum_lcm = 694_031_743*332_192_810-34*2**34
    assert minimum_bits > ceiling+30
    assert 3*(1 << 56)+56+minimum_bits+1 < minimum_lcm
    print("56-level log bound, storage ceiling, lcm log floor",
          minimum_bits, ceiling, minimum_lcm)


def audit_population():
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"smooth-check"
        run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-O3",
             "grid_parallel_smooth_audit.cpp", "-o", binary], check=True)
        run(["rtk", "proxy", binary], check=True)


def direct_norm(m, indices):
    """Successive products under z -> -z in the negacyclic power basis."""
    width = 1 << (m-1)
    coeffs = [0]*width
    coeffs[0] = 1
    for index in indices:
        j = abs(index)
        assert 0 < j < width//2
        coeffs[j] = 1 if index > 0 else -1
        coeffs[width-j] = -coeffs[j]
    while width > 2:
        even = fmpz_poly(coeffs[::2])
        odd = fmpz_poly(coeffs[1::2])
        step = even**2 - X*odd**2
        width //= 2
        coeffs = (step.truncate(width)-step.right_shift(width)).coeffs()
    assert len(coeffs) == 1
    return abs(int(coeffs[0]))


def traces(m):
    """T_j(z+1/z)=z^j+1/z^j. T_{2^(m-2)} is the real minimal polynomial."""
    out = [fmpz_poly([2]), X]
    while len(out) <= 1 << (m-2):
        out.append(out[-1].left_shift(1)-out[-2])
    return out


def resultant_norm(trace, indices):
    f = fmpz_poly([1])
    for j in indices:
        f += trace[j] if j > 0 else -trace[-j]
    return abs(int(trace[-1].resultant(f)))


def certify_odd_norm(n, order):
    """Check the two possible lifts of the signed factor sum."""
    assert n > 1 and n % 2 == 1 and order >= 8 and 2*n < order**3
    sign = 1 if n % order == 1 else -1
    assert (n-sign) % order == 0
    if isqrt(n)**2 == n:
        return False
    quotient = (n-sign)//order
    low = quotient % order
    for total in (low, low-order):
        pair = (quotient-total)//order
        discriminant = total**2-4*sign*pair
        if pair == 0 or discriminant < 0:
            continue
        root = isqrt(discriminant)
        if root**2 == discriminant:
            a = sign*((total+root)//2)
            b = sign*((total-root)//2)
            assert (1+a*order)*(1+b*order) == sign*n
            assert a and b
            return False
    return True


def search(m, pairs):
    start = process_time()
    hits = {}
    rejected = set()
    tries = 0
    minimum = None
    for other in combinations(range(2, 1 << (m-2)), pairs-1):
        for signs in product((1, -1), repeat=pairs-1):
            indices = (1,)+tuple(s*j for j, s in zip(other, signs))
            n = direct_norm(m, indices)
            tries += 1
            if n <= 1:
                continue
            if minimum is None or n < minimum[0]:
                minimum = n, indices
            if 2*n < 1 << (3*m):
                if certify_odd_norm(n, 1 << m):
                    hits.setdefault(n, indices)
                else:
                    rejected.add(n)
    elapsed = process_time()-start
    assert minimum is not None
    trace = traces(m)
    for n, indices in [minimum, *hits.items()]:
        assert resultant_norm(trace, indices) == n
        assert n % (1 << m) in (1, (1 << m)-1)
    assert all(fmpz(n).is_prime() for n in hits)
    assert not any(fmpz(n).is_prime() for n in rejected)
    largest = max(hits, default=0)
    print("m, pairs, proposals, distinct primes/composites, min bits >1, largest, seed, CPU s",
          m, pairs, tries, len(hits), len(rejected), minimum[0].bit_length(), largest,
          hits.get(largest), round(elapsed, 4))
    return set(hits)


def readout(modulus, norm, derivative):
    """Remove all factors of the norm shared with its derivative."""
    hit = gcd(modulus, norm)
    while True:
        overlap = gcd(hit, derivative)
        if overlap == 1:
            return hit
        hit //= overlap


def derivative_controls():
    # Exhaust the signed one- and two-pair seeds in two small real fields.
    cases = Counter()
    for m in (5, 6):
        order = 1 << m
        trace = traces(m)
        degree = len(trace)-1
        polynomial = trace[-1]
        indices = [(j,) for j in range(1, degree)]
        indices += [(i, s*j) for i, j in combinations(range(1, degree), 2)
                    for s in (-1, 1)]
        # These labels satisfy the direct norm split condition by the size cap.
        labels = list(range(order+1, (order-1)**2, order))
        modulus = lcm(*labels)
        primes = [p for p in labels if fmpz(p).is_prime()]
        for seed in indices:
            # det(t+F) over the real power basis via multiplication matrices.
            f = fmpz_poly([1])
            for j in seed:
                f += trace[j] if j > 0 else -trace[-j]
            rows = []
            for _ in range(degree):
                rows.append([f[j] for j in range(degree)])
                f = f.left_shift(1) % polynomial
            characteristic = (-fmpz_mat(rows)).charpoly()
            norm, derivative = int(characteristic[0]), int(characteristic[1])
            assert abs(norm) == direct_norm(m, seed)
            accepted = readout(modulus, norm, derivative)
            expected = prod(p for p in primes if norm % p == 0 and derivative % p)
            assert accepted == expected
            cases["total"] += 1
            cases["productive"] += accepted > 1
            cases["filtered"] += gcd(norm, modulus) != accepted
    print("Small derivative checks", dict(cases))
    assert cases == {"total": 274, "productive": 40, "filtered": 23}


def sparse_extension():
    """Repeat the best small pattern with its two high exponents tied to 1/8."""
    for m in (8, 9, 10, 12, 16, 20, 22):
        width = 1 << (m-1)
        row = {0: fmpz(1)}
        for j in (1, width//4+2, width//4+3):
            row[j] = fmpz(1)
            row[width-j] = fmpz(-1)
        peak = len(row)
        while width > 2:
            next_row = Counter()
            for i, a in row.items():
                for j, b in row.items():
                    if i > j or (i+j) % 2:
                        continue
                    shift, power = divmod(i+j, width)
                    sign = -1 if (i+shift) % 2 else 1
                    next_row[power//2] += sign*(1 if i == j else 2)*a*b
            row = {j: a for j, a in next_row.items() if a}
            width //= 2
            peak = max(peak, len(row))
        assert set(row) == {0} and peak <= 28
        n = abs(row[0])
        if m <= 12:
            offset = 1 << (m-3)
            assert n == direct_norm(m, (1, offset+2, offset+3))
        print("Extended m, peak terms, norm bits, admissible bits", m, peak,
              n.bit_length(), 3*m-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    constants()
    audit_population()
    found = set()
    for pairs, last_m in ((2, 10), (3, 9)):
        for exponent in range(5, last_m+1):
            found.update(search(exponent, pairs))
    print("Total distinct generated primes", len(found))
    assert len(found) == 379 and max(found) == 66_128_383
    assert all(max(found) % p for p in small_primes(isqrt(max(found))))
    derivative_controls()
    sparse_extension()
