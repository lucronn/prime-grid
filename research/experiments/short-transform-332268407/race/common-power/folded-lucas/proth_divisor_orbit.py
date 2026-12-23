"""Decode up to five prime positions from one exact binary sum over square roots."""

from hashlib import sha256
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import fmpz, fq_default_ctx, fq_default_poly_ctx

from proth_arc import direct
from proth_divisor_band import MASK, MASK_DIGEST, RATE, factorial_bounds, probability_bounds
from proth_divisor_channels import ordered_block
from proth_divisor_order import products


SIZE = 5_900_000
BITS = 23
CAP = 5
FIELD = fq_default_ctx(2, BITS, "u")
POLYS = fq_default_poly_ctx(FIELD)


def element(index):
    return FIELD([(index >> i) & 1 for i in range(BITS)])


def integer(x):
    return sum(int(value) << i for i, value in enumerate(x.to_list()))


def tag(index):
    assert 0 < index <= SIZE
    x = element(index)
    return sum(integer(x**(2*j+1)) << (BITS*j) for j in range(CAP))


def locator(sums, degree):
    """Solve the leading Hankel equations. A null pivot column means singular."""
    rows = [sums[1+i:degree+2+i] for i in range(degree)]
    for j in range(degree):
        pivot = next((i for i in range(j, degree) if not rows[i][j].is_zero()), None)
        if pivot is None:
            return None
        rows[j], rows[pivot] = rows[pivot], rows[j]
        inverse = rows[j][j]**-1
        rows[j] = [c*inverse for c in rows[j]]
        for i in range(degree):
            if i != j:
                factor = rows[i][j]
                rows[i] = [a+factor*b for a, b in zip(rows[i], rows[j])]
    return POLYS([row[-1] for row in rows]+[FIELD.one()])


def encode(indices):
    result = 0
    for i in indices:
        result ^= tag(i)
    return result


def decode(value):
    """Return the unique support of size at most five, or None if inconsistent."""
    if value == 0:
        return []
    if not 0 < value < 1 << (BITS*CAP):
        return None
    sums = [FIELD.zero()]
    for i in range(1, 2*CAP+1):
        if i % 2:
            sums.append(element(value >> (BITS*(i//2))))
        else:
            sums.append(sums[i//2].square())
    for degree in range(CAP, 0, -1):
        polynomial = locator(sums, degree)
        if polynomial is None:
            continue
        indices = sorted(integer(x) for x, _ in polynomial.roots())
        if len(indices) != degree or indices[0] == 0 or indices[-1] > SIZE:
            return None
        return indices if encode(indices) == value else None
    return None


def guarded(n, depth, mask):
    """One prescribed parity before each squaring, for small moduli only."""
    count = work = 0
    for x in range(n):
        for i in range(depth):
            if (x ^ (mask >> i)) & 1:
                break
            x = x*x % n
            work += 1
        else:
            count += x == n-1
    return count, work


def small_checks():
    calls = controls = powers = 0
    for n in range(17, 10_000, 24):
        count = sum(x*x % n == n-1 for x in range(1, (n+1)//2))
        points = sum(gcd(a, v) == 1 for a, v in direct(n) if a % 4 == 1 and v > 0)
        assert points == count
        factors = fmpz(n).factor()
        assert count % 2 == (len(factors) == 1)
        powers += len(factors) == 1 and factors[0][1] > 1
        controls += 1
        if n > 1000:
            continue
        for depth in range(1, 5):
            splits = all((p-1) % (2 << depth) == 0 for p, _ in factors)
            expected = 1 << (depth*(len(factors)-1)) if splits else 0
            work = 0
            for mask in range(1 << depth):
                observed, cost = guarded(n, depth, mask)
                assert observed == expected
                work += cost
                calls += 1
            assert work == n*((1 << depth)-1)
    print("Circle comparisons, proper prime powers, guarded masks:", controls, powers, calls)


def actual_toy_sums():
    """Enumerate the roots directly, keeping both the empty and composite cases."""
    cases = successes = positive_composites = 0
    for m in (6, 8, 10):
        for factors in ((7, 13), (7, 19), (13, 19), (19, 31), (31, 37)):
            labels = [h for h in products(factors) if h < 1 << m]
            expected = []
            value = 0
            for i, h in enumerate(labels, 1):
                n = 1+(h << m)
                assert n % 24 == 17
                roots = [x for x in range(1, (n+1)//2) if x*x % n == n-1]
                if fmpz(n).is_prime():
                    assert pow(3, (n-1)//2, n) == n-1 and len(roots) == 1
                    expected.append(i)
                elif roots:
                    positive_composites += 1
                    assert len(roots) % 2 == 0
                value ^= encode([i]*len(roots))
            assert decode(value) == expected
            cases += 1
            successes += bool(expected)
    assert positive_composites and 0 < successes < cases
    print("Small family sums, nonempty, contributing composites:", cases, successes, positive_composites)


def projected():
    mask = MASK.read_bytes()
    assert sha256(mask).hexdigest() == MASK_DIGEST
    labels = ordered_block(mask, 255, SIZE)
    assert (int(labels[0]), int(labels[-1])) == (1, 34_147_818)
    rng = Random(SIZE)
    assert decode(18658033372868019258229971589137862) == [1, 41, 271, 513, SIZE]
    tests = [[], [1], [SIZE], [1, SIZE], list(range(SIZE-4, SIZE+1))]
    tests.extend(sorted(rng.sample(range(1, SIZE+1), count))
                 for count in range(1, CAP+1) for _ in range(100))
    for indices in tests:
        result = decode(encode(indices))
        assert result == indices
        for i in result:
            j = int(labels[i-1])
            assert mask[j//8] & (1 << (j % 8))
    hit = probability_bounds(SIZE, RATE)[0][0]
    overflow = factorial_bounds(SIZE, RATE)[1][CAP+1]
    assert (hit-overflow)*100000 > 50122
    print("Projected cases, selected labels:", len(tests), len(labels))
    print("Any hit lower, overflow upper, success lower:", *map(float, (hit, overflow, hit-overflow)))


def low_window():
    """Check a chronological bit cut after summing out one low block."""
    checks = 0
    for s in range(5, 30):
        y = 1 << s
        x = y*y
        size = 1 << ((s-2)//3)
        for i in range(1, size+1):
            for j in range(1, size+1):
                target = x//4+i*y+j*j-1
                # target*x <= u^2+1 < (target+1)*x
                first = isqrt(target*x-2)+1
                last = isqrt((target+1)*x-2)
                assert 0 <= first <= x and last < x
                assert last-first+1 == (i != j)
                checks += 1
    print("Low-window entries:", checks)


def main():
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    assert [i for i, c in enumerate(FIELD.modulus().coeffs()) if c] == [0, 5, 23]
    start = process_time()
    small_checks()
    actual_toy_sums()
    low_window()
    projected()
    print("CPU seconds:", round(process_time()-start, 3))


if __name__ == "__main__":
    main()
