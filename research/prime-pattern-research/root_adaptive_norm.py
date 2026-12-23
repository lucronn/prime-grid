"""Test short denominator squares in a dyadic extension without dense field vectors."""

from collections import Counter
from itertools import product
from random import Random

from binary_rank import timed
from character import jacobi
from cubic_short import draw_bank
from dyadic import N_BITS
from eta import BOUND
from root_adaptive import compressed, reduce_pairs, weight_at
from root_descent_check import short_root
from root_mixed_check import norm, reference_mul
from root_mixed_price import M, SHORT
from structure import primes_through


def double_roots(poly, p):
    """Compute Q(z)Q(-z) as a polynomial in z squared. The degree never grows."""
    output = [0]*len(poly)
    for parity, sign in ((0, 1), (1, -1)):
        part = poly[parity::2]
        for i, x in enumerate(part):
            for j, y in enumerate(part):
                output[i+j+parity] += sign*x*y
    return [x % p for x in output]


def value_at(poly, x, p):
    result = 0
    for a in reversed(poly):
        result = (result*x+a) % p
    return result


def leaves(c, m, p):
    """Each returned (constant, degree) defines an irreducible binomial over F_p."""
    assert c % p and p % 4 == 1
    if m == 1 or jacobi(c, p) == -1:
        yield c, m
        return
    nonresidue = next(x for x in range(2, p) if jacobi(x, p) == -1)
    y = short_root(c, p, -nonresidue)
    yield from leaves(y, m//2, p)
    yield from leaves(p-y, m//2, p)


def local_test(coefficients, k, n, m, p, counts):
    """Coefficients encode 2k times the square, so undo this scalar at every leaf."""
    constant = pow(k*pow(2, n, p), -1, p)
    scale = pow(2*k, -1, p)
    poly = [x*scale % p for x in coefficients]
    groups = sorted(leaves(constant, m, p), key=lambda pair: pair[1])
    degree = 1
    for c, target in groups:
        while degree < target:
            poly = double_roots(poly, p)
            degree *= 2
            counts["polynomial steps"] += 1
        counts["leaf checks"] += 1
        if jacobi(value_at(poly, c, p), p) == -1:
            return False
    return True


def multiply(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


def controls():
    counts = Counter()
    rng = Random(20261216)
    for p in primes_through(97):
        if p % 4 != 1:
            continue
        for m, k in product((2, 4, 8, 16), (1, 4, 7)):
            n = 3*m+1
            c = pow(k << n, -1, p)
            factors = list(leaves(c, m, p))
            whole = [1]
            for root, degree in factors:
                whole = multiply(whole, [-root]+[0]*(degree-1)+[1])
            assert [x % p for x in whole] == [-c % p]+[0]*(m-1)+[1]
            counts["factorizations"] += 1
            for case in range(12):
                a = tuple(rng.randrange(p) for _ in range(m))
                if case == 0:
                    a = (0,)*m
                if case % 2 == 0:
                    a = reference_mul(a, a, p, c)
                expected = True
                for root, degree in factors:
                    folded = [0]*degree
                    for i, x in enumerate(a):
                        folded[i % degree] += x*root**(i//degree)
                    test = norm(tuple(x % p for x in folded), p, root)
                    expected &= jacobi(test, p) != -1
                    counts["direct norms"] += 1
                result = local_test([x*2*k for x in a], k, n, m, p, counts)
                assert expected == result and (case % 2 or result)
                counts["checks"] += 1
                counts["rejections"] += not result
    print("small norm audit", dict(counts))


def diagnostic():
    times, counts = Counter(), Counter()
    with timed(times, "bank"):
        bank = draw_bank(32, Random(20261216), counts)
        assert len(set(bank)) == 32 and min(bank) > SHORT
    with timed(times, "prepare"):
        grid = list(range(1, 47, 3))+[BOUND-3*j for j in range(16)]
        requests = []
        for p in bank:
            c = pow(2, N_BITS, p)
            for k in grid:
                if p % 4 == 1 and jacobi(k*c, p) == -1:
                    requests.append((k, p*jacobi(k*c-1, p)))
        small = [p for p in primes_through(97) if p % 4 == 1]
        t = M//3
    sizes = []
    samples = []
    with timed(times, "directions"):
        for k, d in requests:
            for h in range(1, 5):
                w = weight_at(N_BITS, k, M, t, h)
                (a, b), _ = reduce_pairs(w, abs(d))
                height = max(a, abs(b))
                sizes.append(height.bit_length())
                mult = 2**128//height
                assert mult >= 16
                samples.append((k, d, h, a, b, mult))
    results = Counter()
    examples = []
    with timed(times, "carries"):
        for k, d, h, a, b, mult in samples:
            for j in range(1, 17):
                group = "short" if k < 64 else "large"
                results[group, "trials"] += 1
                poly, digits = compressed(N_BITS, k, M, t, h, j*a, j*b, d)
                bound = 2*k*M*(1+abs(d))*2**256//(2**316-1)
                if abs(digits[2*t+1]) <= bound:
                    results[group, "first carry"] += 1
                passed = max(map(abs, digits.values())) <= bound
                results[group, "all carries"] += passed
                if passed or j == 1:
                    examples.append((k, d, h, poly, passed))
    filters = Counter()
    with timed(times, "local filters"):
        for k, d, h, poly, passed in examples:
            p = abs(d)
            filters["examples"] += 1
            if local_test(poly, k, N_BITS, M, p, filters):
                filters["probe passed"] += 1
                if all(local_test(poly, k, N_BITS, M, q, filters) for q in small if k % q):
                    filters["all passed"] += 1
                    filters["with carry bound"] += passed
    with timed(times, "positive controls"):
        for k, d, h, a, b, mult in samples:
            root = [a]+[0]*(h-1)+[b]
            poly = [2*k*x for x in multiply(root, root)]
            assert local_test(poly, k, N_BITS, M, abs(d), counts)
            assert all(local_test(poly, k, N_BITS, M, q, counts) for q in small if k % q)
            counts["planted squares"] += 1
    print("requests, directions, height bit range, minimum multiple cap", len(requests),
          len(samples), (min(sizes), max(sizes)), min(row[-1] for row in samples))
    print("carries", dict(results), "local diagnostics", dict(filters))
    print("sampler and positive controls", dict(counts), "seconds", dict(times))


if __name__ == "__main__":
    controls()
    diagnostic()
