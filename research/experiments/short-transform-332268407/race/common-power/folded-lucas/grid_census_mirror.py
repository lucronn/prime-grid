"""Test Pell sign reflection and the last four Lucas squares on small numbers."""
from itertools import permutations
from math import prod
from statistics import median
from time import process_time, process_time_ns

from flint import ctx, fmpz, fmpz_poly

from grid_census_pole import advance, mersenne


def constraint_check(power):
    """Rank on prefixes, eliminating the largest index first, one row per relation."""
    k = 1 << power
    # Variables f_i,g_i are columns 2i-2 and 2i-1. Constants do not affect rank.
    def f(i):
        return 1 << (2*i-2)

    def g(i):
        return 1 << (2*i-1)

    rows = [f(1), g(1), g(k)]
    rows.extend(f(k-i) ^ g(i) for i in range(1, k))
    rows.extend(f(i) ^ g(i) ^ g(2*i) for i in range(1, k//2+1))
    # Move g variables past f to project onto the f prefix only.
    separate = [1 << (i//2+(i % 2)*k) for i in range(2*k)]

    def rank_profile(order):
        leading = set()
        rows_by_pivot = {}
        for row in rows:
            mask = 0
            while row:
                bit = row & -row
                mask ^= order[bit.bit_length()-1]
                row ^= bit
            while mask:
                pivot = mask.bit_length()-1
                if pivot not in rows_by_pivot:
                    rows_by_pivot[pivot] = mask
                    leading.add(pivot)
                    break
                mask ^= rows_by_pivot[pivot]
        return leading

    joint = rank_profile([1 << i for i in range(2*k)])
    trace = rank_profile(separate)
    for h in range(1, k//2+1):
        assert sum(i < h for i in trace) == 1+int(h == k//2)
        assert sum(i < 2*h for i in joint) == 2+h//2+max(0, h-k//4)


def signs_at_prime(p):
    """Compare the identities with actual powers of 2+sqrt(3)."""
    q = mersenne(p)
    assert q.is_prime()
    k = 1 << (p-2)
    epsilon = (-1)**((p-1)//2)
    a, b = fmpz(1), fmpz(0)
    f, g = [], []
    for _ in range(k+1):
        f.append(int(a.jacobi(q)))
        g.append(int(b.jacobi(q)))
        a, b = (2*a+3*b) % q, (a+2*b) % q
    assert g[k] == epsilon and f[k] == 0
    for i in range(1, k):
        assert f[k-i] == epsilon*g[i]
    for i in range(1, k//2+1):
        assert g[2*i] == f[i]*g[i]
    h = k//4+1
    assert g[h]*f[h]*g[h-2]*f[h-2] == f[4]
    # Rebuild the remaining trace signs using just the strict lower half.
    recovered = f[:k//2]
    recovered.append(epsilon*prod(f[1 << j] for j in range(p-3)))
    for i in range(k//2+1, k):
        recovered.append(recovered[k-i]*recovered[2*i-k])
    assert recovered == f[:k]


def rotations(t):
    # Homogeneous Chebyshev maps with denominators cleared.
    d = t*t+1
    a, b = 2*(t*t-1), 4*t
    numerator, scale = a, d
    for _ in range(3):
        scale *= scale
        numerator = numerator*numerator-2*scale
    assert a*a+b*b == 4*d*d
    return d, a, b, scale, numerator


def degree_check(m):
    """Check the extremal example exactly in the cyclotomic field."""
    z = fmpz_poly([0, 1])
    modulus = z**(m//2)+1
    imaginary = z**(m//4)
    # Store 5*x_i with v = (3+4i)/5, clearing the denominator.
    points = [((3+4*imaginary)*z**i + (3-4*imaginary)*z**(m-i)) % modulus
              for i in range(m)]
    assert len({tuple(map(int, x.coeffs())) for x in points}) == m
    target = ((3+4*imaginary)**m + (3-4*imaginary)**m) % modulus
    assert target.degree() == 0 and abs(int(target[0])) < 2*5**m
    for x in points:
        scale = 5
        for _ in range(m.bit_length()-1):
            scale *= scale
            x = (x*x-2*scale) % modulus
        assert x == target
    # The distinct images under the automorphisms fixing sqrt(2)
    # give the degrees over Q(sqrt(2)).
    degrees = [len({a*i % m for a in range(1, m, 8)}) for i in range(m)]
    assert max(degrees) == m//8
    threshold = m//8
    while threshold > 1:
        assert sum(d >= threshold for d in degrees) == m-4*threshold
        threshold //= 2
    print("Rotation order, maximum degree, count at maximum", m, max(degrees), degrees.count(max(degrees)))


def screen(x, modulus, root, tests, check=False):
    """Return the possible signs of C_(p-3) / root after each rotation."""
    branches = {-1, 1}
    for d, a, b, scale, numerator in tests:
        half = root >> 1
        offsets = [a, b, half*(a+b), half*(a-b)]
        values = [d*x+sign*r for r in offsets for sign in (-1, 1)]
        symbol = prod(v.jacobi(modulus) for v in values)
        if check:
            direct = scale*advance(x, 3, modulus)-numerator
            assert (prod(values)-direct) % modulus == 0
            assert symbol == direct.jacobi(modulus)
        branches = {s for s in branches if (s*scale*root-numerator).jacobi(modulus) == symbol}
        yield branches
        if not branches:
            return


def false_pass():
    # Check every integer parameter locally at the two known components of 2047.
    x = advance(fmpz(4), 5, fmpz(2047))
    value = advance(x, 3, fmpz(2047))
    assert x == 119 and value == 282 and 23*89 == 2047
    for q in (23, 89):
        for t in range(q):
            _, _, _, scale, numerator = rotations(t)
            lhs = (value*scale-numerator).jacobi(q)
            rhs = fmpz(64*scale-numerator).jacobi(q)
            assert lhs == rhs != 0


def run_cases(tests):
    labels = [p for p in range(7, 1322, 2) if fmpz(p).is_prime()]
    primes = [p for p in labels if mersenne(p).is_prime()]
    false_sign, survived = [], [[] for _ in tests]
    examples = []
    for p in labels:
        modulus = mersenne(p)
        root = fmpz(1) << ((p+1)//2)
        x, b = fmpz(4), fmpz(1)
        for _ in range(p-6):
            b = b*x % modulus
            x = (x*x-2) % modulus
        checkpoint = x
        for _ in range(4):
            b = b*x % modulus
            x = (x*x-2) % modulus
        prime = p in primes
        assert prime == (x == 0)
        penultimate = advance(checkpoint, 3, modulus)
        assert (penultimate in (root, modulus-root)) == prime
        epsilon = (-1)**((p-1)//2)
        if prime:
            assert b.jacobi(modulus) == epsilon
            assert (b*pow(fmpz(3), 1 << (p-2), modulus)-epsilon) % modulus == 0
        elif b.jacobi(modulus) == epsilon:
            false_sign.append(p)
        for j, choices in enumerate(screen(checkpoint, modulus, root, tests, check=True)):
            if prime:
                assert (1 if penultimate == root else -1) in choices
            elif choices:
                survived[j].append(p)
        if p >= 521:
            examples.append((checkpoint, modulus, root))
    print("All cases, primes, composite sign passes", len(labels), primes, len(false_sign))
    print("Composite counts by number of rotations", [len(s) for s in survived])
    print("Final composite survivors", survived[-1])
    return examples


def timing(examples, tests):
    def finish(case):
        x, modulus, _ = case
        return advance(x, 4, modulus) == 0

    def penultimate(case):
        x, modulus, root = case
        return advance(x, 3, modulus) in (root, modulus-root)

    def early(case):
        x, modulus, root = case
        for choices in screen(x, modulus, root, tests):
            if not choices:
                return False
        return penultimate(case)

    methods = (finish, penultimate, early)
    times = [[], [], []]
    expected = [finish(case) for case in examples]
    for order in permutations(range(len(methods))):
        for i in order:
            start = process_time_ns()
            answers = [methods[i](case) for case in examples]
            times[i].append((process_time_ns()-start)/1e6)
            assert answers == expected
    direct, three, filtered = map(median, times)
    print("Timed cases, four squares ms, three squares ms, screened ms",
          len(examples), direct, three, filtered)
    print("Screened / four squares, screened / three squares", filtered/direct, filtered/three)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    for power in range(3, 11):
        constraint_check(power)
    for p in (5, 7, 13, 17, 19):
        signs_at_prime(p)
    for m in (8, 16, 32, 64, 128):
        degree_check(m)
    false_pass()
    tests = [rotations(t) for t in range(2, 18)]
    examples = run_cases(tests)
    timing(examples, tests)
    print("CPU seconds", process_time()-start)
