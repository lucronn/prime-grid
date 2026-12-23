"""Bounded replay of the 128 reduced forms screening n = 1 + 76831 S²."""

from math import gcd, isqrt, sqrt
from time import process_time_ns

from flint import fmpz
from grid_heritage_classmask import A, D, minimum_product, powers_of_two

LIMIT = 1024
EXACT_LIMIT = isqrt(4*(D-1))


def reduced_basis(root):
    """Keep the map to 4 A Q = (2 A u + root v)² + D v² through reduction."""
    a, b = A, root
    x1, y1, x2, y2 = 2*A, 0, root, 1
    while True:
        step = (a-b)//(2*a)
        b += 2*a*step
        x2, y2 = x2 + step*x1, y2 + step*y1
        c, remainder = divmod(b*b + D, 4*a)
        assert remainder == 0
        if a <= c:
            if b < 0:
                b, x1, y1 = -b, -x1, -y1
            assert x1*x1 + D*y1*y1 == 4*A*a
            assert x1*x2 + D*y1*y2 == 2*A*b
            assert x2*x2 + D*y2*y2 == 4*A*c
            return (a, b, c), (x1, y1, x2, y2)
        a, b = c, -b
        x1, y1, x2, y2 = x2, y2, -x1, -y1


def prepare():
    powers = powers_of_two()
    entries = minimum_product(powers)
    terms = [b*(A//p)*pow(A//p, -1, p) for k, p, b in entries]
    bases = {}
    for mask in range(128):  # The unused high bit fixes the overall conjugation.
        root = sum(t if mask & (1 << i) else -t for i, t in enumerate(terms)) % A
        if root % 2 == 0:
            root += A
        form, basis = reduced_basis(root)
        bases[form] = basis
    assert len(bases) == 128
    assert bases.keys() == {q for q in powers if q[1] > 0 and q[0] > 1}
    return [(q, int(fmpz(4*q[0]).sqrtmod(D)), basis) for q, basis in sorted(bases.items())]


def solutions(n, forms):
    """One sign of t per pair ±(u,v), with t² + D v² = 4 a n."""
    for form, root, basis in forms:
        a, b, c = form
        limit = 4*a*n
        bound = isqrt(limit)
        start = (root + bound) % D - bound
        for t in range(start, bound+1, D):
            square = (limit-t*t)//D
            v = isqrt(square)
            if v*v != square:
                continue
            if (t-b*v) % (2*a) == 0:
                yield form, basis, (t-b*v)//(2*a), v
            if v and (t+b*v) % (2*a) == 0:
                yield form, basis, (t+b*v)//(2*a), -v


def lift(n, solution):
    form, (x1, y1, x2, y2), u, v = solution
    a, b, c = form
    assert a*u*u + b*u*v + c*v*v == n
    x, y = abs(x1*u+x2*v), abs(y1*u+y2*v)
    assert x % 2 == y % 2 == 0 and x*y > 0
    x, y = x//2, y//2
    assert x*x + D*y*y == A*n
    return x, y


def divisor_count(n):
    """Pair divisors d and n/d using (n/D)=1, with the square counted once."""
    bound = isqrt(n)
    total = 0
    for d in range(1, bound+1, 2):
        if n % d == 0:
            total += (1 if d*d == n else 2) * int(fmpz(d).jacobi(D))
    return total


def principal_count(n):
    count = 0
    for y in range(isqrt(n//D)+1):
        square = n-D*y*y
        x = isqrt(square)
        if x*x == square:
            count += 2 if x and y else 1
    return count


def check_missed_composite():
    p, q = 5_583_533, 1_290_816_997
    n = 1 + D*306_280**2
    assert n == p*q and gcd(A, n) == 1
    assert p > 1 << 22 and q > p and fmpz(p).is_prime() and fmpz(q).is_prime()
    assert p == 2297**2 + D*2**2 and q == 8429**2 + D*126**2
    assert 2297*8429 - D*2*126 == 1 and 2297*126 + 8429*2 == 306_280
    # Both ideals above each prime are principal. Their four products exhaust T(n).
    print("Composite with zero positive solutions", n, p, q)


def replay():
    started = process_time_ns()
    forms = prepare()
    print("Setup, ms", (process_time_ns()-started)/1e6)
    print("Iterations per S, v scan and t scan",
          sum(2*sqrt(q[0]) for q, _, _ in forms),
          sum(4*sqrt(q[0]/D) for q, _, _ in forms))
    inputs = [1 + D*s*s for s in range(2, LIMIT+1, 2) if s % 3]
    cases = [n for n in inputs if gcd(n, A) == 1]
    started = process_time_ns()
    matches = [list(solutions(n, forms)) for n in cases]
    full_ns = process_time_ns()-started
    started = process_time_ns()
    rejected = [next(solutions(n, forms), None) is not None for n in cases]
    early_ns = process_time_ns()-started
    repeats = 201
    started = process_time_ns()
    for _ in range(repeats):
        primes = [bool(fmpz(n).is_prime()) for n in cases]
    direct_ns = (process_time_ns()-started)/repeats
    print("Inputs, coprime, primes, rejected", len(inputs), len(cases), sum(primes), sum(rejected))
    split = sum(n <= 1 + D*EXACT_LIMIT**2 for n in cases)
    print("Through S =", EXACT_LIMIT, "coprime, primes, rejected",
          split, sum(primes[:split]), sum(rejected[:split]))
    print("Mean us per input, full, first hit, FLINT",
          *(t/len(cases)/1000 for t in (full_ns, early_ns, direct_ns)))
    first_example = None
    for n, hits, prime, reject in zip(cases, matches, primes, rejected, strict=True):
        total = divisor_count(n)
        principal = principal_count(n)
        assert total == principal + 2*len(hits)
        assert reject == bool(hits)
        assert not (reject and prime)
        if not reject and not prime:
            assert n >= (2*D-1)**2
            print("Composite with all ideals principal", n)
        physical = {lift(n, solution) for solution in hits}
        assert len(physical) == len(hits)
        if hits and first_example is None:
            form, basis, u, v = hits[0]
            first_example = n, len(hits), form, basis, u, v, lift(n, hits[0])
    print("Positive solutions, peak", sum(map(len, matches)), max(map(len, matches)))
    print("First example", first_example)
    check_missed_composite()


if __name__ == "__main__":
    replay()
