"""Sophie Germain Jacobi screens at two and three remaining Euler squares."""

from collections import Counter
from itertools import combinations
from math import gcd, prod
from signal import ITIMER_PROF, setitimer
from time import process_time

from flint import fmpz, fmpz_poly

from character import jacobi
from prime_norm_window_wheel_quarterroot import primes_to


def forms(x, square, b, left):
    delta = 2*b*x
    constant = 2*b*b
    center = square+constant
    reverse = constant*square+1
    out = [center-delta, center+delta, reverse-delta, reverse+delta]
    if left == 3:
        out.extend([square-constant, square+constant, 1-constant*square, 1+constant*square])
    return out


def scalar(b, left):
    return -4*b**4 if left == 2 else 16*b**8


def exact():
    counts = Counter()
    for x in range(-19, 20):
        for b in range(1, 9):
            for left in (2, 3):
                q = scalar(b, left)
                z = x**(1 << left)
                values = forms(x, x*x, b, left)
                assert prod(values) == (z-q)*(1-q*z)
                assert prod(values) == (1+q*q)*z-q*(z*z+1)
                counts["identities"] += 1
                counts["wrong scalar"] += prod(values) != (1-q*q)*z-q*(z*z+1)
    print("integer products", dict(counts))


def population(start, end, cutoff):
    primes = primes_to(cutoff)
    wheel = prod(primes)
    independent = fmpz.primorial_ui(cutoff)
    rows = []
    counts = Counter()
    for r in range(start, end):
        for u in range(3, 226, 6):
            counts["raw"] += 1
            n = (1 << (2*r))+(u << r)+1
            if u == 123 and r % 5 == 0:
                t = 1 << (r//5)
                assert n % (t*t+3*t+1) == 0
                continue
            counts["eligible"] += 1
            live = gcd(n, wheel) == 1
            assert live == (independent.gcd(n) == 1)
            if not live:
                continue
            prime = pow(3, (n-1)//2, n) == n-1
            assert prime == (pow(fmpz(6), (n-1)//2, fmpz(n)) == n-1)
            counts["survivors"] += 1
            counts["primes"] += prime
            rows.append((r, u, n, prime))
    print("population", start, end, cutoff, dict(counts))
    return rows


def screen(r, u, n, left, stats):
    x = pow(3, (n-1) >> (left+2), n)
    square = x*x % n
    baseline = int(pow(fmpz(3), (n-1)//4, fmpz(n)))
    for b in range(1, 9):
        values = forms(x, square, b, left)
        q = scalar(b, left)
        small = 1+q*q
        l = pow(2, r, small)
        expected = jacobi(l*l+u*l+1, small)
        expected_check = int(fmpz(small).jacobi(n))
        assert expected == expected_check
        signs = [int(fmpz(v).jacobi(n)) for v in values]
        product = prod(signs)
        direct = (baseline-q)*(1-q*baseline) % n
        assert prod(values) % n == direct
        assert product == jacobi(direct, n)
        stats["groups"] += 1
        stats["large symbols"] += len(values)
        if not product or not expected:
            stats["zero groups"] += 1
            if any(1 < gcd(n, v) < n for v in values+[small]):
                stats["gcd"] += 1
                return b
        elif expected != product:
            stats["disagreements"] += 1
            return b
    return 0


def run_panel(rows):
    primary = sum(2*r-1 for r, u, n, prime in rows)
    replay = sum(2*r-1 for r, u, n, prime in rows if prime)
    print("matched primary, replay", primary, replay)
    for left in (2, 3):
        stats = Counter()
        hits = [0]*9
        survivors = []
        before = process_time()
        for r, u, n, prime in rows:
            rejected = screen(r, u, n, left, stats)
            assert not (prime and rejected)
            hits[rejected] += 1
            if not (prime or rejected):
                survivors.append((r, u))
        cost = process_time()-before
        saved = left*sum(hits[1:])
        baseline = primary+replay
        budget = saved*6689.9224/stats["large symbols"]
        print("remaining", left, "counts", dict(stats), "kept, first rejections", hits)
        print("unresolved by signs", survivors[:10], "control CPU", cost)
        print("squares saved, percent, ratio, max us", saved, 100*saved/baseline,
              baseline/(baseline-saved), budget)
        for price in (40, 278, 2124, 15816):
            total = baseline-saved+price*stats["large symbols"]/6689.9224
            print("symbol us, signed % savings, speed", price, 100*(1-total/baseline),
                  baseline/total)


def cyclotomic():
    stats = Counter()
    for p in (3, 5, 15, 21, 105):
        divisors = [d for d in range(1, 2*p+1) if 2*p % d == 0]
        factors = [fmpz_poly.cyclotomic(d) for d in divisors]
        top = max(f.degree() for f in factors)
        assert top == fmpz_poly.cyclotomic(p).degree()
        assert prod(factors) == fmpz_poly([-1]+[0]*(2*p-1)+[1])
        for s in range(4, 13):
            h = 1 << (s-1)
            k, delta = divmod(h, p)
            if not k:
                continue
            c = k*p
            assert c & -c == delta & -delta
            assert max(k*top, 2*delta) < 2*h
            for x in (-2, 3):
                z = fmpz(x)**k
                first = -prod(f(z) for f in factors)
                assert first == 1-fmpz(x)**(2*c)
                modulus = fmpz(x)**(2*h)+1
                rhs = 1+fmpz(x)**(2*delta)
                assert (first*rhs*(rhs-1)-rhs**2) % modulus == 0
                stats["products"] += 1
    odd = primes_to(997)[1:]
    for length in range(2, 7):
        for primes in combinations(odd[:11], length):
            p = prod(primes)
            phi = prod(q-1 for q in primes)
            dimensions = set()
            for j, divisor in enumerate((1, *[q-1 for q in primes])):
                degree = phi//divisor
                dimensions.update((degree, degree-1))
                assert len(dimensions) == 2*(j+1)
            ordered = sorted(dimensions, reverse=True)
            floor = max(degree << i for i, degree in enumerate(ordered))
            assert floor >= p
            stats["dimensions"] += 1
    print("factor checks", dict(stats))
    for limit in (3, 5, 11, 23, 43, 89, 199, 547, 997):
        primes = [p for p in odd if p <= limit]
        p = prod(primes)
        phi = prod(prime-1 for prime in primes)
        delta = pow(2, 83_047_169, p)
        assert delta != 0 and 2*p*p < 1 << 4096
        print("odd primes through, factors, degree fraction ceiling", limit, 2**(len(primes)+1), phi/(2*p))


if __name__ == "__main__":
    exact()
    cyclotomic()
    data = [population(20, 64, 1024), population(448, 480, 2**17)]
    for rows in data:
        run_panel(rows)
    # Limit the extra primality implementation independently of the two proofs.
    setitimer(ITIMER_PROF, 2)
    for rows in data:
        for r, u, n, label in rows:
            assert bool(fmpz(n).is_prime()) == label
        print("FLINT primality checks", len(rows))
    setitimer(ITIMER_PROF, 0)
