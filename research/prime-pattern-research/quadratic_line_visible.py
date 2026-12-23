"""Residue collisions on the sparse quartic. No full-size powers."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, exp, factorial, gcd, log, prod
from time import process_time

from flint import arb, ctx, fmpz

from quadratic_line_masks import lines
from quadratic_line_rank import CLASSES, MASS
from quadratic_line_start import K_BITS, data
from quadratic_line_supply import errors
from quadratic_line_window import GCD_CLASSES, GCD_MASS, RAW
from structure import primes_through

Y = 2**36
ORDERS = (11, 10, 9, 6)
OCTAVE = Q("0.037727")
EXTRA_CLASSES = 4*(455_472+455_836)
BT_MASS = Q("0.751")


def partial(hits, degree):
    return sum((-1)**j*comb(hits, j) for j in range(degree+1))


def polynomial(small, large):
    return sum((-1)**j*comb(large, j)*partial(small, r) for j, r in enumerate(ORDERS))


def elementary(weights, j):
    return sum(prod(group) for group in combinations(weights, j))


def controls():
    wrong = 0
    for s, t in product(range(33), repeat=2):
        lower = polynomial(s, t)
        assert lower <= int(s+t == 0)
        wrong += lower+comb(t, 3)*partial(s, 6) > int(s+t == 0)
    assert wrong > 0
    groups = ((3, 1), (5, 2), (7, 1), (11, 2), (13, 1))
    period = prod(p for p, _ in groups)
    coeff = [Q(n, p) for p, n in groups[1:]]
    # The one small prime has a single forbidden residue.
    expected = Q(2, 3)*sum((-1)**j*elementary(coeff, j) for j in range(4))
    count = sum(n for _, n in groups[1:])
    cost = sum(comb(count, j)*errors(1, r) for j, r in enumerate(ORDERS))
    values = [polynomial(int(i % 3 == 0), sum(i % p < n for p, n in groups[1:]))
              for i in range(period)]
    assert sum(values) == period*expected
    for start, length in product((0, 53, 137), (17, 271, 1024, period-143)):
        assert abs(sum(values[start:start+length])-length*expected) <= cost
    print("Polynomial pairs, failures without cubic, period, complete sum, endpoint tests",
          33**2, wrong, period, sum(values), 12)


def tiny():
    counts = Counter()
    conflicts = Counter()
    example = None
    for (bits, sign), (_, rows) in zip(product((12, 14, 16, 18), (-1, 1)), lines()):
        cells = defaultdict(lambda: [[], []])
        for i, (n, keep, prime) in enumerate(rows):
            if not keep:
                continue
            counts["screened"] += 1
            factors = [(int(p), e) for p, e in fmpz(n).factor()]
            units = [1]
            for p, e in factors:
                units += [u*p**e for u in units]
            assert prod(p**e for p, e in factors) == n
            assert all(gcd(u, n//u) == 1 for u in units)
            parity = sum(u*u < n for u in units) % 2
            assert parity == int(len(factors) == 1)
            counts["proper prime power"] += parity != prime
            counts["prime"] += prime
            if min(p for p, _ in factors) <= 127:
                continue
            assert [u for u in units if u <= 127] == [1]
            counts["rough composite"] += not prime
            for modulus in (1, 4, 16):
                cells[modulus, i % modulus][prime].append((i, n))
        for (modulus, residue), (composites, primes) in cells.items():
            conflicts[modulus] += len(composites)*len(primes)
            if composites and primes:
                assert all(i % modulus == residue and n % modulus == primes[0][1] % modulus
                           for i, n in composites+primes)
                if modulus == 16 and example is None:
                    example = bits, sign, primes[0], composites[0]
    assert example and counts["proper prime power"] == 0
    print("Toy line", dict(counts), "pairs", dict(conflicts))
    print("First period-16 collision and composite factors", example, fmpz(example[3][1]).factor())


def hidden_prime():
    for h in range(17, 1000, 2):
        q = h*2**32+1
        a = next((b for b in range(2, 18) if pow(b, (q-1)//2, q) == q-1), None)
        if a is None:
            continue
        assert Y < q < 2**42 and 2**64 > q
        k = pow(2, K_BITS, q)
        first, second, radius = data(k)
        if first*second % q == 0:
            continue
        zeta = pow(a, (q-1)//16, q)
        assert pow(zeta, 8, q) == q-1
        roots = set()
        for i in (1, 3, 5, 7):
            theta = (pow(zeta, i, q)+pow(zeta, -i, q)) % q
            c = (-k*theta-pow(theta, -1, q)) % q
            d = radius-c*c
            assert (first*first-2*d*d) % q == 0 and c*d % q != 0
            roots.add(c)
        assert len(roots) == 4 and RAW//(Y*q) >= 2**174
        print("Forced q, h, witness, simple roots in c", q, h, a, sorted(roots))
        return q
    raise AssertionError("No hidden prime found")


def direct(classes, mass, density, rest, extra_classes):
    # The product P for the remaining wheel after deleting divisors of R
    # is at least density. Its coefficient after the loss is 1-rest > 0.
    assert rest < 1
    cost = errors(classes, 9)+extra_classes*errors(classes, 8)
    lower = (1-rest)*density-mass**10/factorial(10)-rest*mass**9/factorial(9)
    return lower-Q(cost, RAW//Y)


def prefix():
    total = count = 0
    numer = denom = 1
    for p in primes_through(2**16)[1:]:
        k = pow(2, K_BITS, p)
        a, d, _ = data(k)
        assert a % p
        n = 4*int(p % 16 in (1, 15))
        if d % p == 0:
            assert p in (7, 7207)
            n = 1
        if n:
            count += n
            total += 2**64*n//p
            numer *= p-n
            denom *= p
    assert count == 6526
    return Q(numer, denom), Q(total, 2**64), Q(total+count, 2**64), count


def certificate(q):
    # The two logarithms are evaluated as outward-rounded real balls.
    ln2 = arb(2).log()
    tail = 2/(32*ln2)+2*(arb(32)/23).log()
    assert tail < arb(BT_MASS.numerator)/BT_MASS.denominator
    # Four roots at each of two classes. This even charges all primes below Y.
    assert 2*Y/(32*ln2)+GCD_CLASSES < 2**33
    extra = GCD_MASS+BT_MASS
    old = direct(CLASSES, MASS, Q("0.12651"), extra+OCTAVE, 2**33)
    complete = direct(CLASSES+EXTRA_CLASSES, MASS+OCTAVE,
                      Q("0.12651")/Q("1.038448"), extra, 2**33)
    assert complete > Q("0.02125") and old > Q("0.01761")
    product_floor, lo, hi, classes = prefix()
    x = MASS+OCTAVE+extra-lo
    eta = Q(4, 2**16)
    cubic = 1-x+(x*x-eta*x)/2-x**3/6
    assert cubic > 0
    correction = sum(x**j/factorial(j)*hi**(r+1)/factorial(r+1)
                     for j, r in enumerate(ORDERS))
    terms = sum(comb(2**33, j)*errors(classes, r) for j, r in enumerate(ORDERS))
    main = product_floor*cubic-correction
    ordinary = main-Q(terms, RAW//Y)
    lower = main-Q(terms, 2**174)
    assert ordinary > Q("0.0314") and lower > Q("0.03085")
    assert 4*lower*(RAW//(Y*q)) > 2**174
    print("BT mass, first two lower bounds", float(tail), float(old), float(complete))
    print("Prefix, prefix mass, large mass cap, cubic, truncation, term bits",
          *map(float, (product_floor, hi, x, cubic, correction)), terms.bit_length())
    print("Ordinary and forced lower bounds, forced composites per class above",
          float(ordinary), float(lower), int(4*lower*(RAW//(Y*q))))


def sensitivity():
    nbits = 4*K_BITS+2
    for alpha in (252/nbits, 1/(1+exp(1)), 1/3, .49):
        ratio = log((1-alpha)/alpha)
        print("Power, semiprimes per prime, optimistic posterior", alpha, ratio, 1/(1+ratio))
    low = (1-16/(2**27-1))/(1.58419786e-7*nbits*log(2))
    high = 1/(1.44763233e-7*(nbits-1)*log(2))
    count = 2**26*.12185903
    print("Norm bits at threshold, divisor constants, expected one-bit incidences at cap,",
          "log-width at first-moment budget", (nbits-1)/(1+exp(1)), low, high,
          count*high*log(2), .03128616/(count*high))


if __name__ == "__main__":
    ctx.prec = 112
    ctx.threads = 1
    start = process_time()
    controls()
    tiny()
    certificate(hidden_prime())
    sensitivity()
    print("CPU excluding imports", process_time()-start)
