"""One shared factorial for a divisor family and a lower bound on its exact evaluation."""

from fractions import Fraction
from math import exp, expm1, fsum, gcd, log, log2, prod
from random import Random
from statistics import median
from time import process_time

from flint import arb, ctx, fmpq, fmpz, nmod_poly

from principal_factorial_bases import COUNT, FACTORS, M, T, W
from principal_factorial_screen import primes

FIELD = 8_847_373
BITS = 128
SURVIVORS = 8_425_946


def code(label):
    assert 1 <= label <= COUNT
    return 1 + sum(pow(label, i, FIELD) << (24+26*(i-1)) for i in range(1, 5))


def decode(packed):
    count = packed % (1 << 24)
    if count > 4:
        return count, None
    power = [packed >> (24+26*i) & ((1 << 26)-1) for i in range(4)]
    coefficients = [1]
    for i in range(1, count+1):
        total = sum(coefficients[i-j]*power[j-1] for j in range(1, i+1))
        coefficients.append(-total*pow(i, -1, FIELD) % FIELD)
    labels = sorted(int(x) for x, _ in nmod_poly(coefficients[::-1], FIELD).roots())
    assert len(labels) == count and sum(code(x) for x in labels) == packed
    return count, labels


def coefficient(b, w, weights):
    """[x^w] V/(1-U) by coefficient recurrence over exact rationals."""
    parts = [(h, c, fmpq(1, b*h+1)) for h, c in weights.items()]
    values = [fmpq(0)]
    for k in range(1, w+1):
        total = fmpq(0)
        for h, c, value in parts:
            if k == h:
                total += c*value
            elif k > h:
                total += values[k-h]*value
        values.append(total)
    return values[w]


def diagonal(b, w, weights):
    return sum(fmpq(c, fmpz(b*h+1)**(w//h)) for h, c in weights.items())


def direct(b, weights):
    hits = []
    for h in weights:
        n = b*h+1
        assert n % 2 and n > 4
        if fmpz(n).is_prime():
            hits.append(h)
    return hits


def small():
    rng = Random(70936)
    trials = 0
    inputs = 0
    primes_seen = 0
    for m in (7, 9, 10):
        for w in (8, 15, 24, 36, 60, 72, 96):
            b = 1 << m
            divisors = [h for h in range(1, w+1) if w % h == 0]
            factor = fmpz.fac_ui(b*w)
            for mode in (0, 1, 2):
                weights = {h: 1 if mode == 0 else rng.randint(-3, 3)
                           for h in divisors if mode != 2 or rng.randrange(2)}
                hits = direct(b, weights)
                correction = sum((fmpq(weights[h], b*h+1) for h in hits), fmpq(0))
                assert abs(correction) < fmpq(1, 2)
                truth = sum(weights[h] for h in hits)
                for function in (coefficient, diagonal):
                    scaled = factor*function(b, w, weights)
                    lifted = scaled+correction
                    assert lifted.denominator == 1
                    assert (scaled+fmpq(1, 2)).floor() == lifted.numerator
                    assert lifted.numerator % b == truth % b
                inputs += len(weights)
                primes_seen += len(hits)
                trials += 1
    print("batches, inputs, primes", trials, inputs, primes_seen)
    for size in range(10):
        for _ in range(12):
            labels = sorted(rng.sample(range(1, COUNT+1), size))
            assert decode(sum(code(i) for i in labels) % (1 << BITS)) == (
                size, labels if size <= 4 else None)
    print("packed controls", 120)


def compare():
    for m, w in [(9, 60), (12, 60), (14, 60)]:
        b = 1 << m
        weights = {h: 1 for h in range(1, w+1) if w % h == 0}
        def evaluate():
            scaled = fmpz.fac_ui(b*w)*diagonal(b, w, weights)
            return (scaled+fmpq(1, 2)).floor() % b
        def count():
            return len(direct(b, weights))
        def timing(f, repeats):
            samples = []
            for _ in range(3):
                start = process_time()
                for _ in range(repeats):
                    f()
                samples.append((process_time()-start)*1e6/repeats)
            return round(median(samples), 3)
        assert evaluate() == count()
        print("m,w,labels,shared us,direct us", m, w, len(weights),
              timing(evaluate, 1), timing(count, 200))


def least_multiple():
    """Smallest integer with at least 2^23 divisors by ordered prime exponents."""
    factors = [q for q in range(2, 100) if fmpz(q).is_prime()][:23]
    best = prod(factors)
    def visit(index, limit, value, count):
        nonlocal best
        if count >= (1 << 23):
            best = min(value, best)
            return
        if index == len(factors):
            return
        for exponent in range(1, limit+1):
            value *= factors[index]
            if value >= best:
                break
            visit(index+1, exponent, value, count*(exponent+1))
    visit(0, best.bit_length(), 1, 1)
    return best


def height(odd):
    """Upper-bound reciprocal mass of multipliers above T using integer arithmetic."""
    def low(i, h):
        if i == len(FACTORS):
            return W//h
        total = 0
        p, exponent = FACTORS[i]
        for _ in range(exponent+1):
            if h > T:
                break
            total += low(i+1, h)
            h *= p
        return total

    divisor_sum = prod((p**(e+1)-1)//(p-1) for p, e in FACTORS)
    tail = Fraction(divisor_sum-low(0, 1), W)
    assert tail < Fraction(21, 1000)
    # The all-ones term retains its full denominator at nonexceptional primes.
    first = code(1)
    residue = (int(odd % first)*pow(2, M, first)+1) % first
    assert gcd(first, residue) == 1
    bound = W*(332192810-332192907*tail)
    print("tail, denominator bits lower bound", float(tail), int(bound))
    assert bound > 1 << 124


def target():
    assert least_multiple() == W
    assert prod(e+1 for _, e in FACTORS) == COUNT and fmpz(FIELD).is_prime()
    assert 4*FIELD < 1 << 26 and COUNT < 1 << 24
    odd = fmpz.primorial_ui(T)//2
    assert (odd*W).bit_length() < M
    assert odd.bit_length()+M == 332192811
    assert (odd*W).bit_length()+M == 332192907
    height(odd)
    ctx.prec = 192
    low = (M*arb(2).log()+arb(odd).log())/arb(10).log()
    high = low+arb(W).log()/arb(10).log()
    assert low > 100000000 and high+arb(2)**(-M) < 100000030
    print("log endpoints", low, high)
    small_set, trial = primes()
    boost = 2*exp(fsum(-log(1-1/int(p)) for group in (small_set, trial) for p in group))
    rate = boost/(100000030*log(10))
    print("local density multiplier, heuristic rate, mean, Poisson probability",
          boost, rate, rate*SURVIVORS, -expm1(-rate*SURVIVORS))
    print("log2 explicit lower factorial bits", log2(W)+332192810-1+log2(332192809))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    small()
    compare()
    target()
