"""Compressed rational Euler gates on independent affine prime candidates."""
from fractions import Fraction
from math import factorial, gcd, lcm, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_order_new_theta36_chaincost import (
    BITS_PER_YEAR, HEIGHT, INDEPENDENT, MIN_W, N, Y, smooth_tail,
)
from grid_strip_holdout import small_primes


CAP = 221_000_000
MEAN = 147_470_000
DROP = 1_700_000
J = 72_884_000
SMALL = 65_536
PART = 2_000_000


def bounds():
    two = arb(2)
    log2 = two.log()
    assert MIN_W == 221_243_946 and HEIGHT == N+44
    assert 2**23 > INDEPENDENT and 2**6 > 35
    # Bonferroni at order 80 within the progression p | n.
    assert arb("33.54").log() < 4
    sieve_error = 35 * (arb(4)**81 / factorial(81) + 81*two**(28*80+CAP-MIN_W))
    assert (1+sieve_error)/(1-two**-100) < 1+two**-80
    # Primes with multiplicity above one in log n.
    repeats = 35 * (2*(arb(Y).log()+1)/(Y*log2) +
                    HEIGHT * two**(HEIGHT//2+1-MIN_W))
    assert repeats < 1
    slope = 1+arb("0.05")/arb(Y).log()**2
    assert slope*(1+two**-80) < arb("1.00016")
    assert slope*(1+two**-80)/log2 + repeats < 4
    mean = CAP - (arb("1.00016")*CAP**2/2 + 4*CAP)/N
    assert mean > MEAN
    # The largest clipped logarithm is at most twice the order log plus 1026.
    order_tail = 35*INDEPENDENT*CAP*two**-1023
    assert order_tail < two**-950 and (MEAN-DROP-1026)//2 >= J
    small_tail = 35*INDEPENDENT*smooth_tail(SMALL, PART, "4")
    assert small_tail < two**-106
    union = two**257 * two**-483 / (1-two**-483)
    assert union < two**-225
    print("Lower mean, repeated log upper, small-part risk", mean.str(14),
          repeats.str(9), small_tail.str(9))
    upper = arb("33.53087395218")*(1+two**-58)/(N*log2)
    # Original explicit operand model, with average order in the fixed prefix.
    explicit = (N-20_000-(1 << 20)-1)*(J-70)*log2/(2*(two*4_785_000*HEIGHT).log())
    old_limit = int((BITS_PER_YEAR/explicit).floor().unique_fmpz())
    rare = (-2*(old_limit+1)*(arb(DROP)/CAP)**2).exp() + two**-72 + order_tail + two**-41
    assert rare < two**-40
    print("Explicit operand bits, capacity, chance upper", explicit.str(13), old_limit,
          (1-(1-upper)**old_limit+rare).str(12))
    for a in (60, 96, 128, 256, 512, 896):
        # One more alphabet character than the number of available large primes.
        choices = (a+5)*((HEIGHT+SMALL-1)//SMALL)
        entropy = MIN_W-PART-choices-512
        per_label = Fraction(entropy*(J-a-2), a+4)
        limit = BITS_PER_YEAR//per_label
        concentration = (-2*(limit+1)*(arb(DROP)/CAP)**2).exp()
        loss = concentration + small_tail + order_tail + union + two**-41
        chance = 1-(1-upper)**limit + loss
        assert 0 < limit < INDEPENDENT and loss < two**-40 and chance < arb("0.5")
        print("A, description floor, bits per position, capacity, chance upper",
              a, entropy, int(per_label), limit, chance.str(12))


def newton(nodes, values):
    """Newton coefficients over the rationals with the given interpolation nodes."""
    terms = list(map(Fraction, values))
    for order in range(1, len(nodes)):
        for i in range(len(nodes)-1, order-1, -1):
            terms[i] = (terms[i]-terms[i-1])/(nodes[i]-nodes[i-order])
    return terms


def evaluate(nodes, terms, x):
    result = terms[-1]
    for i in range(len(terms)-2, -1, -1):
        result = result*(x-nodes[i])+terms[i]
    return result


def sample(q, rng):
    start = (2**16+q-1)//q
    wheel = prod(small_primes(37))
    labels = [h for h in range(start, 2*start) if gcd(1+q*h, wheel) == 1]
    for _ in range(1000):
        nodes = rng.sample(labels, 8)
        ns = [1+q*h for h in nodes]
        if all(gcd(a-b, prod(ns)) == 1 for a in nodes for b in nodes if a > b):
            return nodes, ns
    raise AssertionError("No admissible toy batch")


def replay():
    rng = Random(4591)
    totals = [0, 0, 0]
    primes = passes = shared = standalone = batches = 0
    for q in (53, 59, 61, 67):
        for _ in range(4):
            nodes, ns = sample(q, rng)
            assert max(ns) < q**3
            modulus = prod(ns)
            answers = [1]*len(ns)
            states = [2]*len(ns)
            rational = Fraction(2)
            crt = 2
            previous = [2*len(ns), 2, 2]
            batches += 1
            for bit in range(16):
                if bit:
                    states = [x*x % n for n, x in zip(ns, states)]
                    crt = crt*crt % modulus
                    coefficients = newton(nodes, states)
                    rational = evaluate(nodes, coefficients, Fraction(-1, q))
                    denom = lcm(*(x.denominator for x in coefficients))
                    widths = [sum(x.bit_length() for x in states), crt.bit_length(),
                              denom.bit_length()+sum(abs(int(x*denom)).bit_length()
                                                     for x in coefficients)]
                    for i, width in enumerate(widths):
                        totals[i] += previous[i]+width
                    previous = widths
                    shared += 1
                    standalone += len(ns)
                for i, n in enumerate(ns):
                    projected = rational.numerator * pow(rational.denominator, -1, n) % n
                    assert projected == crt % n == states[i] == pow(2, 1 << bit, n)
                    if ((n-1)//2 >> bit) & 1:
                        answers[i] = answers[i]*projected % n
            for n, answer in zip(ns, answers):
                assert (n-1)//2 < 2**16 and answer == pow(2, (n-1)//2, n)
                passed = answer == pow(-1, (n*n-1)//8, n)
                prime = bool(fmpz(n).is_prime())
                assert not prime or passed
                passes += passed
                primes += prime
    print("Batches, positions, Euler passes, primes", batches, 8*batches, passes, primes)
    print("Squares individual and shared, operand bits individual / CRT / Newton",
          standalone, shared, totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    bounds()
    replay()
    print("CPU seconds", round(process_time()-start, 3))
