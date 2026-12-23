"""Shared random masks for an affine prime locator with fixed prediction errors."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod
from random import Random
from time import process_time

from flint import arb, ctx

from grid_circle_certified import FACTORS, N, verify
from grid_order_new_theta36_line import coefficients


def transcript_success(error, trials, targets):
    """Exact common-anchor lower bound, with a conditional union bound."""
    assert 0 <= error < Fraction(1, 4) and trials > 0 and trials % 2
    a, b = error.numerator, error.denominator
    threshold = trials//2+1
    good = 0
    for wrong in range(threshold):
        remaining = trials-wrong
        tail = sum(comb(remaining, j)*a**j*(b-2*a)**(remaining-j)
                   for j in range(threshold-wrong, remaining+1))
        conditional = max(0, (b-a)**remaining-targets*tail)
        good += comb(trials, wrong)*a**wrong*conditional
    return Fraction(good, b**trials)


def line_bounds():
    """Round the first two prime moments and the composite-mark allowance outward."""
    two = arb(2)
    a = arb(prod(FACTORS))/prod(p-1 for p in FACTORS)/(N*two.log())
    assert a*(1-two**-26) > arb("2.5393770e-8")
    assert a*(1+two**-58) < arb("2.5393771e-8")
    pair = (1+two**-18)*(arb("1.01064")+arb("2.003")*arb("1.234")/668)
    assert pair < arb("1.014345")
    harmonic = arb.pi()**2/6*prod(1-arb(1)/p**2 for p in FACTORS)-1
    false = a*(1+two**-492)*(1+two**-115)*N/(N-2000)*harmonic
    false += two**-1000+two**(166096406-221243920)
    assert false < arb("2.635e-10")

    width = 2**24
    lower = width*Fraction("2.5393770e-8")
    upper = width*Fraction("2.5393771e-8")
    second = upper**2*Fraction("1.014345")
    composite = width*Fraction("2.635e-10")
    good = lower-second-composite
    bad = second/6+composite
    assert 0 < good < good+bad < 1
    print("Singleton lower and other odd upper", float(good), float(bad))
    return good, bad


def campaign():
    good, bad = line_bounds()
    # Error, lines, compact repetitions, unrestricted repetitions, lower bounds.
    plans = (("0.01", 6, 1, 5, "0.53715", "0.50637"),
             ("0.05", 7, 3, 11, "0.52313", "0.50416"),
             ("0.10", 6, 9, 23, "0.51979", "0.50109"),
             ("0.15", 8, 21, 59, "0.50652", "0.50034"),
             ("0.20", 8, 93, 253, "0.50244", "0.50002"))
    for rate, lines, trials, dense_trials, floor, dense_floor in plans:
        error = Fraction(rate)
        compact = sum(good*(1-good-bad)**i*transcript_success(error, trials, 25+i)
                      for i in range(lines))-Fraction(1, 2**52)
        dense = Fraction("0.50717")*transcript_success(error, dense_trials, 23)
        assert compact > Fraction(floor) and dense > Fraction(dense_floor)
        print("Error, lines, compact calls and lower, dense calls and lower",
              rate, lines, (25+lines)*trials, round(float(compact), 9),
              24*dense_trials, round(float(dense), 9))
    # Markov over draws allows the difficult populations to have more errors.
    ideal = good*(1-(1-good-bad)**8)/(good+bad)
    average = (ideal-Fraction(1, 4))*transcript_success(Fraction(1, 5), 175, 32)
    average -= Fraction(1, 2**52)
    assert average > Fraction("0.50147")
    print("Averaged 5% error, compact calls and lower", 33*175, round(float(average), 9))


def selector(form, bits, stride):
    """Bit j of the integer is the coefficient at degree j over the binary field."""
    full = 1
    mask = form & 1
    for j in range(bits):
        shift = stride << j
        mask ^= mask << shift
        if form & (2 << j):
            mask ^= full
        full ^= full << shift
    return mask


def reduced_population():
    """Check compact products against the direct XOR, including repeated labels."""
    binary, marked = coefficients(1 << 14)
    lines = [[63+127*(start+i*stride) for i in range(8)]
             for start, stride in ((88, 1), (89, 2))]
    endpoint = max(line[-1] for line in lines)
    reversed_bits = sum(int(binary[endpoint-j]) << j for j in range(endpoint+1))
    assert [[i for i, k in enumerate(line) if marked[k]] for line in lines] == [[0, 5], [2]]
    table = []
    for mask in range(256):
        direct = polynomial = 0
        for j, line in enumerate(lines):
            form = (mask >> (4*j)) & 15
            polynomial ^= selector(form, 3, line[1]-line[0]) << (endpoint-line[-1])
            for i, k in enumerate(line):
                if (form & (2*i+1)).bit_count() % 2:
                    direct ^= marked[k]
        answer = (polynomial & reversed_bits).bit_count() % 2
        assert answer == direct
        table.append(answer)
    return lines, table


def locate(table, anchors):
    """Use the same anchors for the parity tests and the chosen line's index."""
    def bit(target):
        votes = sum(table[x] ^ table[x ^ target] for x in anchors)
        return int(2*votes > len(anchors))

    for j in range(2):
        if bit(1 << (4*j)):
            index = sum(bit(1 << (4*j+1+i)) << i for i in range(3))
            return j, index
    return None


def noise_checks():
    lines, table = reduced_population()
    assert locate(table, [0]) == (1, 2)
    rng = Random(91304)
    for index in rng.sample(range(256), 25):
        table[index] ^= 1
    correct = 0
    for _ in range(2048):
        answer = locate(table, [rng.randrange(256) for _ in range(5)])
        correct += answer == (1, 2)
    prime = 24*lines[1][2]+13
    assert correct > 1024 and prime == 284989 and verify(prime, (127,), 2)
    print("Compact masks, corruptions, correct locations of 2048, certified label",
          len(table), 25, correct, prime)

    # Exhaust every fixed three-error table on four input bits and every ordered
    # triple of anchors. The vote mask records which coordinate reads are wrong.
    worst = 0
    cases = 0
    for errors in combinations(range(16), 3):
        votes = [sum(((x in errors) != ((x ^ (1 << j)) in errors)) << j
                     for j in range(4)) for x in range(16)]
        failures = sum(bool((x & y) | (x & z) | (y & z))
                       for x, y, z in product(votes, repeat=3))
        worst = max(worst, failures)
        cases += 1
    lower = transcript_success(Fraction(3, 16), 3, 4)
    assert cases == 560 and Fraction(worst, 16**3) <= 1-lower
    print("Adversarial tables, triples per table, worst failures, allowed",
          cases, 16**3, worst, (1-lower)*16**3)

    # At the ambiguity threshold, the same predictor fits three singletons.
    for i in range(3):
        agreements = sum((x.bit_count() >= 2) == ((x >> i) & 1) for x in range(8))
        assert agreements == 6


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    campaign()
    noise_checks()
    print("CPU seconds", round(process_time()-start, 3))
