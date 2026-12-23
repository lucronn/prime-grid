"""Two ordinary Bernoulli windows count a family of Proth candidates."""

from itertools import combinations
from math import prod
from random import Random

from flint import arb, ctx, fmpq, fmpz, fmpz_poly

from proth_wilson_signal import bernoulli, valuation

M = 332_192_808
PRIMES = tuple(p for p in range(7, 278, 6) if fmpz(p).is_prime())
WEIGHTS = {1: 31671, 5: -17204, 11: 9384, 17: -3795, 23: 680}
D = sum(WEIGHTS.values())


def divisors(factors):
    for k in range(len(factors)+1):
        for subset in combinations(factors, k):
            yield prod(subset)


def count(m, w, bits, window):
    """Only one fixed-position bit block per term enters a count."""
    upper = window(w, m, bits+2)
    lower = window(w, m-1, bits+2)
    return ((upper-lower+2) // 4) % (1 << bits)


def isolate(m, factors, window):
    w = prod(factors)
    bits = len(factors)+1
    population = count(m, w, bits, window)
    if not population:
        return 0, None
    for p in factors:
        if count(m, w//p, bits, window):
            w //= p
    return population, w


def exact_batches():
    """Compute ordinary real bits of exact Bernoulli numbers before checking primes."""
    trials = windows = 0
    seen = set()
    for m, limit in ((6, 250), (8, 135), (10, 32), (12, 8)):
        for factors in [(), *[(p,) for p in PRIMES[:6]], *combinations(PRIMES[:4], 2)]:
            w = prod(factors)
            if w > limit:
                continue
            calls = []

            def read(odd, level, width):
                index = odd << level
                calls.append((index, width))
                return int((4*bernoulli(index)).floor()) % (1 << width)

            population, selected = isolate(m, factors, read)
            assert len(calls) <= 2*(len(factors)+1)
            truth = [h for h in divisors(factors) if fmpz(1+(h << m)).is_prime()]
            assert len(truth) == population and (selected in truth if truth else selected is None)
            if selected and selected < (1 << m):
                assert pow(3, selected << (m-1), 1+(selected << m)) == selected << m
            trials += 1
            windows += len(calls)
            seen.add(population)
    assert seen == {0, 1, 2, 3}
    print("exact batches, ordinary windows, counts", trials, windows, sorted(seen))


def exact_extrapolation():
    for m, w in ((6, 1), (6, 7), (6, 13), (8, 1)):
        bits = 5*m-6
        coefficients = expansion_coefficients(bits+1)
        for r in WEIGHTS:
            hi = (r*w) << m
            value = bernoulli(hi)-bernoulli(hi//2)
            reduced = int(value.numerator)*pow(int(value.denominator), -1, 1 << bits)
            local = (local_part(hi, bits+1, coefficients) -
                     local_part(hi//2, bits+1, coefficients))
            assert (local-2*reduced) % (1 << (bits+1)) == 0
        total = sum(weight * (bernoulli((r*w) << m)-bernoulli((r*w) << (m-1)))
                    for r, weight in WEIGHTS.items())
        assert valuation(total) >= 5*m-6
        tail = sum(fmpq(1, 1+(h << m)) for h in range(1, w+1)
                   if w % h == 0 and fmpz(1+(h << m)).is_prime())
        assert (total+D*tail).denominator == 1
    print("exact ten-term cancellations", 4)


def full_tree_controls():
    """Plant hit masks and exercise both possible carries at the real tree depth."""
    rng = Random(14878)
    tests = 0
    for size in (0, 1, 2, 3, 4, 5, 16, 128):
        for _ in range(12):
            labels = rng.sample(range(1, 1 << len(PRIMES)), size)
            hits = [prod(p for i, p in enumerate(PRIMES) if label >> i & 1)
                    for label in labels]
            words = {}

            def supplied(w, level, width):
                assert width == 30
                assert level in (M-1, M)
                if w not in words:
                    n = sum(w % h == 0 for h in hits)
                    lower = rng.randrange(1 << width)
                    carry = rng.randrange(2) if n else 0
                    words[w] = (lower, (lower+4*n-carry) % (1 << width))
                return words[w][level-M+1]

            total, selected = isolate(M, PRIMES, supplied)
            assert total == size and (selected in hits if hits else selected is None)
            assert len(words) == (28 if size else 1)
            tests += 1
    print("full-depth synthetic controls", tests)


def expansion_coefficients(bits):
    """Nonconstant coefficients of the falling factorial expansion modulo 2^bits."""
    modulus = 1 << bits
    odd_factorial = 1
    coefficients = {}
    for j in range(1, bits+2):
        odd_factorial = odd_factorial*(j//(j & -j)) % modulus
        if j > 1 and j % 2:
            continue
        twice = 2*bernoulli(j)
        denominator = int(twice.denominator)*odd_factorial
        term = (int(twice.numerator) << (j.bit_count()-1)) * pow(denominator, -1, modulus)
        coefficients[j] = term % modulus
    return coefficients


def local_part(index, bits, coefficients):
    """Evaluate twice the nonconstant part of a Bernoulli number 2-adically."""
    modulus = 1 << bits
    falling = 1
    result = 0
    for j in range(1, bits+2):
        falling = falling*(index-j+1) % modulus
        if j in coefficients:
            result = (result + coefficients[j]*falling) % modulus
    return result


def reconstruct(moment):
    coeffs = [1]
    for j in range(1, moment[0]+1):
        total = sum(coeffs[j-i]*moment[i] for i in range(1, j+1))
        assert total % j == 0
        coeffs.append(-total//j)
    return sorted(int(root) for root, exponent in fmpz_poly(coeffs[::-1]).roots())


def moment_controls():
    """Supply the real tails from independent labels, then test all five short sections."""
    factors = PRIMES[:6]
    w = prod(factors)
    label_bits = w.bit_length()
    sizes = set()
    for m in (138, 140, 142, 152, 190):
        hits = [h for h in divisors(factors) if pow(3, h << (m-1), 1+(h << m)) == h << m]
        assert hits == [h for h in divisors(factors) if fmpz(1+(h << m)).is_prime()]
        sizes.add(len(hits))
        bits = 5*m-6
        modulus = 1 << bits
        coefficients = expansion_coefficients(bits+1)
        tail = sum((fmpq(1, 1+(h << m)) for h in hits), fmpq(0))
        residual = int(tail.numerator)*pow(int(tail.denominator), -1, modulus) % modulus
        blocks = {}
        for r in WEIGHTS:
            difference = (local_part(r*w << m, bits+1, coefficients) -
                          local_part(r*w << (m-1), bits+1, coefficients))
            assert difference % 2 == 0
            # C(rw) + tail is integral. The prime labels supply this real correction.
            integer = (difference//2 + residual) % modulus
            blocks[r] = integer - tail
        moment = []
        for j in range(5):
            width = len(factors) + 15 + j*label_bits
            scale = 1 << width
            assert j*m+width < bits
            value = 0
            for r, weight in WEIGHTS.items():
                word = int((blocks[r]*(1 << 18)/(1 << (m*j))).floor()) % (scale << 18)
                value += weight*word
            rounded = (-1)**j * ((value+(1 << 17)) >> 18) % scale
            assert rounded % D == 0
            moment.append(rounded//D)
        assert moment == [sum(h**j for h in hits) for j in range(5)]
        assert reconstruct(moment) == sorted(hits)
    assert sizes == set(range(5))
    print("moment controls with supplied tails", sorted(sizes))


def target():
    w = prod(PRIMES)
    assert len(PRIMES) == 27 and w.bit_length() == 178 and M % 6 == 0
    assert D == 20736 and sum(map(abs, WEIGHTS.values())) == 62734
    for j in range(1, 5):
        assert sum(c*r**j for r, c in WEIGHTS.items()) == 0
    assert all(r == 1 or (fmpz(r).is_prime() and r % 3 == 2) for r in WEIGHTS)
    for h, digits in ((1, 100_000_000), (7, 100_000_001), (w, 100_000_053)):
        estimate = (M*arb(2).log()+arb(h).log())/arb(10).log()
        assert estimate > digits-1 and estimate+arb(2)**(-M) < digits
    assert (pow(2, M, 97)+1) % 97 == 0
    assert 42+178*4+2 < M and M+w.bit_length() == 332_192_986
    print("27-prime product", w)
    print("max. windows, bits, optional moment widths", 2*(len(PRIMES)+1), 30,
          [42+j*178+18 for j in range(5)])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    ctx.prec = 140
    target()
    exact_batches()
    exact_extrapolation()
    full_tree_controls()
    moment_controls()
