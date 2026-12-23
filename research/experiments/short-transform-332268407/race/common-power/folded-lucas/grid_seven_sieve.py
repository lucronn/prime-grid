"""Uniform bounds on every translation of the seven-grid small-factor screen."""
from math import isqrt, prod
from time import process_time

from flint import fmpq, fmpz

from grid_seven_search import progression

CUTOFFS = (8191, 16383, 32767, 65535)
SQUARE_LIMIT = 47
WEIGHT_LIMIT = 50000
PRIMES = [p for p in range(5, CUTOFFS[-1] + 1, 2)
          if fmpz(p).is_prime() and pow(14, (p - 1) // 2, p) == 1]


def weights(square_limit):
    """Enumerate squarefree supports with sigma below the largest taper endpoint."""
    rules = []
    for p in PRIMES:
        if p <= square_limit:
            density = fmpq(2 * (p - 1), p**2)
            cost = 4
        else:
            density = fmpq(2, p)
            cost = 2
        sigma = 1 + cost / density
        if sigma < WEIGHT_LIMIT:
            rules.append((sigma, p, density / (1 - density)))
    rules.sort()

    def extend(index, sigma, weight, largest):
        yield sigma, weight, largest
        for j in range(index, len(rules)):
            mult, p, h = rules[j]
            if sigma * mult >= WEIGHT_LIMIT:
                break
            yield from extend(j + 1, sigma * mult, weight * h, max(largest, p))

    return sorted(extend(0, fmpq(1), fmpq(1), 1))


def upper(length, cutoff, terms):
    """Selberg majorant with exact CRT discrepancy and a linear taper."""
    taper = isqrt(6 * length) + 1
    assert 1 < taper <= WEIGHT_LIMIT
    norm = mass = error = fmpq(0)
    for sigma, h, largest in terms:
        if sigma >= taper:
            break
        if largest > cutoff:
            continue
        weight = h * (taper - sigma)
        norm += weight
        mass += weight * (taper - sigma)
        error += weight * sigma
    return int(((length * mass + error**2) / norm**2).floor())


def lower_bounds(length, terms, cutoffs):
    """Subtract disjoint least-divisor classes. Each root gives a shorter interval."""
    remaining = length
    density = fmpq(1)
    discrepancy = 1
    pos = 0
    for cutoff in cutoffs:
        while pos < len(PRIMES) and PRIMES[pos] <= cutoff:
            p = PRIMES[pos]
            size = (length + p - 1) // p
            limit = upper(size, p - 1, terms)
            if pos < 10:
                limit = min(limit, int((size * density + discrepancy - 1).floor()))
                density *= fmpq(p - 2, p)
                discrepancy *= 3
            remaining -= 2 * limit
            pos += 1
        yield max(0, remaining)


def bounds(length, trial, parity, cutoffs=CUTOFFS):
    """Use a subinterval of length L and a containing interval of length L+1."""
    trial_max = parity_max = length + 1
    for cutoff, lower in zip(cutoffs, lower_bounds(length, trial, cutoffs)):
        trial_max = min(trial_max, upper(length + 1, cutoff, trial))
        square_tail = sum(2 * (length // p**2 + 1) for p in PRIMES
                          if SQUARE_LIMIT < p <= cutoff)
        parity_max = min(parity_max, upper(length + 1, cutoff, parity) + square_tail)
        assert lower <= trial_max <= parity_max
        yield cutoff, lower, trial_max, parity_max


def scaled_checks(trial, parity):
    """Compare two interval sizes to literal trial division on smaller grids."""
    cutoffs = (13, 47, 127)
    primes = [p for p in PRIMES if p <= cutoffs[-1]]
    modulus = prod(p**2 for p in primes)
    checked = 0
    for e in range(43, 66, 2):
        m = (e - 3) // 2
        r = e // 3 + 1
        step = 1 << (r - 1)
        labels = progression(e, r)
        center = labels[0] * pow(3 * step, -1, modulus) % modulus
        values = []
        for j, x in enumerate(labels):
            n = 2**e - 7 * x**2
            shifted = 2**(2 * (m - r) + 5) - 63 * (j + center)**2
            assert (n - step**2 * shifted) % modulus == 0
            values.append(n)
        checked += len(values)
        for central in (0, 1):
            selected = [n for n in values if n > central * 2**(e - 1)]
            length = isqrt((1 << (2 * (m - r) + 7 - central)) // 63)
            assert length <= len(selected) <= length + 1
            for cutoff, lower, high, unresolved in bounds(length, trial, parity, cutoffs):
                tested = [p for p in primes if p <= cutoff]
                rough = sum(all(n % p for p in tested) for n in selected)
                ambiguous = sum(all(n % p or n % (p*p) == 0 for p in tested)
                                for n in selected)
                assert lower <= rough <= high and rough <= ambiguous <= unresolved
    print("distinct scaled labels checked", checked)


if __name__ == "__main__":
    started = process_time()
    trial, parity = weights(0), weights(SQUARE_LIMIT)
    scaled_checks(trial, parity)
    for bits in (62, 63):
        length = isqrt((1 << bits) // 63)
        print("minimum length", length, "cutoff, trial lower, trial upper, parity upper")
        for row in bounds(length, trial, parity):
            print(*row)
    print("CPU seconds", round(process_time() - started, 3))
