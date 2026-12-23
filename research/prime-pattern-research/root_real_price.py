"""Conditional probe costs under a common weighted stream and independent row orders."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, comb, prod
from random import Random

from bank_prefix import supply
from binary_rank import timed
from character import jacobi
from cubic_short import BITS, TICKETS, X, draw_bank
from cubic_sign_price import ROOM
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from probe import HI
from root_descent import auxiliaries
from root_descent_check import short_root
from root_real import compatible, parameters
from signed_price import geometric
from structure import primes_through


BIAS = Q(1, 10**19)
REQUESTS = 32


def seven_factors():
    primes = primes_through(BOUND//prod((5, 7, 11, 13, 17, 19)))[2:]
    assert prod(primes[:8]) > BOUND
    products = set()

    def visit(start, value, left):
        if not left:
            products.add(value)
            return
        for i in range(start, len(primes)):
            if value*primes[i]**left > BOUND:
                break
            visit(i+1, value*primes[i], left-1)

    visit(0, 1, 7)
    raw = [m for d in products for m in range(d, BOUND+1, d)]
    reduced = {m for m in raw if m % 3 == 1}
    assert len(products) == 367 and len(raw) == 467 and len(reduced) == 223
    print("seven-factor products, multiples, one mod three", len(products), len(raw), len(reduced))
    return len(reduced)


def permutation_controls():
    checks = 0
    for size in range(1, 13):
        for accepted in range(1, size+1):
            sums = [0]*accepted
            for subset in combinations(range(1, size+1), accepted):
                for i, value in enumerate(subset):
                    sums[i] += value
                    checks += 1
            for i, total in enumerate(sums, start=1):
                assert total*(accepted+1) == comb(size, accepted)*i*(size+1)
    # A hidden even character is independent of a candidate's odd Jacobi character.
    comparisons = 0
    for width in range(2, 7):
        words = range(1, 1 << width)
        bits = {v: sum(1 << x for x in range(1 << width) if (v & x).bit_count() % 2)
                for v in words}
        assert all(mask.bit_count() == 1 << (width-1) for mask in bits.values())
        for negative in words:
            odd = [v for v in words if (negative & v).bit_count() % 2]
            even = [v for v in words if not (negative & v).bit_count() % 2]
            for sigma, hidden in product(odd, even):
                assert (bits[sigma] & bits[hidden]).bit_count() == 1 << (width-2)
                comparisons += 1
    print("subset ranks and parity checks", checks, comparisons)


def price():
    high_rank = seven_factors()
    log_f = (2*(N_BITS+28)+64)*HI
    error = ((Q(2, 3)*log_f+2+BITS*HI)*(1 << (BITS//2))+2)*9/X
    rounding = Q(2*13400, TICKETS)
    missing = 9*log_f/X
    assert error+2*rounding+2*missing < BIAS
    print("even-character error", float(error+2*rounding+2*missing))
    positions = ceil(Q(SUPPLY*61, 100))
    root_cap = Q(2009, 1000)
    raw_cap = 640
    mean, second = geometric(Q(1, 2), REQUESTS)
    room = ROOM*SUPPLY-1800-positions*(Q(1, 1000)+Q(raw_cap, 10000))
    for length in (32768, 65536):
        # Compare the pair of acceptance flags and two necessary signs per word.
        delta = 32*BIAS*length
        slack = positions*(root_cap-mean-REQUESTS*delta)-REQUESTS
        variance = positions*(second-mean**2+REQUESTS**2*delta)
        variance += 3*positions**2*REQUESTS**2*delta
        root_over = variance/(variance+slack**2)
        false = positions*(Q(1, 2**REQUESTS)+delta)
        threshold = length//256
        low_mean = length*(Q(1, 128)-BIAS)
        rare_mean = length*(Q(1, 256)-BIAS)
        assert (low_mean-threshold+1)**2/(2*low_mean) > 46*HI
        assert (rare_mean-REQUESTS+1)**2/(2*rare_mean) > 52*HI
        shortage = Q(positions, 2**46)+Q(high_rank, 2**52)
        # On the accepted-order event, random interleavings are independent.
        expected_raw = 256*positions*root_cap+high_rank*length
        margin = raw_cap*positions-expected_raw
        assert margin > 0
        bernstein = margin**2/(2*length*(expected_raw+margin/3))
        assert bernstein > 128*HI
        setup = Q(length//32, 2**65)+length*(BIAS+Q(1, 2**95))
        small = (length*2**65+comb(length, 2))*Q(314, 100)*BITS*HI/X
        small += Q(314, 100)*length*SUPPLY*(N_BITS+28)*HI/X
        lower = supply(positions)-root_over-false-shortage-setup-small-Q(1, 2**128)
        seconds = room/(positions*root_cap)
        fallback = seconds/((N_BITS-2)*SQUARE_SECONDS)
        assert lower > Q(1, 2)
        print("words, bytes, prefix", length, 24*length, positions)
        print("root overrun, false, shortage, raw exponent, setup and small",
              *map(float, (root_over, false, shortage, bernstein, setup+small)))
        print("chance, seconds per reached root, product slots, fallback fraction",
              float(lower), float(seconds), int(seconds/SQUARE_SECONDS), float(fallback))


def draw_indices(size, rng):
    """A random permutation, allocating only the part that has been read."""
    moved = {}
    for i in range(size):
        j = rng.randrange(i, size)
        value = moved.get(j, j)
        moved[j] = moved.get(i, i)
        yield value


def diagnostic():
    times, counts = Counter(), Counter()
    rng = Random(20261216)
    with timed(times, "draw"):
        words = [ell for _ in range(4) for ell in draw_bank(32, rng, counts)]
        assert len(set(words)) == 128 and min(words) > 2**65
    with timed(times, "preparation"):
        menu = auxiliaries()
        rows = [(ell, pow(2, N_BITS, ell), next(p for p in menu if jacobi(ell, p) == -1))
                for ell in words]
    with timed(times, "multipliers"):
        data = [(k, *parameters(k)) for k in range(1, 47, 3)]
    selected = []
    with timed(times, "filter"):
        for k, q, odd in data:
            seen = set()
            for index in draw_indices(len(rows), rng):
                seen.add(index)
                ell, step, nonresidue = rows[index]
                candidate = (k*step-1) % ell
                sign = jacobi(-candidate, ell)
                if sign and compatible(sign*ell, q*candidate, odd):
                    selected.append((ell, q*candidate % ell, nonresidue))
                    counts["positive" if sign == 1 else "negative"] += 1
                counts["raw"] += 1
            assert len(seen) == len(rows)
    with timed(times, "roots"):
        for ell, disc, nr in selected:
            short_root(disc, ell, nr)
    print("diagnostic", dict(counts), dict(times))
    print("seconds per raw test, orientation", times["filter"]/counts["raw"],
          times["roots"]/len(selected))


if __name__ == "__main__":
    price()
    permutation_controls()
    diagnostic()
