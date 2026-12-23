"""Interval checks for adaptive local masks on a common random phase."""
from collections import Counter
from math import prod

from flint import arb, ctx, fmpz
from gmpy2 import primorial

from grid_affine_depth import mertens
from grid_order_new_theta36_screenyield import wheel_ratio


def bounds():
    two = arb(2)
    log_two = two.log()
    cutoff = 1 << 24
    assert primorial(cutoff).bit_length() < 25_000_000
    assert wheel_ratio(cutoff)[0] > 29 and mertens(128)[1] < 159
    cap, stop, order = 65_536, 125_000, 450_000
    raw_bits = 221_243_896
    fixed_bits = 25_000_000 + 128 * stop
    assert fixed_bits == 41_000_000
    phase_bits = raw_bits - fixed_bits - 1
    level = 57_000_000
    mean = cap * (arb(159) / 29).log()
    mass_loss = mean / (1 - arb(cap) / cutoff)
    assert mass_loss < 162_000 * log_two
    assert order * (1 + (mean / order).log()) + mass_loss < -2000 * log_two
    assert stop - mean + stop * (mean / stop).log() < -1100 * log_two
    # (order+1) (2^128 cap)^order CRT terms times at most z^2 pairs.
    slack = phase_bits - (128 + 16) * order - 19 - 2 * level - 162_000
    assert order + 1 < 2**19 and slack > 1_000_000
    slope = (two**29 / (128 * (two**128 - 1))).exp()
    assert slope < 1 + two**-100
    upper = 159 * slope / (level * log_two) * (1 + two**-1000)
    assert upper < arb("0.00000402436")
    print("Mean cap, negative log mass, rounding margin (bits)",
          mean.str(14), (mass_loss / log_two).str(14), slack)
    for count in (1, 14, 731, 124_243):
        chance = count * upper + two**-1000
        assert 2 * chance < 1
        print("Nominations, success upper", count, chance.str(15))


def reduced():
    """Exhaust one CRT period with two interleaved adaptive guesses per prime."""
    primes = (5, 7, 11, 13)
    period = 6 * prod(primes)
    observed = Counter()
    expected = {}
    hits = 0
    for x in range(period):
        state = 8 + x % 6
        first = {}
        matched = set()
        for p in (*primes, *reversed(primes)):
            if p in matched:
                continue
            if p in first:
                guess = (first[p] + 1 + state % (p - 1)) % p
            else:
                guess = first[p] = state % p
            match = x % p == guess
            if match:
                matched.add(p)
            state = 2 * state + int(match)
        observed[state] += 1
        expected[state] = prod(p - 2 for p in primes if p not in matched)
        # The shift is chosen entirely from the transcript.
        multiplier = 6 * (x + state % 17) + 1
        assert multiplier < 1 << 18
        n = 1 + (multiplier << 18)
        certified = pow(3, (n - 1) // 2, n) == n - 1
        assert certified == bool(fmpz(n).is_prime())
        hits += certified
    assert observed == expected and len(observed) == 6 * 3**len(primes)
    print("Reduced phases, transcripts, accepted nominations", period, len(observed), hits)


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    bounds()
    reduced()
