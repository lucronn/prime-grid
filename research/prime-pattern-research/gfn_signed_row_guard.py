"""Small exact controls for the guarded dyadic check in gfn_signed_row_guard.md."""

from decimal import Decimal
from itertools import product
from math import gcd, lcm


WIDTHS = (2, 3, 2, 3)
ODD = (3, 1, 3, 1)
DYADIC = (4, 2, 2, 1)
CHUNKS = (1, 6, 1, 5)
ERROR_MULTIPLE = lcm(
    *ODD,
    *DYADIC,
    *(abs(ODD[i] * DYADIC[j] - ODD[j] * DYADIC[i])
      for i in range(4) for j in range(i)),
)


def split_digit(digit, span, first):
    """Represent one radix 2^span + 2^first digit with an optional tripling."""
    step = 1 << (span - first)
    head, tail = divmod(digit, step + 1)
    word = head * step + min(tail, step - 1)
    return word, int(tail == step)


def chunks(word):
    values = []
    for width in reversed(WIDTHS):
        word, chunk = divmod(word, 1 << width)
        values.append(chunk)
    assert word == 0
    return tuple(reversed(values))


def exact_states(seed, digits, modulus):
    states = [seed]
    for width, chunk in zip(WIDTHS, digits, strict=True):
        power = pow(states[-1], 1 << width, modulus)
        states.append(power * pow(3, chunk, modulus) % modulus)
    return states


def checks(states, digits, modulus):
    """Evaluate the positive odd row, the signed dyadic row and a bad control."""
    seed, first, second, third, end = states
    odd_sum = sum(w * digit for w, digit in zip(ODD, digits, strict=True))
    dyadic_sum = sum(w * digit for w, digit in zip(DYADIC, digits, strict=True))
    odd_seed = pow(seed, 12, modulus) * pow(3, odd_sum, modulus)
    dyadic_seed = pow(seed, 16, modulus) * pow(3, dyadic_sum, modulus)
    # Adjacent exponents in the positive odd row are 8-3, 12-1, 8-3.
    positive = (odd_seed * first**5 * second**11 * third**5 - end) % modulus == 0
    accumulator = first**2 * second * third % modulus
    signed = (dyadic_seed * accumulator**8 - end * accumulator**2) % modulus == 0
    # Moving the negative terms to the left in both rows permits lost units.
    denominator = first**3 * second * third**3
    numerator = first**8 * second**12 * third**8
    signed_odd = (odd_seed * numerator - end * denominator) % modulus == 0
    return positive, signed, signed_odd


def check_encoding():
    span = sum(WIDTHS)
    first = WIDTHS[0]
    radix = (1 << span) + (1 << first)
    clean = 0
    for digit in range(radix):
        word, extra = split_digit(digit, span, first)
        digits = chunks(word)
        assert word + digits[0] + extra == digit
        for modulus in (5, 7, 8, 11, 77):
            for seed in (1, 3, 11 % modulus):
                states = exact_states(seed, digits, modulus)
                assert all(checks(states, digits, modulus))
                commit = states[-1] * states[1] * 3**extra % modulus
                assert commit == pow(seed, radix, modulus) * pow(3, digit, modulus) % modulus
                clean += 1

    # Rebuild full powers with either possible high digit and an untouched suffix.
    boundary = 4 * radix**3
    for exponent in (boundary - 1, boundary, boundary + 1, 2**31 - 1, 2**32 - 1):
        prefix, suffix = divmod(exponent, 4)
        words = []
        for _ in range(3):
            prefix, digit = divmod(prefix, radix)
            words.append(split_digit(digit, span, first))
        assert prefix in (0, 1)
        seed = 3**prefix
        for word, extra in reversed(words):
            states = exact_states(seed, chunks(word), 77)
            seed = states[-1] * states[1] * 3**extra % 77
        assert pow(seed, 4, 77) * 3**suffix % 77 == pow(3, exponent, 77)
    print("Radix digits, clean histories", radix, clean)


def check_histories():
    """For each trace allow the fewest masked comparisons that can admit it."""
    total = accepted = unit = 0
    assert ERROR_MULTIPLE == 12
    for modulus in (5, 7, 8, 11):
        transitions = [
            [pow(i, 1 << width, modulus) * pow(3, digit, modulus) % modulus
             for i in range(modulus)]
            for width, digit in zip(WIDTHS, CHUNKS, strict=True)
        ]
        for states in product(range(modulus), repeat=5):
            faulty = sum(states[i+1] != row[states[i]] for i, row in enumerate(transitions))
            if faulty > 2:
                continue
            total += 1
            positive, signed, _ = checks(states, CHUNKS, modulus)
            if faulty + (not positive) + (not signed) > 2:
                continue
            accepted += 1
            commit = states[-1] * states[1] % modulus
            if commit == 0:
                continue
            unit += 1
            assert all(gcd(sample, modulus) == 1 for sample in states)
            expected = exact_states(states[0], CHUNKS, modulus)
            assert pow(commit, ERROR_MULTIPLE, modulus) == pow(
                expected[-1] * expected[1], ERROR_MULTIPLE, modulus
            )
    assert (total, accepted, unit) == (11887, 1703, 280)
    print("Traces, admissible before zero guard, unit", total, accepted, unit)


def check_failures():
    # A damaged positive row and a bad last transition can revive the 11 component.
    states = exact_states(11, CHUNKS, 77)
    states[-1] = (states[-1] + 7) % 77
    assert checks(states, CHUNKS, 77)[:2] == (False, True)
    assert gcd(states[-1], 77) == 1
    assert gcd(states[-1] * states[1], 77) == 11
    print("Revival without guard", states)

    # Two faulty transitions, no damaged rows. Keep the 7 component exact.
    states = exact_states(1, CHUNKS, 77)
    expected = states[-1] * states[1] % 77
    states[3] = 22 * states[3] % 77
    states[4] = 57 * states[4] % 77
    assert all(states)
    assert checks(states, CHUNKS, 77) == (False, True, True)
    commit = states[-1] * states[1] % 77
    assert gcd(commit, 77) == 1
    assert pow(commit, ERROR_MULTIPLE, 77) != pow(expected, ERROR_MULTIPLE, 77)
    print("Two signed rows fail with guard", states)


def price():
    span, block, radix, cache = 2**20, 1986, 17, 64
    count = (span - 1) * radix // (radix * block + 1)
    level = (count + radix - 1) // radix
    first = span - count * block - level
    assert (count, level, first) == (527, 31, 1923)
    correction = sum(
        (1 << ((i + radix - 1) // radix)) *
        ((1 << (first if i == count else block + int(i % radix == 0))) - 1)
        for i in range(count + 1)
    )
    assert correction.bit_length() - 1 >= max(first + level, block + 1)
    repeats, leftover = divmod(block, cache)
    products = cache.bit_length() - 1 + repeats + leftover
    assert products == 39
    square, multiply, compare = 6_885_231, 11_020_750, 803_926
    free = (cache - 1) * square + products * multiply
    guarded = free - square - (2 + 1 + 6) * multiply - 3 * compare
    assert guarded == 755_095_044
    print("Gross and guarded delta in ns", free, guarded)
    year = Decimal(31_557_600_000_000_000)
    for mixed, jobs, retries in ((421058944, 1569772, 3127114), (425581936, 1585636, 3158640)):
        spans = mixed - 2 * jobs
        trial_ceiling = 285 * jobs + Decimal("1.05") * retries
        print("Initial full-list delta in years, break-even s per job, gross ceiling in years",
              round(spans * guarded / year, 6),
              round(Decimal(spans * guarded) / (jobs * 10**9), 6),
              round(trial_ceiling * free / year, 6))


if __name__ == "__main__":
    check_encoding()
    check_histories()
    check_failures()
    price()
