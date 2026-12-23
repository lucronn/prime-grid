"""Check the Mersenne quarter-count bit against every square-pair lag."""

from proth_diffusion_auxtrace import floor_sum


def factor_odd(number):
    factors = {}
    q = 3
    while q * q <= number:
        while number % q == 0:
            factors[q] = factors.get(q, 0) + 1
            number //= q
        q += 2
    if number > 1:
        factors[number] = 1
    return factors


def literal_counts(modulus, width):
    quarter_count = 0
    nonzero_count = 0
    pair_word = 0
    for x in range((modulus + 1) // 2):
        y = x * x % modulus
        quarter_count += 4 * min(y, modulus - y) < modulus
        nonzero_count += y != 0
        if 2 * y > modulus:
            # The leading bit is one. All lag products are the bits themselves.
            pair_word ^= (y << width) // modulus
    if pair_word >> (width - 1):
        pair_word ^= (1 << width) - 1
    return quarter_count, nonzero_count % 2, pair_word


def floor_lag(factors, j):
    result = 0
    for q, e in factors.items():
        if q % 8 == 1:
            continue
        assert q % 8 == 7
        d = 1
        for _ in range(e):
            d *= q
            total = floor_sum((d + 1) // 2, d, 1 << (j + 1), 0)
            assert total % 2 == 0
            result ^= (total // 2) % 2
    return result


def check(modulus, width):
    factors = factor_odd(modulus)
    quarter, nonzero, observed = literal_counts(modulus, width)
    predicted = [floor_lag(factors, j) for j in range(width)]
    for j, bit in enumerate(predicted):
        assert (observed >> (width - j - 1)) & 1 == bit
    zero_adjustment = sum(e // 2 for q, e in factors.items() if q % 8 == 7)
    assert nonzero == ((modulus - 1) // 2 - zero_adjustment) % 2
    low_bit = sum((e + 1) // 2 for q, e in factors.items() if q % 16 == 7) % 2
    assert predicted[0] == 0 and predicted[1] == predicted[2] == low_bit
    if width >= 4:
        assert predicted[3] == 0
    central = (modulus + 1) // 2 - quarter
    assert central % 4 == 2 * low_bit
    return quarter, low_bit


if __name__ == "__main__":
    comparisons = 0
    print("p, quarter deficit, first lag difference")
    for p in range(3, 24, 2):
        quarter, bit = check((1 << p) - 1, p)
        deficit = (1 << (p - 2)) - quarter
        assert deficit % 4 == 2 * (bit ^ (p == 3))
        print(p, deficit, bit)
        comparisons += p

    # Additional proper divisors of odd-exponent Mersenne numbers.
    for modulus in (7**2, 7**3, 7**4, 7**5, 7**2 * 73, 7 * 73**2, 73**3, 23**2 * 7):
        width = modulus.bit_length()
        check(modulus, width)
        comparisons += width
    print(f"Checked {comparisons} lag differences.")
