"""Read exact weighted blocks through the Artin–Hasse coordinates on small fields."""
from collections import defaultdict
from time import process_time

from flint import ctx

from grid_carry_window import direct, paths
from grid_code_inverse import digit_polys, project, weights
from grid_igusa_witt import LIMIT, artin_hasse


def coefficients(k):
    """Pack left and right functionals as bit 0 and bit 1 of each entry."""
    b = 1 << k
    assert b < LIMIT
    modulus = 2*b
    values = [None]*modulus
    for w in range(modulus):
        # ell = -log(1-4w)/4 mod 2B. The j-th term has valuation
        # at least 2j-2-v2(j) >= j-1.
        ell = 0
        for j in range(1, k+2):
            low = j & -j
            coefficient = (4**(j-1)//low)*pow(j//low, -1, modulus)
            ell += coefficient*w**j
        ell %= modulus
        assert values[ell] is None
        digit = w
        for _ in range(k):
            digit = (digit-digit*digit)//2
        values[ell] = int(w % b == 0) | (2*(1-digit % 2))

    # A functional on E(W)^ell is determined by its values on
    # (E(W)+1)^i. Lucas gives the submasks of i in that expansion.
    mask = (1 << (b+1))-1
    series = (artin_hasse() ^ 1) & mask
    powers = [1]
    for _ in range(b):
        product = 0
        for j in range(b+1):
            if (series >> j) & 1:
                product ^= powers[-1] << j
        powers.append(product & mask)
    result = [0]*(b+1)
    for i in reversed(range(b+1)):
        assert powers[i] & -powers[i] == 1 << i
        for j in range(i+1):
            if j & i == j:
                result[i] ^= values[j]
        for j in range(i+1, b+1):
            if (powers[i] >> j) & 1:
                result[i] ^= result[j]
    assert result[b] == 2

    # Check the basis inversion also on ell > B, where the high bit toggles.
    for ell, value in enumerate(values):
        read = 0
        for i in range(b+1):
            if i & ell == i:
                for j in range(i, b+1):
                    if (powers[i] >> j) & 1:
                        read ^= result[j]
        assert read == value
    return result


def compare(m, cap, transitions):
    d = 2*m+1
    period = (1 << d)-1
    target = (period-1)//3
    k = m.bit_length()-1
    b = 1 << k
    assert d >= k+3
    functional = coefficients(k)
    digits = list(digit_polys(weights(d, k+1), period))
    left = project(digits, 0, k, period)
    right = 1+digits[k]
    observed = defaultdict(int)
    for x in range(period):
        y = (target-x) % period
        if int(left[x]) & int(right[y]):
            observed[x.bit_count(), y.bit_count()] ^= 1

    terms = direct(m, cap, transitions)
    checked = ones = 0
    for i in range(min(cap+1, b)):
        for j in range(min(cap-i, b)+1):
            a, c = b-1-i, b-j
            shift = a*(d+1)+c
            actual = 0
            for loss_left in range(i+1):
                for loss_right in range(j+1):
                    if functional[a+loss_left] & 1 and functional[c+loss_right] & 2:
                        poly = terms.get((loss_left, loss_right), 0)
                        actual ^= (poly >> shift) & 1
            assert actual == observed[a, c], (m, a, c, actual, observed[a, c])
            checked += 1
            ones += actual
    print("Depth, exact blocks, ones", m, checked, ones)
    return checked, ones


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    steps = paths(4)
    totals = [compare(m, 4, steps) for m in range(4, 9)]
    assert tuple(map(sum, zip(*totals))) == (71, 12)
    print("CPU seconds", round(process_time()-start, 3))
