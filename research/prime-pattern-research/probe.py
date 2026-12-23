"""Finite bounds for generic modular probe transcripts, using exact rationals."""

from fractions import Fraction as Q
from math import ceil, exp, factorial, log, log1p

from digit_sieve import M, SIEVE_BITS


LO = Q(69314, 100000)
HI = Q(69315, 100000)
EULER = Q(1782, 1000)  # upper bound for exp(Euler's constant)
SMALL_ERROR = Q(1, 2**96)
DEPTH = 2048
DAYS = Q(2611, 100)
YEAR = Q(1461, 4)


def exp_upper(x):
    assert 0 < x < 1
    return 1 + x + x*x / (2 * (1 - x/3))


def check_constants():
    head = sum(Q(2, i * 3**i) for i in range(1, 16, 2))
    assert LO < head < head + Q(9, 4 * 17 * 3**17) < HI
    # H_n - log n decreases to Euler's constant. Round each summand up.
    scale = 10**10
    gamma = Q(sum((scale + i - 1)//i for i in range(1, 4097)), scale) - 12 * LO
    assert exp_upper(gamma/16)**16 < EULER
    assert 2*HI - 1 + (1 + 21*HI)/1024 < Q(41, 100)
    assert inverse_product(84) < 54
    assert 54 < sum(Q(5**i, factorial(i)) for i in range(8))
    assert 54 * Q(5**63, factorial(63)) < SMALL_ERROR / 2
    assert inverse_product(15_000_100) < 2**24
    # theta(2^b) / log 2 > 3 * 2^b/4 for b>=94.
    assert 95 + 94 * 2**47 < 2**92
    assert 2**93 + 84 * 2**84 + 2*M + 1 < 3 * 2**92
    # Room for excluded primes of a progression step and a Gram row.
    assert Q(2*M, 94 * (2**94 - 1)) < Q(1, 2**72)
    assert (1 + Q(1 + M, 2**64)) * exp_upper(Q(1, 2**72)) < 1 + Q(1, 2**36)


def log_error(bits):
    assert bits >= SIEVE_BITS
    return Q(141, 100) / (bits * LO) + Q(3, 2**42)


def inverse_product(bits):
    """Upper bound for the reciprocal odd-prime product through 2^bits."""
    return EULER * bits * HI * exp_upper(log_error(bits)) / 2


def band_error(order):
    # A band whose endpoint logs differ by a factor at most two.
    assert HI + log_error(SIEVE_BITS) < Q(718, 1000)
    assert 2 * exp_upper(log_error(SIEVE_BITS)) < Q(205, 100)
    return Q(205, 100) * Q(718, 1000)**(order+1) / factorial(order+1)


def correction(top_order, inner_order):
    # At most 18 bands above 84 bits. A uniform bound keeps the depth
    # thresholds valid without interpolating between sampled outcomes.
    return SMALL_ERROR + band_error(top_order) + 17 * band_error(inner_order)


def bounds(free, depth, top_order=8, inner_order=8):
    bits = max(94, depth + 73)
    assert 262_144 <= free <= M-2 and bits <= 15_000_100
    assert bits <= SIEVE_BITS * 2**18
    # Halve log endpoints with upward rounding, stopping at the 84-bit sieve.
    level = 62 * SIEVE_BITS + (1 + top_order + inner_order)*bits + 18*inner_order
    assert level + 128 <= free
    loss = correction(top_order, inner_order)
    survival = (1 - loss) / inverse_product(bits)
    gain = Q(bits, SIEVE_BITS) * exp_upper(log_error(SIEVE_BITS))
    gain *= (1 + SMALL_ERROR) / (1 - loss)
    raw_prime = 4 * (1 + Q(1, 2**36)) / ((free - 64) * LO)
    return bits, survival, gain, raw_prime / survival


def thresholds():
    loss = correction(8, 8)
    scale = exp_upper(log_error(SIEVE_BITS)) * (1 + SMALL_ERROR) / (1 - loss)
    for goal in (10, 100, 1000, 10_000, 111_000):
        depth = ceil(goal * SIEVE_BITS / scale) - 73
        before = bounds(M-2, depth-1)[2]
        after = bounds(M-2, depth)[2]
        assert before < goal <= after
        print(f"first depth left open for {goal}x: {depth}")


def prices():
    _, _, gain, cap = bounds(M-2, DEPTH)
    chance = exp(0.5772156649015329) * SIEVE_BITS / (2 * M)
    for name, p in (("ordinary", chance), ("optimistic after probes", chance * float(gain))):
        tests = ceil(log(0.5) / log1p(-p))
        print(f"{name}: p={p:.10g} tests={tests}, years with replay="
              f"{float((tests+1) * DAYS / YEAR):.4f}")
    required = ceil(Q(1, 2) / cap)
    print("union-bound minimum full tests and T4-years with replay",
          required, float((required + 1) * DAYS / YEAR))
    print("modeled seconds for 2048 sequential squares", 0.0066899224 * DEPTH)
    assert (YEAR - DAYS) // DAYS == 12


def main():
    check_constants()
    for free in (2**18, 2**20, M - 2 - 160 * 10**6, M-2):
        bits, survival, gain, cap = bounds(free, DEPTH)
        assert gain < 30 and cap < Q(1, 24)
        print(f"n={free} comparison={bits}, survival floor {float(survival):.12g}, "
              f"gain cap {float(gain):.9f}, p cap {float(cap):.10g}, 12p={float(12*cap):.10g}")
    thresholds()
    for depth, orders in ((1_900_000, (8, 8)), (10_000_000, (6, 6)),
                          (15_000_000, (4, 6))):
        bits, _, gain, cap = bounds(M-2, depth, *orders)
        print(f"depth={depth}, bits={bits}, gain cap {float(gain):.6f}, 12p={float(12*cap):.8f}")
    prices()


if __name__ == "__main__":
    main()
