"""A spacing certificate for the norm-15 family of Mersenne lines."""

import resource
from hashlib import sha256
from math import expm1, fsum, log, log2, prod
from time import process_time

import gmpy2 as g
import numpy as np
from flint import ctx

from grid_inspector_effort import YEAR, checked_ms
from grid_inspector_mersenne_budget import candidate_probabilities
from grid_inspector_mersenne_fixed import lift
from grid_inspector_mersenne_packet import all_even
from principal_trace_dyadic import approximation

UPPER = 449_999_947
M = (UPPER + 5) // 6
HEIGHT = 1 << 20
PRECISION = 2 * HEIGHT + 24
CUTOFF = UPPER - 2 * (HEIGHT + 32)


def approximate(root, bits, height, precision):
    """Round the root prefix, then check the fraction by integer inequalities."""
    assert bits > precision + 2
    prefix = (int(root >> (bits - precision - 1)) + 2) // 4 * 2
    assert abs((g.mpz(prefix) << (bits - precision)) - root) <= g.mpz(1) << (
        bits - precision
    )
    num, den = approximation(prefix, precision)
    assert g.gcd(num, den) == 1 and abs(prefix * den - (num << precision)) <= den
    assert 1 << height < den < 1 << (height + 20)
    return num, den


def small():
    from grid_inspector_mersenne_lines import odd_root

    for bits in range(128, 257, 32):
        height = 12
        precision = 2 * height + 24
        root = g.f_mod_2exp(15 * lift(bits), bits)
        assert (
            root == odd_root(-15, bits + 1)
            or root + odd_root(-15, bits + 1) == 1 << bits
        )
        _, den = approximate(root, bits, height, precision)
        closest = min(
            min(r, (1 << bits) - r)
            for i in range(1, (1 << height) + 1)
            if (r := int(g.f_mod_2exp(i * root, bits)))
        )
        assert 2 * den * closest > 1 << bits
    print("Small positive denominator checks", 5 * (1 << height))


def certificate():
    bits = 4 * M
    start = process_time()
    root = g.f_mod_2exp(15 * lift(bits), bits)
    # The square of the discarded upper block starts beyond the precision.
    shift = bits // 2 + 1
    lower = g.f_mod_2exp(root, shift)
    upper = root >> shift
    base = lower * lower + 15
    assert g.bit_scan1(base) >= shift
    assert g.bit_scan1((base >> shift) + 2 * lower * upper) >= bits + 1 - shift
    del lower, upper, base
    lifted = process_time()
    num, den = approximate(root, bits, HEIGHT, PRECISION)
    assert (CUTOFF + 1) // 2 + M + 2 <= bits - HEIGHT - 32
    assert PRECISION == 2 * HEIGHT + 24
    multiple = g.mpz(den) * root
    error = abs(multiple - (g.mpz(num) << bits))
    assert error << HEIGHT < g.mpz(1) << (bits - 3)
    # A whole interval of scales near a^2, where u is in the top half.
    a = (g.mpz(1) << (M // 2 - 1)) + 3
    assert M % 2 == 0 and g.gcd(a, 30) == 1
    scaled = g.f_mod_2exp(multiple, bits)
    del multiple
    shift = M // 2 - 1
    phase = g.f_mod_2exp(scaled << (2 * shift), bits)
    phase = g.f_mod_2exp(phase + (6 * scaled << shift) + 9 * scaled, bits)
    margin = min(phase, (g.mpz(1) << bits) - phase)
    assert margin > ((error << HEIGHT) + (g.mpz(den) << (bits - HEIGHT - 32)))
    print("Height, root bits, last covered p", HEIGHT, bits, CUTOFF)
    print(
        "Approximant widths, scaled error log upper, phase log lower",
        num.bit_length(),
        den.bit_length(),
        error.bit_length() + HEIGHT - bits,
        margin.bit_length() - 1 - bits,
    )
    digest = sha256(root.to_bytes((bits + 7) // 8, "little")).hexdigest()
    assert digest == "9657d497a62b97e06388d13646603fc76a6686e33ca1bdf3f09ef5b3cbe05d75"
    print("Root digest", digest)
    print(
        "Lift and full certificate CPU s, peak bytes",
        lifted - start,
        process_time() - start,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )


def coverage():
    """Price an entire interval when each hit is read directly from the output."""
    labels, _, prob = candidate_probabilities()
    hazard = -np.log1p(-prob)
    crossing = int(np.cumsum(hazard).searchsorted(log(2)))
    before = fsum(hazard[:crossing])
    after = before + hazard[crossing]
    assert before < log(2) < after
    print(
        "Boundary, n, lo, previous, max, before, after",
        crossing + 1,
        labels[0],
        labels[crossing - 1],
        labels[crossing],
        -expm1(-before),
        -expm1(-after),
    )
    for rate in (1.0, 0.99, 0.95, 0.90):
        down = -np.log1p(-rate * prob)
        j = int(np.cumsum(down).searchsorted(log(2)))
        if j < len(labels):
            print(
                "Scale, count, P, grid exponent",
                rate,
                j + 1,
                labels[j],
                2 * ((int(labels[j]) + 5) // 6) - 2,
            )
    m = (int(labels[crossing]) + 5) // 6
    remaining = (
        YEAR - 27 * 3600 - 2 * int(labels[crossing]) * checked_ms()["checked_ms"] / 1000
    )
    print(
        "m, reduced bits, seconds, log2 gap at 1e18 direction visits/s",
        m,
        2 * m - 2,
        remaining,
        2 * m - 2 - log2(remaining * 1e18),
    )
    limit = int(labels.searchsorted(CUTOFF, "right"))
    assert labels.searchsorted(UPPER, "right") == 2_328_329
    groups = [619232, 619232] + [1 << i for i in range(19, -1, -1)]
    assert sum(groups) == limit
    blocks = np.split(prob[:limit], np.cumsum(groups)[:-1])
    print(
        "Coverage, largest, next, adjusted groups",
        limit,
        labels[limit - 1],
        labels[limit],
        1 - prod(map(all_even, blocks)),
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (18, 19))
    ctx.threads = 1
    small()
    certificate()
    coverage()
