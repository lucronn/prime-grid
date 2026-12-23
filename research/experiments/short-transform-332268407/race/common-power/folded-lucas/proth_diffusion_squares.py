"""Normalize square factors before solving the short-label parity equations."""

from collections import Counter
from functools import cache
from math import gcd
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_bridge import L, certificates
from proth_diffusion_limit4 import FIXED, base_system, window_forms
from proth_diffusion_recode import (
    TARGET, impose, reduce_row, select, selectors, short_labels,
)
from proth_diffusion_wide import EXTRA
from proth_diffusion_windows import codes, expansion, final_rows, index, leftovers, transition


def canonical(a, c, j):
    """Return the primitive (A,C) or None for an identically even parity."""
    exponent = L+6-j
    if a not in range(1, 16, 2) or c <= 0 or c.bit_length()+4 > exponent:
        raise ValueError("Expected odd 1 <= a <= 15 and 0 < c < 2^(L+2-j)")
    common = gcd(a, c)
    offset = a//common
    if offset in (1, 9):
        return offset, c//common
    return None


def fold(labels, j):
    """Combine scalar coefficients or linear forms by their primitive label."""
    result = Counter()
    for (a, c), row in labels.items():
        key = canonical(a, c, j)
        if key is not None:
            result[key] ^= row
    return {key: row for key, row in result.items() if row}


@cache
def power(j, modulus):
    return pow(2, L+6-j, modulus)


def excluded(a, c, j, primes):
    """Check odd valuations using only the already supplied prime list."""
    for p in primes:
        if (a+c*power(j, p)) % p:
            continue
        valuation = 1
        while not (a+c*power(j, p**(valuation+1))) % p**(valuation+1):
            valuation += 1
        if valuation % 2 and (p % 8 != 1 or valuation % 4 != 1):
            return True
    return False


def pending(labels, j, primes):
    packed = Counter()
    for a, c in labels:
        packed[c] |= 1 << (a//2)
    return leftovers(packed, j, primes)


def unresolved(rows, j, primes):
    """Normalize, apply all witnesses and retain the remaining linear forms."""
    normalized = fold(rows, j)
    return {key: normalized[key] for key in pending(normalized, j, primes)
            if not excluded(*key, j, primes)}


def constraints(rows, j, primes):
    """Compare the original tests, normalization and the extra valuation rule."""
    original = pending(rows, j, primes)
    normalized = fold(rows, j)
    unknown = pending(normalized, j, primes)
    stronger = {key for key in unknown if not excluded(*key, j, primes)}
    print("Split, primes, original, normalized, stronger",
          j, len(primes), len(original), len(unknown), len(stronger))
    return ([rows[k] for k in original], [normalized[k] for k in unknown],
            [normalized[k] for k in stronger])


def compare(groups):
    bands, raw, base, constant, third = base_system(64, groups)
    third_rows = constraints(short_labels(64, third), 3, FIXED)
    fourth = short_labels(256, window_forms(64, bands, groups, 3))
    for primes in (FIXED, FIXED+EXTRA):
        fourth_rows = constraints(fourth, 4, primes)
        systems = []
        for at_three, at_four in zip(third_rows, fourth_rows, strict=True):
            equations = base.copy()
            impose(equations, at_three)
            initial = len(equations)
            impose(equations, at_four)
            possible = bool(reduce_row(equations, raw[TARGET]))
            systems.append(equations)
            print("Ranks after j=3 and j=4, feasible", initial, len(equations), possible)
        original, normalized, stronger = systems
        assert len(original) == len(normalized)
        assert all(not reduce_row(original, row) for row in normalized.values())
        assert all(not reduce_row(normalized, row) for row in stronger.values())
        if primes == FIXED:
            assert not reduce_row(original, raw[TARGET])
        else:
            impose(original, [constant])
            chosen = select(original, raw[TARGET])
            active = {key for key, row in bands.items() if chosen & row}
            assert len(active) == 147
    return active


def fifth_window(bands, groups):
    matrices = [transition(i) for i in (0, 1)]
    selected = [sum(1 << index(*state) for state in group) for group in groups]
    labels = expansion(codes(matrices, selected, final_rows(bands), 5, 64))
    primes = FIXED+EXTRA
    unknown = leftovers(labels, 5, primes)
    distinct = Counter(canonical(*key, 5) for key in unknown)
    assert None not in distinct
    odd = fold(dict.fromkeys(unknown, 1), 5)
    zeroes = {key for key in odd if excluded(*key, 5, primes)}
    assert zeroes == {(1, c) for c in (22, 36, 76, 196, 406)}
    kept = set(odd)-zeroes
    assert kept == set(unresolved(dict.fromkeys(unknown, 1), 5, primes))
    assert (len(unknown), len(distinct), len(odd), len(kept)) == (166, 142, 130, 125)
    print("Distinct, odd, after valuations", len(distinct), len(odd), len(kept))
    for a in (1, 9):
        print("Primitive offset, remaining coefficients", a, sorted(c for k, c in kept if k == a))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    assert all(fmpz(p).is_prime() for p in FIXED+EXTRA)
    certificates()
    groups = selectors()
    fifth_window(compare(groups), groups)
    for j in range(3, 11):
        bits = 2*j+1
        cap = 1 << bits
        size = 2*cap-cap//3
        assert L+6-j > (bits+15)*size+4
    print("CPU seconds", round(process_time()-start, 4))
