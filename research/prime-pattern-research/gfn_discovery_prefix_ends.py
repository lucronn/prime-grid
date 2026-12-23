"""Verify signed prefix exponents and replay both ends of two small prime tests."""

from cmath import rect
from math import gcd, isqrt, sqrt, tau

from gfn_discovery_prefix_triples import trial_prime


def constants():
    # Use the same radix, multiplier and side-product ceilings as the triple proof.
    gap = 81_000
    minimum_starts = 332_000_000 - 11 * 2**21 - 500 - 2
    assert minimum_starts == 308_930_826
    assert 2 * gap * 1_000_000 < 525 * minimum_starts
    # One-sided degrees lose two bits for the start and 24 for m, or <500
    # for W. Allow two further bits for sqrt(p/M) and omitting zero.
    assert min(gap - 2 - 24, gap - 500, gap) - 2 > 80_000
    margins = [80_000 - bits - 6 - 28 * (6 + windows)
               for bits, windows in ((75_000, 12), (2500, 2500))]
    assert margins == [4490, 7326]
    print("Strict triple count floor, uncovered cap, six-state margins",
          minimum_starts, 2 * gap, *margins)


def signed_degree(h, base, last, shift):
    """base = 2^T W. The largest late shift is last."""
    if shift <= last:
        return base * (h % (1 << shift)) * (1 << (last - shift))
    return -(base << last) * (h >> shift)


def all_splits():
    panels = short = signs = 0
    for h in range(3, 512, 2):
        top = h.bit_length() - 1
        for power, side in ((2, 1), (5, 3)):
            base = side << power
            order = base * h
            for last in range(1, top):
                scale = base << last
                assert gcd(scale, order) == base
                for first in range(last + 1, top + 1):
                    gap = first - last
                    degrees = set()
                    shifts = (*range(1, last + 1), *range(first, top + 1))
                    for shift in shifts:
                        d = signed_degree(h, base, last, shift)
                        raw = -scale * (h >> shift)
                        assert (raw - d) % order == 0
                        assert 0 < (abs(d) << gap) < order
                        if shift <= last:
                            assert 0 < d < scale
                            assert d & -d == 1 << (power + last - shift)
                            assert (raw + d) % order != 0
                            signs += 1
                        else:
                            assert d == raw < 0
                        degrees.add(d)
                    assert len(degrees) == len(shifts)
                    panels += 1
                    if 1 << (2 * gap) > order:
                        assert all(d * d < order for d in degrees)
                        short += 1
    assert signed_degree(72, 4, 3, 1) == 0
    assert signed_degree(73, 4, 3, 0) == 0
    assert (panels, short, signs) == (11_260, 624, 31_748)
    print("Split panels, both degrees below sqrt(M) by gap, sign controls",
          panels, short, signs)


def binary_states(witness, h, shifts, prime):
    """Follow every mixed bit including the last. Return the selected strict states."""
    value = 1
    states = []
    for shift in range(h.bit_length() - 1, -1, -1):
        value = value * value % prime
        if (h >> shift) & 1:
            value = value * witness % prime
        if shift in shifts:
            states.append(value)
    return tuple(states), value


def add_frequencies(totals, states, prime):
    alternating = sum(states[::2]) - sum(states[1::2])
    for i, value in enumerate((*states, sum(states), alternating)):
        totals[i] += rect(1, tau * (value % prime) / prime)


def compare_bounds(prime, totals, degrees, count):
    """Check the pole orders for each coordinate and the two full-support vectors."""
    observations = []
    supports = [(d,) for d in degrees] + [degrees, degrees]
    for total, support in zip(totals, supports, strict=True):
        plus = max(0, max(support))
        minus = max(0, -min(support))
        assert 0 < max(plus, minus) < prime
        if plus and minus:
            bound = (plus + minus) * sqrt(prime)
        else:
            bound = (max(plus, minus) - 1) * sqrt(prime) + 1
        bound /= prime - 1
        amplitude = abs(total) / count
        assert amplitude <= bound + 1e-10
        observations.append((amplitude, bound))
    return observations


def reduced_field(prime, odd, side, expected_cells, expected_nontrivial):
    trial_prime(prime)
    trial_prime(side)
    assert prime == (2 * odd)**2 + 1 and odd in (side, side**3)
    # The only prime divisors of p-1 are 2 and side. Use m=2W at T=2.
    order = prime - 1
    generator = next(g for g in range(2, prime)
                     if pow(g, order // 2, prime) != 1
                     and pow(g, order // side, prime) != 1)
    base = 4 * side
    m = 2 * side
    h = order // base
    endpoint = pow(3, 2 * h, prime)
    top = h.bit_length() - 1
    last = 2
    scale = base << last
    early = (top, top - 1, top - 2)
    shifts = (*early, last, 1)
    assert early[-1] > last
    powers = tuple(h >> shift for shift in shifts)
    degrees = tuple(signed_degree(h, base, last, s) for s in shifts)
    simple = tuple(m * (h >> s) for s in early)
    initial = tuple(pow(3, h >> s, prime) for s in early)
    seen = set()
    cells = {2: set(), 4: set()}
    full_totals = [0j] * (len(early) + 2)
    results = []
    # The cosets are c=3g^(m offset). For t=g^n take u=g^offset t^(-B/m),
    # so w=3u^m=c t^(-B). Verify all three evaluations on each trajectory.
    for offset in range(base // m):
        representative = pow(generator, offset, prime)
        c = 3 * pow(representative, m, prime) % prime
        coefficients = tuple(pow(c, exponent, prime) for exponent in powers)
        totals = [0j] * (len(shifts) + 2)
        t = 1
        for _ in range(h):
            w = c * pow(t, -scale, prime) % prime
            assert w not in seen
            seen.add(w)
            states, end = binary_states(w, h, shifts, prime)
            assert end * end % prime == endpoint
            signed = tuple(a * pow(t, d, prime) % prime
                           for a, d in zip(coefficients, degrees, strict=True))
            assert signed == states
            u = representative * pow(t, -(scale // m), prime) % prime
            assert 3 * pow(u, m, prime) % prime == w
            direct = tuple(a * pow(u, d, prime) % prime
                           for a, d in zip(initial, simple, strict=True))
            assert direct == states[:len(early)]
            add_frequencies(totals, states, prime)
            add_frequencies(full_totals, direct, prime)
            for modulus, occupied in cells.items():
                occupied.add(tuple(x % modulus for x in states))
            t = t * generator % prime
        results.extend(compare_bounds(prime, totals, degrees, h))
    assert len(seen) == order // m
    results.extend(compare_bounds(prime, full_totals, simple, len(seen)))
    occupied = tuple(len(c) for c in cells.values())
    nontrivial = sum(bound < 1 for _, bound in results)
    assert occupied == expected_cells
    assert len(results) == 19 and nontrivial == expected_nontrivial
    print("Prime, shifts, signed degrees, witnesses, cells", prime, shifts, degrees,
          len(seen), *occupied)
    print("Frequency checks, nontrivial bounds, peak amplitude, peak ratio",
          len(results), nontrivial,
          round(max(a for a, _ in results), 10),
          round(max(a / b for a, b in results), 10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    constants()
    all_splits()
    reduced_field(21_317, 73, 73, (32, 136), 1)
    reduced_field(470_597, 343, 7, (32, 1024), 19)
