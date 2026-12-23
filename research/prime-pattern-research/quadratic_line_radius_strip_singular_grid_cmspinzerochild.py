"""Recover one ordinary or primitive signed count parity from rounded increments."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinrough import labelled
from quadratic_line_radius_strip_singular_grid_tree_check import square_roots


def histories(k, roots):
    modulus = 1 << (k+3)
    width = 1 << (k+1)
    log = {}
    z = 1
    for y in range(width):
        log[z] = y
        z = 5*z % modulus
    raw, primitive = [0]*width, [0]*width
    for row in product((1, -1), repeat=k):
        t, z, b = spin(row, False)
        y = log[z % modulus]
        raw[y] += 1
        primitive[y] += gcd(t, b) == 1
    independent = [0]*width
    for z, count, _, _ in labelled(k, roots):
        independent[log[z % modulus]] += count
    assert independent == primitive
    for counts in (raw, primitive):
        levels = {k+1: counts}
        for j in range(k, 0, -1):
            half = 1 << j
            fine = levels[j+1]
            levels[j] = [x+y for x, y in zip(fine, fine[half:])]
        yield levels


def packet(value, shift, bits):
    """Nearest integer to value/2^shift, retaining a guard before rounding."""
    guard = value >> (shift-1) if shift > 0 else value << (1-shift)
    guard &= (1 << (bits+3))-1
    mask = (1 << (bits+2))-1
    result = ((guard+1) >> 1) & mask
    if shift > 0:
        denominator = 1 << shift
        quotient, remainder = divmod(value, denominator)
        exact = quotient+(2*remainder >= denominator)
    else:
        exact = value << (-shift)
    assert result == exact & mask
    return result


def bit(total, exponent):
    if exponent == 0:
        return total & 1
    return ((total+(1 << (exponent-1))) >> exponent) & 1


def replay(levels, k, p, strict, stats):
    mask = (1 << (p+2))-1
    previous = [packet(n, k-1-p, p) for n in levels[1]]
    for j in range(2, k+2):
        half = 1 << (j-1)
        current = [0]*(2*half)
        counts = levels[j]
        for i in range(half):
            diff = counts[i]-counts[half+i]
            delta = packet(diff, k+1-j-p, p)
            current[i] = (previous[i]+delta) & mask
            current[half+i] = (previous[i]-delta) & mask
            if strict:
                stats["parent packets"] += 1
                stats["negative"] += diff < 0
        if j >= k-3:
            exponent = p+j-k
            for i, count in enumerate(counts):
                actual = bit(current[i], exponent)
                if strict:
                    assert actual == count % 2
                    stats["targets"] += 1
                    stats["empty"] += count == 0
                    stats["wrong orientation"] += bit(current[i ^ half], exponent) != count % 2
                else:
                    stats["one less bit"] += actual != count % 2
        previous = current


def small(first, last, roots):
    totals = [Counter(), Counter()]
    for k in range(first, last+1):
        p = 3
        while max(0, k-p-1)+int(k-1 > p) >= 1 << (p-3):
            p += 1
        for stats, levels in zip(totals, histories(k, roots)):
            replay(levels, k, p, True, stats)
            replay(levels, k, p-1, False, stats)
    for mode, stats in zip(("ordinary", "primitive"), totals):
        print("K, mode", first, last, mode, dict(stats))


def physical():
    k = 166490646
    h = k//3-300
    low, high = k-25, k+1
    p = 52
    constant = Fraction("0.946687053508148402271621531801285752667")
    anchor = round(constant*(1 << p))
    assert anchor == 4263499461415770
    assert abs(anchor-constant*(1 << p))+Fraction(1, 1 << 26) < Fraction(1, 2)
    bound = Fraction((high-h+1)*9, 1 << 31)
    assert bound < Fraction(1, 2)
    print("Start depth, primitive anchor, uniform error", h, anchor, float(bound))
    for m in range(low, high+1):
        exponent = p+m-k
        assert 27 <= exponent <= 53
        for expected in (0, 1):
            center = expected << exponent
            for sign in (-1, 1):
                shifted = center+sign*((9*(m-h+1)+15)//16)
                assert bit(shifted % (1 << (p+2)), exponent) == expected

    # A tie-free 51-bit failure with integral sibling counts.
    pulses = 3*(1 << 25)
    start = k//3
    finish = start+pulses+1
    assert finish < k-2753536-3 and k-finish >= 54
    pulse, last = Fraction(3, 1 << 54), Fraction(7, 1 << 29)
    assert pulses*pulse+last == Fraction(1, 1 << 25)
    for bits in (51, 52):
        total = (1 << bits)+pulses*round(pulse*(1 << bits))+round(last*(1 << bits))
        assert bit(total, bits-25) == int(bits == 52)
    print("Pulse count, last nonzero level", pulses, finish)

    for width, faster, slower in ((2753536, 9.74055, 9.36804), (1180672, 9.62812, 9.28450)):
        shared = k-width-2
        root_steps = sum(k-a-3-shared for a in (22, 22, 21, 20, 20))
        requests = shared-h+root_steps+24*(high-low)
        assert requests == k-h+4*width+512
        seconds = [days*24*86400/requests for days in (slower, faster)]
        print("Width, common levels, all requests, bytes, seconds per request",
              width, shared-h, requests, 8*requests, seconds)


if __name__ == "__main__":
    roots = square_roots(isqrt(8 << 24))
    small(5, 8, roots)
    small(9, 12, roots)
    physical()
