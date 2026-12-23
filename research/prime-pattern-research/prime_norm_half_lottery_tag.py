"""Exact controls for the single-winner Euler tag. See the companion protocol."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod

from flint import fmpz

from prime_norm_half_jump import positive
from prime_norm_half_lottery import K_BITS, L, U, WIDTHS, nested
from theta_decode import Field


def exponents(first, second, residue, order):
    """Fold the unique carry into the first input, before multiplying."""
    period = order**2
    return ((first % period + order-1-residue)//order % order,
            (second % period)//order)


def phase(field, step):
    """Normalize the phase so each physical slot advances by one field shift."""
    quotient, remainder = divmod(step, field.order)
    assert not remainder
    return field.power(2, pow(quotient, -1, field.order))


def decode(field, start, tag, width):
    """Scan public addresses by shifts and conditional polynomial reduction."""
    for j in range(width):
        if tag == start:
            return j
        start <<= 1
        if start >> field.degree:
            start ^= field.modulus
    return None


def physical():
    field = Field(23)
    order = field.order
    assert order == 47*178481 and all(fmpz(p).is_prime() for p in (47, 178481))
    assert field.modulus == 2**23+33 and field.generator() == 2
    assert order**2+order < 2**46
    c = (-6*pow(24, -1, order)) % order
    assert c == 6_291_455
    stats = Counter()
    for bits in (10, 17):
        choices = 2**bits
        modulus = 16*choices
        # Stand-ins for the common Euler index and a step already divided by 24.
        # Test the actual field, alignment, residues and arm endpoint geometry.
        origin = c+order*(2+2**90)
        step = order*2**39*35*(1+order*2**57)
        assert origin % 4 == 1 and (24*origin+7) % order == 1
        gap = step*modulus
        root = phase(field, gap)
        assert field.power(root, gap//order) == 2
        for i, width in enumerate(WIDTHS[:10]):
            for r in (i*choices, (i+1)*choices-1):
                start = origin+r*step
                assert 0 < start < gap
                initial = field.power(root, start//order)
                for j in (0, width-1):
                    degree = start+j*gap
                    assert degree % order == c
                    tag = field.mul(initial, field.power(2, j))
                    for a in (0, c+1, degree//3, degree):
                        left, right = exponents(a, degree-a, c, order)
                        assert field.mul(field.power(root, left), field.power(root, right)) == tag
                        stats["field products"] += 1
                    wrong = field.mul(field.power(root, origin//order), field.power(2, j))
                    stats["wrong origin"] += tag != wrong
        # Leaving a factor of 47 in the quotient aliases positions 0 and 178481.
        assert field.power(root, 47*(gap//order)*178481) == 1
        assert 178481 < WIDTHS[0]
        stats["bad slopes"] += 1
    assert stats["wrong origin"]
    print("physical arithmetic", dict(stats))


def weighted_series(limit, step, c, field):
    """Multiply the two sparse unary factors and expand a single binary denominator."""
    order = field.order
    root = phase(field, step)
    phases = [field.power(root, j) for j in range(order)]
    second = [v*(v+1)//2 for v in range(isqrt(2*limit)+1)]
    ordinary = [0]*(limit+1)
    tagged = ordinary.copy()
    wrong = ordinary.copy()
    for u in range(-isqrt(limit), isqrt(limit)+1):
        a = 2*u*(3*u-1)
        if a > limit:
            continue
        left = phases[exponents(a, 0, c, order)[0]]
        for b in second:
            degree = a+b
            if degree > limit:
                break
            right = phases[(b//order) % order]
            ordinary[degree] ^= 1
            tagged[degree] ^= field.mul(left, right)
            wrong[degree] ^= field.mul(phases[(a//order) % order], right)
    for tape in (ordinary, tagged, wrong):
        for degree in range(step, limit+1):
            tape[degree] ^= tape[degree-step]
    return ordinary, tagged, wrong


def toy():
    field = Field(3)
    assert field.generator() == 2
    stats = Counter()
    for a, b in product(range(49), repeat=2):
        c = (a+b) % 7
        left, right = exponents(a, b, c, 7)
        assert (left+right) % 7 == (a+b)//7 % 7
        stats["carry cases"] += 1
    for delta in (1, 8, 15):
        step = 28*delta
        gap = 8*step
        root = phase(field, gap)
        limit = 5+28*(3*delta-1)+25*step
        ordinary, tags, wrong = weighted_series(limit, gap, 5, field)
        counts = positive(24*limit+7)
        for anchor in range(3*delta):
            rows = []
            for r in range(6):
                width = 4 >> (r//2)
                start = 5+28*anchor+r*step
                assert start < gap and start % 7 == 5
                initial = field.power(root, start//7)
                mask = expected = 0
                for j in range(width):
                    degree = start+j*gap
                    label = 24*degree+7
                    mark = counts[label] % 2
                    prime = int(fmpz(label).is_prime())
                    assert prime <= mark
                    stats["extra marks"] += mark-prime
                    stats["multiple representations"] += counts[label] > 1
                    if mark:
                        mask |= 1 << j
                        expected ^= field.power(root, degree//7)
                    assert ordinary[degree] == mask.bit_count() % 2
                    assert tags[degree] == expected
                    stats["prefixes"] += 1
                    stats["wrong carry"] += wrong[degree] != expected
                rows.append((start, width, mask, initial))
            for selected in product((0, 1), (2, 3), (4, 5)):
                stats["paths"] += 1
                for r in selected:
                    start, width, mask, initial = rows[r]
                    endpoint = start+(width-1)*gap
                    if not ordinary[endpoint]:
                        continue
                    pick = decode(field, initial, tags[endpoint], width)
                    if mask.bit_count() == 1:
                        assert pick == mask.bit_length()-1
                        stats["singletons"] += 1
                    else:
                        stats["odd collisions"] += pick is None or not (mask >> pick & 1)
                    if pick is not None:
                        verified = bool(fmpz(24*(start+pick*gap)+7).is_prime())
                        stats["prime proposals"] += verified
                        stats["composite proposals"] += not verified
                    break
                else:
                    stats["all even"] += 1
    assert all(stats[key] for key in ("singletons", "odd collisions", "wrong carry",
                                      "all even", "multiple representations", "extra marks"))
    print("toy", dict(stats))


def stopping():
    widths = WIDTHS[:10]
    tails = [prod(1-b*U/L for b in widths[i+1:]) for i in range(10)]
    assert min(tails) > F(".53")
    for z in range(17):
        bad = z > 1 and z % 2
        assert (z % 2) - z*(2-z) >= 4*bad
    stats = Counter()
    field = Field(3)
    for masks in product(range(16), range(4), range(2)):
        counts = [mask.bit_count() for mask in masks]
        winner = next((i for i, z in enumerate(counts) if z % 2), None)
        actual = False
        if winner is not None:
            mask = masks[winner]
            width = 4 >> winner
            tag = 0
            for j in range(width):
                if mask >> j & 1:
                    tag ^= field.power(2, j)
            pick = decode(field, 1, tag, width)
            actual = pick is not None and bool(mask >> pick & 1)
            if counts[winner] == 1:
                assert actual
            stats["unrecovered"] += not actual
        slack = sum(tails[i]*(z % 2-z*(2-z)) for i, z in enumerate(counts))
        assert actual >= int(winner is not None)-slack
        stats["stops"] += 1
    assert stats["unrecovered"]
    print("stopping", dict(stats), "minimum tail", float(min(tails)))


def budget():
    for bits, floor in ((10, ".50365900"), (17, ".51135841")):
        capacity_bits = bits+26
        slope_bits = K_BITS-capacity_bits-23
        assert gcd(2**23-1, 2**(bits+4)) == 1
        assert 30-(slope_bits-(K_BITS-400)) <= -304
        assert F(1, 2**304) < (U/L)**2*F(1, 2**180)
        bound = nested(bits, False, 10, disjoint=True)
        assert bound > F(floor)
        packed = (K_BITS+slope_bits+10*bits+7)//8
        print("origin bits, packed bytes, floor", bits, packed, float(bound))
    widths = WIDTHS[:10]
    visits = [sum(widths[:i+1])+b for i, b in enumerate(widths)]
    assert set(visits) == {2**23}
    for terms in (max(visits), max(n+22*b for n, b in zip(visits, widths))):
        remaining = (365-75)*86400-10800-2*546_863_877*F(".0066899224")-F(terms, 1000)
        slow = remaining-80-2*761_534_917*F(".001")
        print("term charges, reader seconds", terms, int(slow), int(remaining-16))


if __name__ == "__main__":
    physical()
    toy()
    stopping()
    budget()
