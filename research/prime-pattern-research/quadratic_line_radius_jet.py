"""Hasse filtering, packed radius bins and odd traces on actual theta inputs."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from math import isqrt
from operator import xor

import numpy as np
from flint import ctx

from quadratic_line_cartier import ideal_points
from quadratic_line_radius import H, K_BITS, dyadic_high_words
from quadratic_line_radius_code import Decoder
from theta_decode import Field


def subset_transform(values, upper=False):
    """In characteristic two, either subset zeta transform is its own inverse."""
    result = values.copy()
    step = 1
    while step < len(values):
        pairs = result.reshape(-1, 2, step)
        if upper:
            pairs[:, 0] ^= pairs[:, 1]
        else:
            pairs[:, 1] ^= pairs[:, 0]
        step *= 2
    return result


def hasse_word(section, u, tags, stats):
    m = u*u
    length = 1 << ((len(section)-1)//m).bit_length()
    # Trace commutes with every linear output coefficient. First apply it
    # to the monomials, then collect the low digits of the original exponent.
    positions = np.flatnonzero(section[::m])*m
    traced = np.zeros(length, dtype=np.uint8)
    traced[positions % length] = 1
    jet = subset_transform(traced, upper=True)
    squares = np.arange(1, 2*len(tags), 2)**2
    weights = np.zeros(length, dtype=np.uint32)
    weights[m*squares % length] = tags
    coefficients = subset_transform(weights)
    terms = jet*coefficients
    result = int(np.bitwise_xor.reduce(terms))
    stats["jet cells"] += length
    stats["half jet errors"] += result != int(np.bitwise_xor.reduce(terms[:length//2]))
    weights.fill(0)
    weights[squares] = tags
    wrong = np.bitwise_xor.reduce(jet*subset_transform(weights))
    stats["missing multiplier errors"] += result != int(wrong)
    return result


def literal_trace(field, period, records):
    """Apply the root sum independently in each of the 32 binary channels."""
    assert field.order % period == 0
    root = field.generator(period) if period > 1 else 1
    folded = [0]*period
    for exponent, weight in records:
        folded[exponent % period] ^= weight
    powers = [field.power(root, i) for i in range(period)]
    result = 0
    for bit in range(32):
        live = [i for i, weight in enumerate(folded) if weight >> bit & 1]
        value = reduce(xor, (powers[i*j % period] for j in range(period) for i in live), 0)
        assert value in (0, 1)
        result |= value << bit
    return result


def fixed_period(roots, u, tags, period):
    folded = set()
    for v in roots:
        folded.symmetric_difference_update({((v-1)//2) % period})
    return reduce(xor, (tag for i, tag in enumerate(tags)
                        if ((u*(2*i+1)-1)//2) % period in folded), 0)


def trace_checks(width, wheel, section, decoder, field, stats):
    top = len(section)-1
    limit = isqrt(top)
    roots = [v for v in range(1, limit+1, 2) if section[v*v]]
    stats["odd root inputs"] += (limit+1)//2
    stats["odd root ones"] += len(roots)
    period = (1 << ((limit+1)//2).bit_length())-1
    for u in range(1, min(limit, 11)+1, 2):
        tags = decoder.tags[:(limit//u+1)//2]
        support = []
        for i in range(len(tags)):
            v = u*(2*i+1)
            label = (width-1)**2-width*(wheel*v)**2
            flag = sum(y % 2 for _, y in ideal_points(label)) % 2
            assert flag == section[v*v]
            if flag:
                support.append(i)
            stats["labels"] += 1
        word = decoder.encode(support)
        assert hasse_word(section, u, tags, stats) == word
        assert fixed_period(roots, u, tags, period) == word
        stats["short cycle errors"] += fixed_period(roots, u, tags, 7) != word
        # On arbitrary miniature batches the slope can be computed per draw.
        # The separate interval test below derives it before the draw.
        records = [(v, tags[v//u//2]) for v in roots if v//u < 2*len(tags)]
        assert reduce(xor, (w for v, w in records if v % u == 0), 0) == word
        if field.order % u == 0:
            assert literal_trace(field, u, records) == word
            stats["literal root traces"] += 1
        if field.order % (u*u) == 0:
            length = 1 << (top//(u*u)).bit_length()
            square_weights = {u*u*(2*i+1)**2 % length: tag for i, tag in enumerate(tags)}
            records = [(int(j), square_weights.get(int(j) % length, 0))
                       for j in np.flatnonzero(section)]
            assert literal_trace(field, u*u, records) == word
            stats["literal square traces"] += 1
        if u % 7 == 0:
            # A phase on v² of order seven would be constant at these hits.
            small = Field(3)
            singular = reduce(xor, (small.power(2, (2*i+1)**2) for i in support), 0)
            assert all(small.power(x, u*u) != 2 for x in range(8))
            stats["singular phase inputs"] += 1
            stats["singular phase errors"] += singular != len(support) % 2
        stats["batches"] += 1
        stats["nonzero words"] += bool(word)


def interval_checks(k, width, wheel, section, decoder, stats):
    top = len(section)-1
    for r in range(1, k):
        n = 1 << r
        cap = 4*n*n
        denom = cap*wheel**2
        first = isqrt(width//denom)+1
        last = min(isqrt(top//(2*n-1)**2), isqrt(((cap+139)*width-1)//(cap*denom)))
        multipliers = range(first | 1, last+1, 2)
        if not multipliers:
            continue
        # Here M=width/denom. All ranges and interval boundaries are exact.
        records = []
        square_inputs = []
        for j in range(1, top+1, 8):
            t = isqrt(j*denom//width)
            if t % 2 == 0:
                continue
            diff = j*denom-width*t*t
            if cap*diff >= 139*width*t*t:
                continue
            slot = cap*diff//(8*width*t*t)
            assert 0 <= slot < 18
            tag = decoder.tags[t//2]
            records.append((19*j+slot, j, t, tag if section[j] else 0))
            v = isqrt(j)
            if v*v == j and section[j]:
                square_inputs.append((v, tag))
        stats["packed records"] += len(records)
        for u in multipliers:
            m = u*u
            slot = cap*(m*denom-width)//(8*width)
            selected = [(j, t) for exponent, j, t, _ in records
                        if (exponent-slot) % (19*m) == 0]
            assert selected == [(m*t*t, t) for t in range(1, 2*n, 2)]
            truth = decoder.encode(i for i in range(n) if section[m*(2*i+1)**2])
            packed = reduce(xor, (w for e, _, _, w in records if (e-slot) % (19*m) == 0), 0)
            square = reduce(xor, (w for v, w in square_inputs if v % u == 0), 0)
            assert packed == square == truth
            merged = reduce(xor, (w for _, j, _, w in records if j % m == 0), 0)
            stats["merged bin errors"] += merged != truth
            stats["dropped shift errors"] += packed != reduce(
                xor, (w for e, _, _, w in records if e % (19*m) == 0), 0)
            stats["packed batches"] += 1
            stats["packed labels"] += n
        stats["shared intervals"] += 1
        stats["multi-seed intervals"] += len(multipliers) > 1


def target_bounds():
    bits = K_BITS-H-36
    upper = 82_292_746
    cap = 2**28
    # Outward endpoints from the complete high-word calculation.
    lo, hi = Fraction("138.87648354"), Fraction("138.87648356")
    assert hi < 139 < 18*8
    assert lo*(2**14-1)**2 > 17*8*(cap+hi)
    assert Fraction(upper, 522)-(upper-bits)-1600 > 156_000
    assert 1044 < 1600*Fraction(69, 100)
    exponent = 82_292_768
    assert 2*K_BITS+1-2*(H-1) < 2*exponent
    assert exponent % 32 == 0 and exponent//32 < 2**22
    assert 8*320*10**9*365*86400 < 2**67
    print("Rankin log2 ceiling per multiplier", float(upper-bits+1600-Fraction(upper, 522)))
    print("Fixed cycle degree, live packet log2 floor", exponent//32, exponent-23)


def main():
    ctx.threads = 1
    decoder = Decoder(8192)
    field = Field(12)
    stats = Counter()
    for k in range(4, 10):
        width = 2*4**k
        hist = dyadic_high_words(k, stats)
        for wheel in (1, 7):
            section = (hist[:width-1:wheel**2] % 2).astype(np.uint8)
            assert len(section) == (width-2)//wheel**2+1 and not section[0]
            stats["shared cells"] += len(section)-1
            trace_checks(width, wheel, section, decoder, field, stats)
            interval_checks(k, width, wheel, section, decoder, stats)
    print("Trace controls", dict(stats))
    assert stats["labels"] == 1528 and stats["batches"] == 65
    for key in ("half jet errors", "missing multiplier errors", "short cycle errors",
                "merged bin errors", "dropped shift errors", "singular phase errors"):
        assert stats[key], key
    target_bounds()


if __name__ == "__main__":
    main()
