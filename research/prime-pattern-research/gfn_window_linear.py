"""Joint carry projections in the dyadic GFN ring. Exact controls and margins."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb

from flint import arb, ctx
import numpy as np

from gfn_uncarried_windows import folded, value


def numerators(word, base, k, axis):
    """Numerators of real carries over the common denominator B^n+1."""
    n = len(word)
    size = base**n+1
    powers = word
    for _ in range(k):
        powers = folded(powers, powers)
    powers[axis] -= 1
    top = value(powers, base)
    prev = -top
    row = []
    for x in powers:
        prev, remainder = divmod(size*x+prev, base)
        assert not remainder
        row.append(prev)
    assert row[-1] == top
    return row, powers


def small():
    counts = Counter()
    for n in (2, 4):
        for base in (4, 8, 10):
            size = base**n+1
            words = [[base//2]*n, [base-1]*n, list(range(n)), [1]+[0]*(n-1)]
            for word in words:
                for k in (1, n.bit_length(), n.bit_length()+2):
                    for axis in range(n):
                        nums, powers = numerators(word, base, k, axis)
                        zero = powers[0] == 0 and not any(powers[1:])
                        for a in product((-1, 0, 1), repeat=n):
                            if not any(a):
                                continue
                            op = [a[0], *(-d for d in reversed(a[1:]))]
                            assert 0 < abs(value(op, base)) < size
                            dot = sum(x*y for x, y in zip(a, nums, strict=True))
                            assert folded(op, nums)[0] == dot
                            counts["combinations"] += 1
                            counts["zero products"] += zero
                            counts["small combinations"] += abs(dot) <= size*(size-1)
                            if word == [base//2]*n and k == n.bit_length()+2:
                                assert abs(dot) > size*(size-1)
                                counts["deep constant"] += 1
                        if len(set(word)) == 1 and k >= n.bit_length():
                            mid = n//2
                            assert base*nums[mid]-nums[mid-1] == -size*int(axis == mid)
                            counts["radix edge"] += 1
            for a in product(range(1-base, base), repeat=n):
                result = value(a, base)
                assert (result % size == 0) == (not any(a))
                counts["full box"] += 1
    print("Exact linear controls", dict(counts))


def conjugate(row):
    return [row[0], *(-x for x in reversed(row[1:]))]


def rotate(row):
    return [-row[-1], *row[:-1]]


def reversal():
    counts = Counter()
    base = 4
    for n in (2, 4):
        size = base**n+1
        multipliers = []
        skew = []
        for row in product(range(-base, base+1), repeat=n):
            if not any(row):
                continue
            # Clear the real denominator by multiplying by the conjugate of B-T.
            v = folded(row, [base]+[0]*(n-2)+[1])
            special = all(x == -y for x, y in zip(v, conjugate(v), strict=True))
            if special:
                assert value(row, base) % size == 0
                assert max(map(abs, row)) == base
                counts["skew quotients"] += 1
            multipliers.append(v)
            skew.append(special)
        matrix = np.array(multipliers, dtype=np.int64)
        skew = np.array(skew)
        for row in product(range(base+1), *([range(base)]*(n-1))):
            if not any(row):
                counts["zero omitted"] += 1
                continue
            x = list(row)
            indices = [i for i, d in enumerate(x) if d]
            section = x[indices[0]:indices[-1]+1]
            palindrome = section == section[::-1]
            rev = conjugate(x)
            matches = []
            for r in range(2*n):
                if x == rev:
                    matches.append(r)
                rev = rotate(rev)
            assert matches == ([indices[0]+indices[-1]] if palindrome else [])
            counts["words"] += 1
            counts["palindromes"] += palindrome
            power = x
            for _ in range(3):
                power = folded(power, power)
            # Test whether V times X^8 has zero real part in every embedding.
            assert 2*n*base*(base+1)*sum(x)**8 < 1 << 63
            transform = np.array([folded([int(i == j) for j in range(n)], power)
                                  for i in range(n)], dtype=np.int64)
            products = matrix @ transform
            zero = (products[:, 0] == 0) & np.all(products[:, 1:] == products[:, :0:-1], axis=1)
            expected = palindrome & skew
            assert not np.any(expected & ~zero)
            counts["pairs"] += len(zero)
            counts["classified"] += int(expected.sum())
            counts["extra at D=8"] += int((zero & ~expected).sum())
    print("Reversal and cancellation", dict(counts))


def code_check():
    """Enumerate small translated cubes with both even and odd differences."""
    n, base = 64, 128
    z = arb.pi()/n
    points = set()
    shifts = []
    for j in range(1, 5):
        coeff = [0]*n
        for i in range(j+1):
            index = (i+j*(n//2)) % (2*n)
            coeff[index % n] += (-1)**(i+index//n)*comb(j, i)
        assert sum(map(abs, coeff)) == 1 << j
        re = sum(d*(z*i).cos() for i, d in enumerate(coeff))
        im = sum(d*(z*i).sin() for i, d in enumerate(coeff))
        length = (2*(z/2).sin())**j
        assert re.overlaps(length*(j*z/2).cos()) and im.overlaps(length*(j*z/2).sin())
        shifts.append(coeff)
    for digits in product(range(4), repeat=4):
        row = tuple(sum(h*d for h, d in zip(digits, col, strict=True)) for col in zip(*shifts))
        assert row not in points
        points.add(row)
    widths = [max(col)-min(col) for col in zip(*points)]
    assert sum(widths) <= sum(3*(1 << j) for j in range(1, 5))
    assert all(w < base for w in widths)
    print("Small translations, total range", len(points), sum(widths))


def margins():
    n, b = 1 << 23, 1 << 39
    # Contrast the norm bound on the first coefficient and all remaining terms.
    assert 8**50*1087**100*8 < 3155**100
    assert 32+550 < 3*n//100
    assert 2**160*203*100*n < 1 << 201
    assert (1 << 42)*n*n*17*(1 << 62) < 1 << 160
    assert 63*n+40*n < 1 << 30
    assert 2*arb((n << 40)*((1 << 40)+1)).log() < 145
    # Full target-height weights, including their conjugate denominator.
    assert 2*(40*n+1+23+41)*arb(2).log() < 1 << 29
    assert (40*n+1+23+41)*n < 1 << 52
    for k, height in ((201, 31), (205, 52)):
        loss = (1 << 42)*n*n*17*(k+2)*(1 << 30)*(1 << height)
        assert 10*n*loss < 9*(1 << k)
        assert (1 << k)//n-loss > 1 << 55
    assert 2**(-22) < 2*(arb.pi()/(2*n)).sin() < 2**(-21)
    density = arb(0)
    minimum = 1000
    for k in range(23, 201):
        first = (k-18+20)//21
        width = 0
        bits = 0
        for j in range(first, first+22):
            used = min(19, 37-j)
            bits += used
            width += ((1 << used)-1) << j
        assert bits >= 340 and width*2 <= 7*b
        assert k+19-21*first <= 37
        assert k-64-22*(first+21) >= -537
        assert 30*arb.pi()/(2*n) < arb(".000006")
        density += (arb(width)/b).exp()/(1 << bits)
        minimum = min(minimum, bits)
    # A nonzero signed tap list can be represented in at most eight symbols.
    filters = sum((2*n)**r for r in range(1, 9))
    assert filters < 2*(2*n)**8
    rotations = 2*n
    phase = 2*rotations*filters*density
    spectral = 2*rotations*(n//2)*4*(-2*n*arb(".0025")**2).exp()
    exceptional_word = rotations/arb(b)**n
    risk = phase+spectral+exceptional_word
    assert risk < arb(1)/(1 << 100)
    print("Minimum message bits, spectral, phase and combined risk in units of 2^-100",
          minimum, *(float(x*(1 << 100)) for x in (spectral, phase, risk)))
    # Prices for one early terminal prediction and its most generous cutoff.
    for k in (23, 200):
        seconds = k*1_578_477*Fraction(6313053088, 10**12)
        print("Free squares, aggregate T4 days, percent of published budget",
              k, float(seconds/86400), float(seconds/31557600*100/Fraction("112541.954")))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    with ctx.workprec(160):
        margins()
        code_check()
        small()
        reversal()
