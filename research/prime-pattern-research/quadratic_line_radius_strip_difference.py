"""Finite differences of signed quadratic addresses and one-scalar checks."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import isqrt
from random import Random

from quadratic_line_radius_bilateral import positive_parity
from quadratic_line_radius_rotation import reference


def address(y, wheel):
    return ((wheel*y)**2-1)//8


def signed(start, period):
    return (1+2*start+period) % (2*period)-period


def generate(start, step, period, wheel, n):
    """Stream one address using the wrap and no-wrap differences."""
    y = signed(start, period)
    t = address(y, wheel)
    steps = step, step-period
    square = wheel**2
    jump = [square*s*(y+s)//2 for s in steps]
    change = [(square*s*steps[0], square*s*steps[1]) for s in steps]
    for _ in range(n):
        yield t
        choice = int(y+2*step >= period)
        y += 2*steps[choice]
        t += jump[choice]
        inc0, inc1 = change[choice]
        jump[0] += inc0
        jump[1] += inc1


def pascal(bits, size):
    """Coefficients of f(1+t), packed least-significant coefficient first."""
    shift = 1
    while shift < size:
        lower = ((1 << size)-1)//((1 << shift)+1)
        bits ^= (bits >> shift) & lower
        shift *= 2
    return bits


def mask(indices):
    value = 0
    for j in indices:
        value ^= 1 << j
    return value


def initial_zeros(bits, limit):
    return (bits & -bits).bit_length()-1 if bits else limit


def even_orders():
    stats = Counter()
    for m in range(3, 9):
        period = 3*2**m
        cutoff = 2**(m-1)
        for step in (1, 3, 5, 2**m-1):
            for a in range(cutoff):
                j = ((1+2*a)*pow(step, -1, 2**m) % 2**m-1)//2
                for wheel in (1, 7):
                    values = list(generate(a, step, period, wheel, cutoff))
                    assert values == [address(signed(a+i*step, period), wheel)
                                      for i in range(cutoff)]
                    stats["checked recurrence positions"] += cutoff
                    for r in range(1, m):
                        n = 1 << r
                        packed = mask(i % cutoff for i in values[:n])
                        order = initial_zeros(pascal(packed, cutoff), cutoff)
                        center = (j+n//2) % cutoff
                        predicted = n//2-1+(center & -center) if center else cutoff
                        assert order == predicted, (m, a, step, wheel, n, order, predicted)
                        stats["orders"] += 1
                        stats["centered"] += not center
                        stats["minimum"] += order == n//2
    print("Even periods", dict(stats))


def reverse_bits(bits, size):
    return int(format(bits, f"0{size}b")[::-1], 2)


def actual():
    points = cache(positive_parity)
    rng = Random(230021)
    total = Counter()
    for exponent in range(9, 18, 2):
        x = 1 << exponent
        size = x//8
        table = reference(x, 8)
        section = mask(j for j, bit in enumerate(table) if bit)
        transformed = pascal(section, size)
        assert pascal(transformed, size) == section
        backward = reverse_bits(transformed, size)
        radius = isqrt(x-2)
        odd = radius+1+radius % 2
        even = 16*(radius//16+1)
        stats = Counter()
        for period in (odd, even):
            for n in (4, 8):
                for copies in (1, 2):
                    for draw in range(16):
                        a = rng.randrange(period)
                        step = rng.randrange(period) if period == odd else 2*rng.randrange(period//2)+1
                        for_shift = rng.randrange(period)
                        if draw == 0 and period == odd:
                            step = 0
                        if draw == 1:
                            for_shift = 0
                        raw = direct = wrong = 0
                        slots = []
                        for v in range(copies):
                            start = (a+for_shift*v) % period
                            for h, t in enumerate(generate(start, step, period, 1, n)):
                                y = signed(start+step*h, period)
                                assert t == address(y, 1)
                                if t < size:
                                    value = (x-1)**2-x*y*y
                                    assert value > 0 and points(value) == table[size-1-t]
                                    direct ^= points(value)
                                    raw ^= 1 << t
                                    slots.append(t)
                                unwrapped = address(signed(start, period)+2*h*step, 1)
                                if unwrapped < size:
                                    wrong ^= table[size-1-unwrapped]
                                stats["slots"] += 1
                        changed = pascal(raw, size)
                        assert pascal(changed, size) == raw
                        assert (changed & backward).bit_count() % 2 == direct
                        stats["queries"] += 1
                        stats["positive"] += direct
                        stats["wrong without wrap"] += direct != wrong
                        stats["repetition"] += len(slots) != len(set(slots))
                        stats["raw support"] += raw.bit_count()
                        stats["Pascal support"] += changed.bit_count()
                        stats["overlap"] += (changed & backward).bit_count()
                        if period == odd and len(slots) == n and copies == 1:
                            stats["odd shorter"] += initial_zeros(changed, size) < n//2
        print("Exponent, section support before/after, mask before/after, overlap",
              exponent, section.bit_count(), transformed.bit_count(),
              stats["raw support"], stats["Pascal support"], stats["overlap"])
        total.update(stats)
    assert total["wrong without wrap"] and total["odd shorter"] and total["repetition"]
    print("Signed controls", dict(total), "distinct point checks", points.cache_info().currsize)


def scale():
    slots = 2**22+sum(2**r for r in range(16, 22))
    assert slots == 2**23-2**16
    # All endpoint terms here use small powers. The period exceeds 2^82,292,758.
    assert 80_000_128+36_001 < 82_292_758
    assert 2*1_000_000**2//80_000_000 == 25_000 > 36_000*F(".693148")
    assert F(slots**2, 2)*(F(1, 2**128)+F(2, 2**256))+F(slots, 2**149) < F(1, 2**82)
    assert 8*320*10**9*365*86400 < 2**67
    print("Planned slots, Pascal support bits lower, listing years exponent lower",
          slots, 39_000_000, 39_000_000-67)


if __name__ == "__main__":
    scale()
    even_orders()
    actual()
