"""Directed pricing for binary pooling with fixed-length centered tilted rows."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair import GAMMA, INERT, K, LOSS, ODD_TAIL, SCALE
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular import cumulative
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied import power_bound
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import ceiling, up

D_BITS = 111490646
AREA = F(20928507, 33554432)
ORDINARY = F(6745555, 10**11)
IDEAL = F(354, 10**8)


@dataclass(frozen=True)
class Wheel:
    bound_bits: int
    count: int
    size_upper: int
    split: int

    @property
    def level(self):
        return 82820000-(self.size_upper-47693)


def wheels():
    maximum = 1 << 23
    flags = bytearray([1])*(maximum+1)
    for p in range(2, isqrt(maximum)+1):
        if flags[p]:
            flags[p*p::p] = bytes(1+(maximum-p*p)//p)
    split, size, count = SCALE, 47693, 89
    for w in range(16, 24):
        begin = 0 if w == 16 else 1 << (w-1)
        for residue in (1, 7):
            for p in range(begin+residue, 1 << w, 8):
                if p == 1 or not flags[p]:
                    continue
                split = split*(p-1)**2//(p*p)
                count += 1
                if w > 16:
                    size += w
        yield Wheel(w, count, size, split)


def parameters(wheel, width_bits, cofactor):
    n = 1 << width_bits
    density = wheel.split*INERT//SCALE
    low, high = F(density, SCALE), F(density+wheel.count+2, SCALE)
    assert low > F(1, 10)
    common = 9*n/(4*AREA)
    mean = common*(1-F(1, 1 << 128))*(1-F(1, 1 << 256))
    mean /= high*(2*K+1)*F(693147181, 10**9)
    upper = common/(low*(2*K-453)*F(693147180, 10**9))
    assert upper < F(1, 40)
    constant = ODD_TAIL*F(65537, 65536)*SCALE/(GAMMA*(wheel.level-40)*wheel.split)
    pair = 2*constant**2*n*(n-1)+F(1, 1 << 256)
    debit = upper*cofactor+F(1, 1 << 80)
    return int(mean*SCALE)-ceiling(pair), ceiling(debit)


def group_sizes(total, rounds):
    """Water-fill the tested groups and reserve a single untested fallback row."""
    assert 1 <= total <= 1 << rounds
    lengths = []
    remaining = total-1
    for i in range(rounds):
        assigned = min(1 << i, remaining//(rounds-i))
        lengths.append(assigned)
        remaining -= assigned
    assert remaining == 0
    return list(reversed(lengths))


def floor(total, rounds, gain, debit):
    missing = SCALE-gain
    for count in group_sizes(total, rounds):
        even = up(SCALE+power_bound(SCALE-2*gain, count, SCALE, True), 2)
        missing = up(missing*even, SCALE)
    return SCALE-missing-total*debit-LOSS


def price(wheel, width_bits, calls, cofactor):
    gain, debit = parameters(wheel, width_bits, cofactor)
    if gain <= 0:
        return None
    rounds = calls-width_bits
    limit = 1 << rounds
    # Strict increase even after debiting all fresh rows.
    odd_bias = SCALE-2*gain
    worst_step = power_bound(odd_bias, limit//2, SCALE, False)
    other_groups = power_bound(SCALE-gain, limit, SCALE, False)
    assert gain*worst_step*other_groups > SCALE*SCALE*(debit+1000)
    if floor(limit, rounds, gain, debit) < SCALE//2:
        return None
    lo, hi = 1, limit
    while hi-lo > 1:
        mid = (lo+hi)//2
        if floor(mid, rounds, gain, debit) >= SCALE//2:
            hi = mid
        else:
            lo = mid
    before, after = (floor(i, rounds, gain, debit) for i in (lo, hi))
    assert before < SCALE//2 <= after
    return (hi, wheel.count, width_bits, wheel.bound_bits,
            float(F(before, SCALE)), float(F(after, SCALE)), group_sizes(hi, rounds))


def validate(wheel):
    size = wheel.size_upper
    assert size < 8000000 and wheel.level > 75000000
    assert K-size-37-D_BITS > 46000000
    # One extra factor two allowed for the tilted graph.
    error = 18+54+2400+621+2*wheel.level+3*D_BITS//2-2*(K-size-37)
    assert error < -6700
    assert 18+54+1200+1+621+wheel.level+D_BITS//2-(K-size-37) < -27000000


def scan():
    assert F(2*cumulative(12, 16)[-1], 1 << 28) == AREA
    choices = list(wheels())
    for wheel in choices:
        validate(wheel)
        density = wheel.split*INERT//SCALE
        # Even a perfect independent-slot Poisson proxy is unnecessary.
        # Every row is empty with probability at least one minus its mean upper.
        upper = 9*2**17/(4*AREA*F(density, SCALE)*(2*K-453)*F(693147180, 10**9))
        relaxed = 1-(1-upper)**32
        variable = 1-(1-2*upper)**16
        assert 2*upper < F(1, 30) and relaxed <= variable < F(1, 2)
        print("Wheel", wheel.bound_bits, wheel.count, wheel.size_upper, wheel.level,
              float(F(density, SCALE)), "22-bit fixed/variable uppers", float(relaxed), float(variable))
    for cofactor in (ORDINARY, IDEAL):
        for calls in (23, 24):
            winners = []
            for wheel in choices:
                plans = [price(wheel, s, calls, cofactor) for s in range(10, 18)]
                feasible = [plan for plan in plans if plan is not None]
                if feasible:
                    winners.append(min(feasible))
            print("Cofactor", float(cofactor), "calls", calls)
            if winners:
                print("Smallest wheel", winners[0])
                print("Fewest starts", min(winners))
    return choices


if __name__ == "__main__":
    scan()
