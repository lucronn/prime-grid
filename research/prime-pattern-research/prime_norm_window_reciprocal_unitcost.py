"""Count three-field 16M squares and reprice the aligned candidate schedule."""

from dataclasses import dataclass
from math import ceil

from prime_norm_window_reciprocal_aligned import Calendar, M, N_UNIT, OLD, R_UNIT, W, early
from prime_norm_window_reciprocal_sixteenjitter import GROUP, M as OLD_M


PAD = W*W
ROWS = M//W
STRIPS = (32, 64, 128, 256)
# The initial inverse octet loads from the slab straight into registers.
# One fence after that octet, four across binary exchanges, two at output.
INVERSE_FENCES = 1+4+2
COLUMN_FENCES = 3*INVERSE_FENCES+3


@dataclass(frozen=True)
class Arithmetic:
    products: int
    adds: int
    roots: int

    def __add__(self, other):
        return Arithmetic(self.products+other.products, self.adds+other.adds, self.roots+other.roots)

    def __rmul__(self, count):
        return Arithmetic(count*self.products, count*self.adds, count*self.roots)


@dataclass(frozen=True)
class Square:
    transform: Arithmetic
    lifts: int
    taps: int
    logical: int

    @property
    def reconstructed(self):
        return self.transform + self.lifts*Arithmetic(5, 2, 0)

    @property
    def with_roots(self):
        return self.logical + 4*self.transform.roots


def transforms():
    """Entry, height square and exit for one field, plus a single repeated exit."""
    octet = Arithmetic(4, 26, 1)
    rotation = Arithmetic(1, 0, 1)
    rotations = sum(7 for step in (1, 8) for d in range(64) if d-d%step)
    binary = 3*64*octet + rotations*rotation
    fixed = 8*binary + 511*7*rotation
    inverse = fixed + 512*octet
    entry = fixed + 512*Arithmetic(4, 16, 1)
    # sharedField takes one quarter root outside its loop over eight octets.
    shared = fixed + 512*Arithmetic(4, 16, 0) + 64*Arithmetic(0, 0, 1)
    twisted = Arithmetic(2+8+4+4, 24, 4)
    height = fixed + 512*twisted + 6*Arithmetic(1, 0, 2)
    # Replace both innermost octets by a single cyclic square.
    center = Arithmetic(11, 50, 0)
    both = 2*height + 512*(center + (-2)*octet)
    separate_field = W*(entry+both+inverse)
    shared_field = W*(shared+both+inverse)
    assert binary == Arithmetic(1601, 4992, 1025)
    assert inverse == Arithmetic(18_433, 53_248, 12_289)
    assert separate_field == Arithmetic(367_067_136, 838_860_800, 209_829_888)
    assert shared_field == Arithmetic(367_067_136, 838_860_800, 207_994_880)
    return 3*separate_field, 3*shared_field, 3*inverse


def staged(m, transform, *, shared, top):
    n = 2*m+top
    groups = ceil(m/GROUP)
    padding = PAD-(2*n-1)
    # Clip each readWindow interval at both ends, including the partial tile.
    lifts = top
    pairs = 0
    for start in range(0, m, GROUP):
        end = min(m, start+GROUP)
        lifts += sum(end-max(0, start-halo) for halo in (13, 5, 5, 13))
        pairs += end-max(0, start-3)
    lifts += 2*(13+5)
    pairs += 13
    assert lifts == 4*m+36*groups+top and pairs == m+3*groups+10
    taps = 18*pairs + 12*9 + top*27
    digit_bytes = 8*n*(2 if shared else 4)
    table_bytes = 2*groups*34*4 + top*4
    edges = 2*23*32
    logical = 60*PAD + digit_bytes + 12*(lifts+padding) + table_bytes + edges
    return Square(transform, lifts, taps, logical)


def fused(strip, shared, inverse):
    assert strip in STRIPS and W%strip == 0 and GROUP%strip == 0
    groups = W//strip
    extra = 13*groups
    visits = ROWS*groups
    lifts = visits*sum(4 if offset >= -5 else 2 for offset in range(-13, strip))
    pairs = visits*sum(offset >= -3 for offset in range(-13, strip)) + 10
    assert lifts == 4*M+36*visits and pairs == M+3*visits+10
    taps = 18*pairs + 12*9
    table_bytes = 8*visits*(2+strip//8)
    edges = 2*(10+20)*32
    logical = 48*PAD + 16*N_UNIT + 12*W*extra + table_bytes + edges
    barriers = (strip+13)*COLUMN_FENCES+strip
    print("strip, groups, repeated columns, fences/group, metadata bytes",
          strip, groups, extra, barriers, table_bytes)
    return Square(shared + extra*inverse, lifts, taps, logical)


def compare():
    assert W == 4096 and ROWS == 1014 and N_UNIT == 2*M and M == W*ROWS
    assert OLD == 40*OLD_M+4 and R_UNIT == 40*M and GROUP == 256
    separate, shared, inverse = transforms()
    old = staged(OLD_M, separate, shared=False, top=1)
    common = staged(OLD_M, shared, shared=True, top=1)
    unit = staged(M, shared, shared=True, top=0)
    assert old.logical == 1_485_134_884 and old.with_roots == 4_003_093_540
    assert old.logical-common.logical == 16*(2*OLD_M+1)
    assert separate.roots-shared.roots == 3*W*(512-64)
    assert unit.logical-common.logical == 31_992 and unit.lifts-common.lifts == 3843
    paths = {"separate": old, "shared": common, "staged": unit}
    for strip in STRIPS:
        paths[strip] = fused(strip, shared, inverse)
    assert paths[256].lifts == unit.lifts and paths[256].taps == unit.taps
    print("path, products, add/sub, roots, lifts, taps, through Garner products and add/sub, bytes, with roots")
    for name, plan in paths.items():
        transform = plan.transform
        result = plan.reconstructed
        print(name, transform.products, transform.adds, transform.roots, plan.lifts, plan.taps,
              result.products, result.adds, plan.logical, plan.with_roots)
    print("path, logical saving, saving including roots, product increase through Garner")
    for strip in STRIPS:
        plan = paths[strip]
        print(strip, f"{1-plan.logical/unit.logical:.5%}", f"{1-plan.with_roots/unit.with_roots:.5%}",
              f"{plan.reconstructed.products/unit.reconstructed.products-1:.5%}")


def prices():
    old = Calendar(OLD)
    unit = Calendar(R_UNIT)
    days = early.QUARTIC
    baseline, attempts = old.threshold(days)
    passing, launches = unit.threshold(days)
    assert old.days(baseline) == (days, attempts)
    assert unit.days(passing) == (days, launches)
    print("reference days, old ticks and launches, aligned ticks and launches, required saving",
          days, baseline, attempts, passing, launches, f"{1-passing/baseline:.6%}")
    print("hypothetical price %, ms, aligned days, years, launches, saving vs old, ratio")
    for percent in (101, 100, 99, 97, 95):
        ticks = (baseline*percent+99)//100
        elapsed, count = unit.days(ticks)
        print(percent, f"{ticks/early.MS:.7f}", elapsed, f"{elapsed/365.25:.2f}", count,
              f"{1-elapsed/days:.6%}", f"{days/elapsed:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for the count and calendar checks")
    compare()
    prices()
