"""Depth bins for two freely positioned windows on a signed powering tree."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction
from itertools import combinations, product
from math import isqrt

from gfn_branch_taps import BIT, CUTOFF, HIGH, LOW, ODD, UNIT, axis, splits


L = 1 << 23
W = 1584
T = 4096
S = W+T+3
MAX_DEPTH = 333192839+2*W+T+6
JOBS = (1562424, 1578221)
THRESHOLD = 41
SCALES = (1, 2, 4)


def mask_levels(keys):
    levels = splits(keys, THRESHOLD)
    # A residual carrying one more two reduces the divisor by exactly two.
    levels.append([(d//2, mask) for d, mask in levels[1] if d % 2 == 0])
    return levels


def all_masks(xs, ys):
    left, right = mask_levels(xs), mask_levels(ys)
    masks = [0]*CUTOFF
    visits = 0
    for i in range(3):
        for j in range(3-i):
            for a, x in left[i]:
                for b, y in right[j]:
                    h = a*b
                    if h >= CUTOFF:
                        break
                    cutoff = min(x.bit_length(), y.bit_length())
                    masks[h] |= (x | y) & ((1 << cutoff)-1)
                    visits += 1
    assert max(masks) < UNIT
    return masks, visits


def panel(xs, ys):
    # Exclude the aligned study's strided indices.
    left = [row for i, row in enumerate(xs) if i % 89 == 7 and i % 109]
    right = [row for i, row in enumerate(ys) if i % 83 == 5 and i % 97]
    expected = defaultdict(int)
    counts = Counter()
    for (x, a), (y, b) in product(left, right):
        divisors = {1}
        for p in a+b:
            divisors |= {d*p for d in divisors}
        for h in divisors:
            if h >= CUTOFF:
                continue
            r = x*y//h
            if r % 8 == 0:
                continue
            p = min(p for p in a+b if p != 2 and r % p == 0)
            if p > THRESHOLD:
                expected[h] |= BIT[p]
                counts[r & -r] += 1
    seen, _ = all_masks(left, right)
    assert {h: m for h, m in enumerate(seen) if m} == expected
    assert all(counts[k] for k in SCALES)
    print("Panel, bins, admissible divisors", len(left)*len(right), len(expected), counts)


def cover(xs, ys):
    masks, visits = all_masks(xs, ys)
    small = sum(p <= THRESHOLD for p in ODD)
    peak, h = max((mask.bit_count()+small, h) for h, mask in enumerate(masks))
    # A residual with prime odd part implies h >= LOW/(4*2017).
    start = LOW//(4*2017)
    assert start > CUTOFF
    mid = sum(p <= isqrt(HIGH//CUTOFF) for p in ODD)
    limit = isqrt(HIGH//start)
    near = sum(p <= limit for p in ODD)
    # Use the smallest scaled large prime in this interval, if any.
    large = [p for p in ODD if p > limit]
    far = max(sum(any(a <= k*p and k*p*LOW <= a*HIGH for k in SCALES)
                  for p in large) for q in large for a in (q, 2*q, 4*q))
    print("Mask visits, occupied, worst h, small/medium/far caps", visits,
          sum(map(bool, masks)), h, peak, mid, (near, far, 1))
    # At most one residual with odd part one. Add two for five and one for two.
    initial = max(peak, mid, near+far+1)+3
    # In the small-h mask one appearance of five has already been paid for.
    assert 5 in ODD and THRESHOLD >= 5
    improved = max(peak+2, mid+3, near+far+4)
    return initial, improved


@dataclass(frozen=True)
class Bounds:
    length: int
    depth: int
    width: int
    private: int
    loss: int

    def partition(self, radius, wide):
        length = self.length
        s = self.width+self.private+3
        k = 4*length-1
        a = radius+s
        # Widths in integer starting depths. Maximum separation is one less.
        max_v = self.depth-radius+1-self.width
        early = k-a-s-3
        late = min(k-2*a-3, 3*length-self.loss-a-1)
        if early < 0 or late < 0:
            return None
        span = max(0, max_v-late-early-1)
        b = min(k-2*a-3, (k-a-3)//2)
        if wide:
            # 7^5 > 2^14 and 5^25 > 2^58.
            b = min(b, 14*length//5-self.loss-a-1,
                    2*(58*length//25-self.loss-a-1-s)+1+s)
        else:
            b = min(b, 2*length-self.loss-a-1)
        size = b-s+1
        if size < 1:
            return None
        bins = (span+size-1)//size
        return bins, size, early, late, span


def optimum(bounds, cap, wide):
    best = (Fraction(0), 0)
    n = 0
    limit = 2*bounds.length
    while Fraction(limit, 2+n*cap) > best[0]:
        low, high = 0, limit+1
        while high-low > 1:
            mid = (low+high)//2
            part = bounds.partition(mid, wide)
            if part is not None and part[0] <= n:
                low = mid
            else:
                high = mid
        best = max(best, (Fraction(low, 2+n*cap), low))
        n += 1
        if low == 0 and bounds.partition(1, wide) is None:
            raise ValueError("No feasible radius")
    return best


def check_optimization():
    count = 0
    for length, depth, cap, wide in product((24, 33, 58, 75), (210, 511, 947),
                                           (3, 9, 37), (False, True)):
        bounds = Bounds(length, depth+4*length, 1, 2, 3)
        rows = []
        previous = 0
        for r in range(1, 2*length+1):
            part = bounds.partition(r, wide)
            if part is None:
                continue
            n, size, early, late, span = part
            assert previous <= n
            previous = n
            assert span == bounds.depth-r+1-bounds.width-late-early-1
            assert (n-1)*size < span <= n*size
            assert all((j*size)//size == j and (min(span, (j+1)*size)-1)//size == j
                       for j in range(n))
            rows.append((Fraction(r, 2+cap*n), r))
            count += 1
        assert max(rows) == optimum(bounds, cap, wide)
    print("Small optimizer radius checks", count)


def price(cap, wide):
    bounds = Bounds(L, MAX_DEPTH, W, T, 369)
    rate, r = optimum(bounds, cap, wide)
    n, size, early, late, span = bounds.partition(r, wide)
    a, b = r+S, size-1+S
    assert a+b+max(a, b)+3 <= 4*L-1
    assert 2*max(a, b)+1 <= 4*L-1
    if wide:
        assert a+b+1 <= 14*L//5-369 and a+(size-1)//2+S+1 <= 58*L//25-369
    else:
        assert a+b+1 <= 2*L-369
    print("Wide, cap, radius, bins, size, early, late, span, congestion",
          wide, cap, r, n, size, early, late, span, 2+n*cap)
    print("Rate, private cutoff", float(rate), T)
    for jobs in JOBS:
        total = min(rate, T)*jobs
        steps = -(-total.numerator//total.denominator)
        years = Decimal(steps)/31557600
        print("Jobs, steps, T4 years, write years, break-even us", jobs, steps,
              round(years*Decimal(".00648008869930816857"), 9),
              round(years*332192806/(8*320_000_000_000), 9),
              round(10**6/years, 6))


def check_paths():
    """Try all early and late one-edge windows, including canceled late terms."""
    choices = tuple(product((-1, 0, 1), repeat=2))+((-2, 1), (2, -1))
    counts = Counter()
    for digits in product((-1, 0, 1), repeat=5):
        if digits[0] == -1:
            continue
        path = [1]
        for digit in digits:
            path.append(2*path[-1]+digit)
        for i, j in combinations(range(5), 2):
            for (a, b), (c, d) in product(choices, repeat=2):
                old, late = a+2*b, c+2*d
                z = a*path[i]+b*path[i+1]+c*path[j]+d*path[j+1]
                for change in (-1, 0, 1):
                    target = z+change
                    tail = b*digits[i]+d*digits[j]+change
                    assert target == old*path[i]+late*path[j]+tail
                    if late:
                        endpoint = j+1
                        counts["recent"] += 1
                    elif old:
                        endpoint = i+1
                        counts["older"] += 1
                    else:
                        assert abs(target) <= 3
                        counts["constant"] += 1
                        continue
                    assert endpoint <= abs(target).bit_length()+2+3+6
    # A canceled late interval can be arbitrarily deep.
    for depth in (32, 64, 256):
        late = (1 << depth)+1
        z = 5-2*late+(2*late-1)
        assert z == 4 and depth > z.bit_length()+2+3+6
    print("Two-window signed cap controls", dict(counts))


def check_bins():
    """Direct signed trajectories from an older trunk and a later branching node."""
    old = 19
    powers = [old]
    for digit in (1, -1, 0, -1, 1, 1, 0, -1):
        powers.append(2*powers[-1]+digit)
    v = powers[-1]
    rows = set()
    for i, shift, digit, sign in product(range(5), range(1, 4), (-1, 0, 1), (-1, 1)):
        late = (v << shift)+digit
        target = late+sign*powers[i]
        a, b = 1 << shift, sign << i
        c = digit+sign*(powers[i]-(old << i))
        assert target == a*v+b*old+c
        rows.add((a, b, c, target, i))
    early = late = missed = 0
    for x, y in combinations(rows, 2):
        i, j = x[4], y[4]
        # Fold all early terms into the constant or all late terms into one trunk.
        first = x[0]*y[3]-y[0]*x[3]
        assert abs(first) <= (x[0]+y[0])*(1+max(powers[i], powers[j]))
        early += 1
        trunk = min(i, j)
        sx = (x[0] << (8-trunk))+(x[1] >> trunk)
        sy = (y[0] << (8-trunk))+(y[1] >> trunk)
        second = sx*y[3]-sy*x[3]
        # Each term is a pair of signed seeds on legs of length at most three.
        assert abs(second) <= 4*(2 << (8-trunk+6))
        late += 1
        missed += abs(second) > 4*(2 << 6)
    assert missed
    triples = halves = 0
    for x, y, z in combinations(sorted(rows), 3):
        minors = []
        for j, k in ((y, z), (z, x), (x, y)):
            minor = j[0]*k[1]-k[0]*j[1]
            factor = 1 << min(j[4], k[4])
            assert minor % factor == 0
            if abs(j[4]-k[4]) <= 2:
                assert abs(minor//factor) <= 2*(8 << 2)
                halves += 1
            minors.append(minor)
        first, second, third = minors
        volume = first*x[2]+second*y[2]+third*z[2]
        assert volume == first*x[3]+second*y[3]+third*z[3]
        assert abs(volume) < 6*16*32*32
        triples += 1
    # Dropping the common shift can destroy the valuation at two.
    shift = 1 << 23
    assert (shift-2*shift) % shift == 0 and ((shift-2*shift)//shift) % 2
    print("Early/late pairs, narrow errors, triples, close minors",
          early, late, missed, triples, halves)


def run():
    xs = axis(237377, 247389, "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067")
    ys = axis(219468, 228725, "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9")
    panel(xs, ys)
    initial, improved = cover(xs, ys)
    assert (initial, improved) == (131, 130)
    check_optimization()
    print("Three-level caps including all exceptions", initial, improved)
    check_paths()
    check_bins()
    for fixed in (305, 100, 106, 98):
        price(fixed, False)
    price(initial, True)
    price(improved, True)


if __name__ == "__main__":
    run()
