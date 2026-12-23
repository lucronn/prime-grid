"""Capacity and query costs of a terminal five-witness wheel."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import isqrt, log, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_allproof import matches
from quadratic_line_radius_strip_singular_grid_plainblock import REFERENCE, geometric
from quadratic_line_radius_strip_singular_grid_wholeblock import H, K, W
from structure import primes_through


P26 = .115274
DENSITY = .0665848
SINGLE = 3.6999/(H*log(2))
UPPER = 3.7003/(99_999_999*log(10))
ERROR = .05
ACTIVE = [p for p in primes_through(2048) if p % 8 in (1, 7)]


def bins(lag, depth, k=K, lo=None, length=None):
    """Shape histogram after retaining the low depth bits of the signed index."""
    if lo is None:
        last = isqrt(8 << (2*lag+2))
        lo, length = -last, 2*last+1
    stride = 1 << depth
    whole, extra = divmod(length, stride)
    shape = Counter()
    step = pow(2, k-lag-1, 5)
    center = pow(2, 2*k+3, 5)
    for start, stop, size in ((0, extra, whole+1), (extra, stride, whole)):
        for first in range(start, min(start+5, stop)):
            weight = 1+(stop-1-first)//5
            slots = tuple(i for i in range(size)
                          if (center-(step*(lo+first+i*stride))**2) % 5 in (2, 3))
            shape[slots] += weight
    assert sum(shape.values()) == stride
    return shape


@cache
def local_wheel(gap):
    # Two forbidden positions separated by a square root of 2^(2*gap+7).
    assert -3 <= gap <= 2
    delta = 1 << (2*gap+7)
    return [(p, next(i for i in range(1, p) if (i*i-delta) % p == 0))
            for p in ACTIVE if p <= delta]


def local_count(offsets, p, jump):
    residues = {i % p for i in offsets}
    return p-len(residues | {(i+jump) % p for i in residues})


@cache
def joint(gap, locations):
    """Upper bound on the joint wheel survival divided by one-slot survival."""
    size = len(locations)
    delta = 1 << (2*gap+7)
    assert locations[0] == 0 and locations[-1]**2 < delta
    result = P26**(size-1)
    for p, jump in local_wheel(gap):
        result *= local_count(locations, p, jump)*p**(size-1)/(p-2)**size
    return result*(1+1e-12)


@cache
def loss(gap, slots):
    size = len(slots)
    if size <= 4:
        return 0.
    bounds = [size-4]
    for order, charge in ((2, 7), (3, 10)):
        moment = 0.
        for indices in combinations(slots, order):
            relative = tuple(i-indices[0] for i in indices)
            moment += joint(gap, relative)
        bounds.append(moment/charge)
    return min(bounds)


def cost_row(lag, depth, total):
    shapes = bins(lag, depth)
    assert sum(len(s)*weight for s, weight in shapes.items()) == total
    omitted = sum(loss(lag-depth, s)*weight for s, weight in shapes.items())
    return (1+ERROR)*UPPER*omitted, max(map(len, shapes))


def groups():
    data = {}
    for lag in range(18, 23):
        span, depth = geometric(lag, 1, include_multiples_of_three=True)
        count = sum(len(s)*w for s, w in bins(lag, lag+3).items())
        assert abs(count-3*span/5) <= 2
        assert max(map(len, bins(lag, depth-1))) == 2
        assert max(map(len, bins(lag, depth))) == 1
        first = (1-ERROR)*SINGLE*count
        pair = (1+ERROR)*UPPER**2*(count**2+3*count/DENSITY**2)*(1+3e-12)
        choices = [(depth, 0., depth, 1)]
        for gap in range(-3, 3):
            b = lag-gap
            omitted, size = cost_row(lag, b, count)
            choices.append((b+2, omitted, b, size))
        print("Lag, admitted, raw depth, p, omission bounds", lag, count, depth,
              round(first-pair, 9), [round(row[1], 8) for row in choices])
        data[lag] = count, first-pair, choices
    return data


def optimize(data, fixed, terminal):
    best = [(0., ())]
    for budget in range(1, 30):
        choices = [best[-1]]
        for lag, (size, p, actions) in data.items():
            fee = .04 if fixed else .04*size/REFERENCE
            for cost, omitted, depth, width in actions:
                if terminal == "raw" and depth != actions[0][2]:
                    continue
                if terminal == "four" and width > 4:
                    continue
                action = lag, depth, width
                local = p-fee-omitted
                if cost <= budget:
                    choices.append((local, (action,)))
                if cost < budget:
                    later, plan = best[-1]
                    choices.append((local+(1-p)*later, (action,)+plan))
        best.append(max(choices))
    print("Fixed charge, terminal", fixed, terminal)
    for q in range(25, 30):
        value, plan = best[q]
        for i, (lag, depth, width) in enumerate(plan):
            used = min(i+1, len(plan)-1)+depth+2*(width != 1)
            assert used <= q
        show_plan = q == {"raw": 29, "four": 28, "TF26": 26}[terminal]
        print(q, round(value-.002, 9), list(plan) if show_plan else "")
    target = {"raw": 29, "four": 28, "TF26": 26}[terminal]
    assert best[target-1][0] < .502 < best[target][0]
    return best


def schedules():
    data = groups()
    for fixed in (False, True):
        for terminal in ('raw', 'four', 'TF26'):
            optimize(data, fixed, terminal)
    shared = [(22, 23), (22, 22), (22, 21), (21, 20), (21, 19), (21, 19)]
    for fixed in (False, True):
        floor = 0.
        for i in reversed(range(len(shared))):
            lag, depth = shared[i]
            assert min(i+1, len(shared)-1)+depth+2 == 26
            count, p, _ = data[lag]
            omitted, _ = cost_row(lag, depth, count)
            fee = .04 if fixed else .04*count/REFERENCE
            floor = p-fee-omitted+(1-p)*floor
        assert floor-.002 > .51
        print("Shared 26-call plan, fixed, net", fixed, round(floor-.002, 10))


def choose_query(remaining):
    """Find one dyadic cone containing half the survivors, rounding down."""
    assert 1 < len(remaining) <= 4
    span = max(remaining)-min(remaining)
    for depth in range(1, span.bit_length()+1):
        stride = 1 << depth
        sizes = Counter(j % stride for j in remaining)
        for residue, count in sizes.items():
            if count == len(remaining)//2:
                return stride, residue
    raise AssertionError("no balanced query")


def decode(remaining, marks):
    """Query the full residue, even if it includes discarded positions."""
    calls = 0
    leaf_stride = 1 << (max(marks)-min(marks)).bit_length()
    while len(remaining) > 1:
        if calls:
            # Exclude the other branch too, even if it contained two primes.
            stride, residue = leaf_stride, remaining[0] % leaf_stride
        else:
            stride, residue = choose_query(remaining)
        answer = sum(bit for j, bit in marks.items() if j % stride == residue) % 2
        remaining = [j for j in remaining if (j % stride == residue) == answer]
        calls += 1
    assert calls <= 2
    return remaining[0], calls


def decode_checks():
    counts = Counter()
    for size in range(1, 5):
        for leaves in combinations(range(-7, 9), size):
            for special in leaves:
                marks = {j: int(j == special) for j in leaves}
                chosen, calls = decode(leaves, marks)
                assert chosen == special
                counts["singleton checks"] += 1
                counts["two queries"] += calls == 2
            for triple in combinations(leaves, 3):
                marks = {j: int(j in triple) for j in leaves}
                assert decode(leaves, marks)[0] in triple
                counts["triple checks"] += 1
            if size == 4:
                counts["first split unbalanced"] += sum(i % 2 for i in leaves) != 2
    print("Decode", dict(counts))
    assert counts["first split unbalanced"]


def wheel_checks():
    counts = Counter()
    for gap in range(-3, 3):
        delta = 1 << (2*gap+7)
        for size in range(2, 29):
            assert max(0, size-4) <= size*(size-1)/14
            assert max(0, size-4) <= size*(size-1)*(size-2)/60
        for p, jump in local_wheel(gap):
            assert jump**2 % p == delta % p
        # Direct forbidden roots in the x coordinate, with a common translation.
        primes = [7, 17, 23]
        shifts = range(min(8, isqrt(delta-1)+1))
        step = [pow(2, K-gap-1, p) for p in primes]
        period = prod(primes)
        center = pow(2, H, period)
        passing = []
        for i in shifts:
            mask = 0
            for u in range(period):
                if all((center-(u+i*s)**2) % p for p, s in zip(primes, step)):
                    mask |= 1 << u
            passing.append(mask)
        for size in (2, 3):
            for offsets in combinations(shifts, size):
                mask = (1 << period)-1
                local = 1
                for i in offsets:
                    mask &= passing[i]
                for p in primes:
                    jump = next(x for x in range(1, p) if (x*x-delta) % p == 0)
                    local *= local_count(offsets, p, jump)
                assert mask.bit_count() == local
                counts["joint checks"] += 1
                counts["independence errors"] += local*period**(size-1) != passing[0].bit_count()**size
    assert counts["independence errors"]
    print("Wheel", dict(counts))


def proof_and_bins(width, lag, seeds):
    k = 3*width+9
    d = k-width
    center = 1 << (2*k+3)
    limit = isqrt(center-1)
    step = 1 << (k-lag-1)
    offset = next(u for u in range(5) if (1+(9+18*u)*pow(2, d-1, 5)) % 5 == 0)
    stats = Counter()
    for seed in seeds:
        b = 9+18*(offset+5*seed)
        w = 1+(b << (d-1))
        assert w % 5 == 0
        lo, hi = -((limit+w)//step), (limit-w)//step
        marks = {}
        survivors = set()
        for j in range(lo, hi+1):
            x = w+j*step
            label = center-x*x
            if label % 5 not in (2, 3):
                continue
            coeff = b+(j << (width-lag))
            a = (1 << (2*width+5))-coeff*coeff
            assert a > 0 and label == (a << (2*d-2))-(coeff << d)-1
            prime = bool(fmpz(label).is_prime())
            for replay in (False, True):
                assert matches(label, 3, d, a, coeff, replay) == prime
            factors = fmpz(label).factor()
            marks[j] = prod(e+1 for _, e in factors) % 4 == 2
            if all(label % p for p in (7, 17, 23, 31)):
                survivors.add(j)
            assert not prime or (marks[j] and j in survivors)
            stats["positions"] += 1
            stats["primes"] += prime
            stats["composite marks"] += marks[j] and not prime
        for gap in range(-3, min(2, lag)+1):
            depth = lag-gap
            stride = 1 << depth
            actual = Counter()
            for j0 in range(lo, lo+stride):
                positions = [j for j in range(j0, hi+1, stride) if j in marks]
                actual[tuple((j-j0)//stride for j in positions)] += 1
                alive = [(j-j0)//stride for j in positions if j in survivors]
                marked = {(j-j0)//stride: marks[j] for j in positions}
                if sum(marked.values()) == 1:
                    one = next(j for j in marked if marked[j])
                    if one in alive:
                        # Put the mark last in one retained subset, even above capacity.
                        retained = [j for j in alive if j != one][:3]+[one]
                        assert decode(retained, marked)[0] == one
                        stats["decoded singletons"] += 1
                        stats["over capacity"] += len(alive) > 4
                stats["bins"] += 1
            assert actual == bins(lag, depth, k, lo, hi-lo+1)
    print("Width, lag, stats", width, lag, dict(stats))
    return stats


if __name__ == "__main__":
    assert (265801708855961769+1978665)*1_000_000 < 115274*(1 << 61)
    schedules()
    decode_checks()
    wheel_checks()
    initial = proof_and_bins(10, 3, (0, 1))+proof_and_bins(11, 4, (0, 1))
    later = proof_and_bins(12, 4, (2, 3))+proof_and_bins(13, 5, (2, 3))
    assert initial["decoded singletons"] and later["decoded singletons"]
    print("All proof and bin controls", dict(initial+later))
