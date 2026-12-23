"""Uniform unwrapped progressions, certified parity floors and exact toy checks."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

from quadratic_line_radius_strip_ternary_line import positive, trial, SLOTS, SQUARE

ALPHA = F("1.1219496")/SLOTS
BETA = F("1.1296183")/SLOTS
EPS = F(1, 2**120)
DEBIT = F(1, 10**7)+F(1, 2**104)
CURVE = ALPHA*BETA
LINEAR = ALPHA+CURVE-EPS


def good(n):
    return n*(LINEAR-CURVE*n)


def floor(widths):
    return 1-prod(1-good(n) for n in widths)-DEBIT


def balanced(total, capacities):
    # Allocate the smallest possible width to the last group on ties.
    result = []
    for left, cap in enumerate(reversed(capacities), 1):
        take = min(cap, total//(len(capacities)-left+1))
        result.append(take)
        total -= take
    assert total == 0
    return list(reversed(result))


def minimum(groups, peak):
    caps = [min(peak, SLOTS >> j) for j in range(1, groups+1)]
    low, high = 0, sum(caps)
    assert floor(caps) > F(1, 2)
    while high-low > 1:
        mid = (low+high)//2
        if floor(balanced(mid, caps)) >= F(1, 2):
            high = mid
        else:
            low = mid
    result = balanced(high, caps)
    assert floor(balanced(low, caps)) < F(1, 2) <= floor(result)
    print("Groups, minimum slots, widths, floor", groups, high, result, float(floor(result)))
    return result


def check_optimizer():
    cases = 0
    for caps in ([4, 2, 1], [5, 4, 2, 1], [7, 6, 5, 3, 2]):
        best = {}
        for widths in product(*(range(cap+1) for cap in caps)):
            count = sum(widths)
            best[count] = max(best.get(count, F(-1)), floor(widths))
        for count, value in best.items():
            assert floor(balanced(count, caps)) == value
            cases += 1
    print("Optimizer checks", cases)


def price(widths):
    forward = 512_787_186, 69_863_442
    reverse = 291_325_316, 291_325_313
    binary = 664_385_614, 0
    for ratio in (1, F(3, 2), 2):
        def path(costs):
            return SQUARE*(costs[0]+ratio*costs[1])

        left = 290*86400-F(sum(widths), 1000)-path(forward)-min(path(reverse), path(binary))
        print("Steps, ratio, seconds per reply", len(widths), float(ratio), left//23)


def production():
    assert 166_096_600+6_000_000+22+120 < 172_461_868-1
    assert 166_096_406+2+28+120 < 166_096_600
    assert 159_730_941+6_000_000+22 < 166_096_405
    assert 2*CURVE > LINEAR**2
    peak = int(LINEAR/(2*CURVE)+F(1, 2))
    assert good(peak-1) < good(peak) > good(peak+1)
    print("Peak width", peak)
    for groups in (3, 4, 5, 23):
        sizes = [SLOTS >> j for j in range(1, groups+1)]
        improved = [peak]+sizes[1:]
        print("Groups, dyadic slots, dyadic and peak floors", groups, sum(sizes),
              float(floor(sizes)), float(floor(improved)))
        if groups == 4:
            price(sizes)
    short = 1-prod(1-(SLOTS >> j)*(BETA+EPS) for j in range(2, 24))
    print("22-answer independent group upper", float(short))
    assert short < F(1, 2)
    for groups in (4, 5, 23):
        widths = minimum(groups, peak)
        assert all(j+(n-1).bit_length() <= 23 for j, n in enumerate(widths, 1))
        price(widths)
    print("Four-group bytes", 4*((174_000_128+166_096_600)//8))
    check_optimizer()


def recover(bits):
    start, width = 0, len(bits)
    calls = 0
    while width > 1:
        cut = width//2
        if sum(bits[start:start+cut]) % 2:
            width = cut
        else:
            start += cut
            width -= cut
        calls += 1
    assert bits[start] and calls <= (len(bits)-1).bit_length()


def rectangle(flags, width, multiplier, bound, stats):
    size = len(flags)
    starts = size-(width-1)*multiplier*bound
    if starts <= 0:
        return
    first, ordered, odd = 0, 0, 0
    for t, b in product(range(starts), range(1, bound+1)):
        points = flags[t:t+width*multiplier*b:multiplier*b]
        assert len(points) == width
        count = sum(points)
        first += count
        ordered += count*(count-1)
        answer = count % 2
        odd += answer
        if answer:
            recover(points)
        stats["wrong consecutive"] += answer != sum(flags[t:t+width]) % 2
    # Keep the first index, extend its partner through all positive b.
    majorant = 0
    for gap in range(1, width):
        distance = multiplier*gap
        hits = sum(sum(flags[h+distance:h+(bound+1)*distance:distance])
                   for h, bit in enumerate(flags) if bit)
        majorant += 2*(width-gap)*hits
    assert ordered <= majorant
    assert first >= bound*width*(sum(flags)-(size-starts))
    assert odd >= first-ordered
    stats["rectangles"] += 1
    stats["draws"] += starts*bound
    stats["odd"] += odd
    stats["strict"] += ordered < majorant
    stats["invisible"] += bool(sum(flags) and not odd)


def controls():
    binary = Counter()
    for mask in range(1 << 10):
        flags = [(mask >> j) & 1 for j in range(10)]
        for n, L, B in product(range(2, 6), (1, 2), (1, 2, 3)):
            rectangle(flags, n, L, B, binary)
    assert binary["invisible"] and binary["strict"] and binary["wrong consecutive"]
    print("Binary tests", dict(binary))
    actual = Counter()
    D = 3**5
    X = D**3//3
    step = 8*35*D
    for r in range(1, 5):
        offset, = [1+4*D*k for k in range(1, 70, 2)
                   if (1+4*D*k) % 7 == 2 and (1+4*D*k) % 5 == r]
        start = X//2+1+(offset-X//2-1) % step
        labels = range(start, X, step)
        marks = [positive(n, 4) % 2 for n in labels]
        primes = [int(trial(n)) for n in labels]
        assert all(mark >= prime for mark, prime in zip(marks, primes))
        actual["labels"] += len(labels)
        actual["primes"] += sum(primes)
        actual["false"] += sum(marks)-sum(primes)
        for n in (3, 4, 7):
            rectangle(marks, n, 1, 2, actual)
    assert actual["wrong consecutive"]
    print("Actual marker tests", dict(actual))


if __name__ == "__main__":
    production()
    controls()
