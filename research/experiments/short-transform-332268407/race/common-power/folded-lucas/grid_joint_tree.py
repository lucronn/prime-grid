"""Exact cancellations between odd and even depth-one correction inputs."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import prod

from flint import arb, ctx, nmod_poly

from grid_read_repair import correction
from grid_scalar_double import FIRST
from proth_eta import EXPONENT


DEPTH = (EXPONENT-5)//2
STEPS = (3, 6, 9, 18)
COUNTS = (85_050_325, 45_265_586, 35_780_488)


def shifts(i):
    for start in (2, 3):
        value = start
        while value <= i+2:
            yield value-2
            value *= 2


def allowed(y, digits):
    while y and digits:
        y, digit = divmod(y, 4)
        if digit == 3:
            return False
        digits -= 1
    return y == 0


def even_hit(offset, h):
    return offset % 4 in (0, 3) and allowed(offset//4, h-1)


def direct_leaves(h, n):
    nodes = {n}
    for _ in range(h):
        nodes = {4*k+t for k in nodes for t in (-1, 0, 1)}
    leaves = set()
    for k in nodes:
        leaves.symmetric_difference_update([2*k//3])
    return leaves


def scaled_tree(h, n, coeffs):
    top = 4**h*n+(4**h-1)//3
    original = direct_leaves(h, n)
    assert len(original) == 5*3**(h-2) and max(original) < len(coeffs)
    even = {2*j for j in range(top//3+1) if even_hit(top-3*j, h)}
    odd = {2*i+1 for i in range(top//3+1) if allowed(top-3*i-2, h)}
    assert even | odd == original

    # Check every translated support within each residue class for collisions.
    groups = defaultdict(set)
    savings = defaultdict(int)
    occupied = defaultdict(set)
    for digits in product(range(3), repeat=h-2):
        y = sum(d*4**(j+1) for j, d in enumerate(digits))
        if y % 3 != top % 3:
            continue
        i = (top-4*y-6)//3
        assert 2*i+1 in original
        row = {2*(i-d) for d in shifts(i)}
        residue = y % (3**5)
        assert occupied[residue].isdisjoint(row)
        occupied[residue].update(row)
        gain = 1+2*len(row & even)-len(row)
        if gain > 0:
            groups[residue].update(row | {2*i+1})
            savings[residue] += gain
    for residue, edits in groups.items():
        reduced = original ^ edits
        assert len(original)-len(reduced) == savings[residue]
        assert sum(coeffs[j] for j in edits) % 2 == 0
    best = max(savings, key=savings.get)
    replaced = len(groups[best] & odd)
    largest = max(len(edits & odd) for edits in groups.values())
    bit = sum(coeffs[j] for j in original) % 2
    print("Tree h, n, best rows, largest batch, before, after, parity",
          h, n, replaced, largest, len(original), len(original)-savings[best], bit)
    return largest


def small_checks():
    size = 1 << 17
    values = [int(v) for v in correction(1, 2*size-1).coeffs()]
    values.extend([0]*(2*size-len(values)))
    even = nmod_poly(values[::2], 2)
    odd = nmod_poly(values[1::2], 2)
    rho = nmod_poly([], 2)
    for d in shifts(size-1):
        rho[d] = 1
    assert rho.mul_low(even, size) == odd
    print("Odd correction inputs checked", size)
    for n in (1, 2):
        scaled_tree(8, n, values)
    assert scaled_tree(9, 1, values) >= 2

    # Keep the actual multiplier and count all translated hits directly.
    for h in range(6, 61, 3):
        top = 4**h*FIRST+(4**h-1)//3
        i, rem = divmod(top-10, 3)
        assert rem == 0 and allowed(top-3*i-2, h)
        offsets = [top-3*(i-d) for d in shifts(i)]
        assert len(offsets) == 4*h+41
        assert sum(even_hit(value, h) for value in offsets) == 3*h-8

    # Average the whole digit additions for a small fixed composition.
    counts = (4, 2, 2)
    scores = []
    for word in product(range(3), repeat=sum(counts)):
        if tuple(word.count(d) for d in range(3)) != counts:
            continue
        y = sum(d*4**j for j, d in enumerate(word))
        for t in range(len(word)-2):
            scores.append(sum(allowed(y+v*4**t, len(word)) for v in STEPS))
    assert Fraction(sum(scores), len(scores)) == window_mean(counts)


def window_mean(counts):
    """Count ordered triples of marked digit slots without replacement."""
    m = sum(counts)
    score = 0
    for word in product(range(3), repeat=3):
        ways = prod(counts[d]-word[:j].count(d) for j, d in enumerate(word))
        value = word[0]+4*word[1]+16*word[2]
        score += ways*sum(allowed(value+v, 3) for v in STEPS)
    return Fraction(score, m*(m-1)*(m-2))


def prize():
    h = DEPTH
    assert (h, FIRST) == (166_096_401, 6_989_131)
    assert (h+FIRST) % 3 == (COUNTS[1]+2*COUNTS[2]) % 3 == 1
    assert sum(COUNTS) == h-2
    # (i+2)/4^h lies between (FIRST-1)/3 and (FIRST+1)/3.
    assert max(2**21, 3*2**19)*3 < FIRST-1
    assert FIRST+1 < min(2**22, 3*2**20)*3
    cost = 4*h+41
    hits = 3*h-8
    print("Single row before, after, saved", 1+hits, cost-hits, 1+2*hits-cost)

    # All ordinary shifts have t <= h+9. The shortest relevant order is
    # that of 4 modulo 3^19, after dividing the step by 9.
    order = 3**18
    assert h+9 < order and pow(4, order, 3**19) == 1
    assert pow(4, order//3, 3**19) != 1
    mean = window_mean(COUNTS)
    gain = 1+2*(h-4)*mean-cost
    assert gain > 183
    log_words = arb(h-1).lgamma()-sum(arb(c+1).lgamma() for c in COUNTS)
    assert log_words/arb(2).log() < 246_270_218 and cost+1 < 2**30
    lower = (log_words+(arb(gain.numerator)/gain.denominator/3**20).log())/arb(2).log()
    before = (arb(5).log()+(h-2)*arb(3).log())/arb(2).log()
    assert lower > 246_270_193 and before > 263_256_566
    print("Hits per window and net per row lower bounds", mean, gain)
    print("Log2 original leaf count", before)
    print("Log2 guaranteed simultaneous savings", lower)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    small_checks()
    prize()
