"""Restricted target synthesis and the cost of locating true sites by slope."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from random import Random

from prime_norm_block_descent import branch, rotate
from prime_norm_cyclic_order import order, support
from prime_norm_half_jump import rank
from prime_norm_matched_roots import g, lift
from prime_norm_prefix import H


def inverse_permutation(function, target, modulus):
    value = 0
    for j in range(modulus.bit_length()-1):
        if (function(value)-target) >> j & 1:
            value += 2**j
    assert (function(value)-target) % modulus == 0
    return value


def matched_t(e, v, y, rho, c):
    residue = lift(rho-branch(e, v), 8, 3, c.bit_length()-1)
    return y+(residue-y) % c


def initial_cell(x, y, rho, c, r):
    def condition(v):
        return 3*v-4*matched_t(0, v, y, rho, r)-1

    root = inverse_permutation(condition, r//2, r)
    v = x+(root-x) % r
    return v, matched_t(0, v, y, rho, c)


def square_seed(x, y, rho, c, r):
    """Independent construction by one square root with specified low four bits."""
    gap = 2*r
    rhs = 7*(31+96*rho)-12*gap**2
    assert rhs % 32 == 25
    z = 5
    for bit in range(4, (16*c).bit_length()-1):
        if (z*z-rhs) >> (bit+1) & 1:
            z += 1 << bit
    assert (z*z-rhs) % (32*c) == 0
    q = (z-4*gap)*pow(7, -1, 16*c) % (16*c)
    v = ((q+gap+1)//4)*pow(3, -1, c) % c
    t = (q-3)//16
    step = c//gap
    start = x+(v-x) % step
    return start, y+(t+v-start-y) % c


def data(e, v, t, rho, c):
    d, rem = divmod(branch(e, v)+g(t)-rho, c)
    assert not rem
    return d, 12*v+6*e-1, 16*t+3


def direct(e, v, t, rho, c, length, r):
    exponents = ((branch(e, v+c*i)+g(t+c*j)-rho)//c
                 for i, j in product(range(length), repeat=2))
    return support(exponents, r)


def program(x, y, rho, c, length, r, stats):
    step = c//(2*r)
    v, t = initial_cell(x, y, rho, c, r)
    second_v, second_t = square_seed(x, y, rho, c, r)
    assert x <= second_v < x+step and y <= second_t < y+c
    assert (second_v-v) % r == 0
    for start, end in ((v, t), (second_v, second_t)):
        _, a, b = data(0, start, end, rho, c)
        assert (a-b) % (4*r) == 2*r
        stats["seeds"] += 1
    split = (t-y)//step+1
    offset = 0 if split >= r else split
    assert offset+r <= 2*r
    v0 = v+offset*step
    t0 = y+(t-offset*step-y) % c
    start_d, p, q = data(0, v0, t0, rho, c)
    assert (p-q) % (4*r) == 2*r and t0-(r-1)*step >= y
    linear = (p-q)//(2*r)
    quadratic = 14*c//(2*r)**2

    def phase(index):
        return start_d+linear*index+quadratic*index**2

    if c == 2*r*r:
        assert len({phase(i) % r for i in range(r)}) == r//2
        stats["short precision failures"] += 1
        return
    kernel = support((2*p*i for i in range(length)), r)
    tapes = []
    for target in range(r):
        index = inverse_permutation(phase, target, r)
        vi, ti = v0+step*index, t0-step*index
        d, a, b = data(0, vi, ti, rho, c)
        assert x <= vi < x+c and y <= ti < y+c
        assert d % r == target and (a-p) % r == (b-p) % r == 0
        tape = direct(0, vi, ti, rho, c, length, r)
        assert tape == rotate(kernel, target, r)
        tapes.append(tape)
        no_wrap = (branch(0, vi)+g(t-step*(index+offset))-rho)//c
        stats["wrap errors"] += no_wrap % r != target
        stats["cells"] += 1
    assert rank(tapes) == r-2*length+2
    for nu in range(r):
        pulse = tapes[nu] ^ tapes[(nu+2*p) % r]
        assert pulse == (1 << nu) | (1 << ((nu+2*p*length) % r))
        stats["pulse"] += 1
    if r == 4*length:
        assert (tapes[0] ^ tapes[p % r]) == support((p*i for i in range(2*length)), r)
        assert (tapes[0] ^ tapes[2*length]) == support(range(0, r, 2), r)
        stats["upper and parity"] += 1
    return p, tapes


def synthesize(target, p, tapes, length):
    """Two parity baselines, then prefix XORs on the 2L directed cycles."""
    r = len(tapes)
    steps = r//(2*length)
    row = target
    result = 0
    for parity in (0, 1):
        if sum(row >> (parity+2*length*j) & 1 for j in range(steps)) % 2:
            row ^= tapes[parity]
            result ^= 1 << parity
    for start in range(2*length):
        running = 0
        for j in range(steps):
            i = (start+2*p*length*j) % r
            running ^= row >> i & 1
            if running:
                result ^= (1 << i) | (1 << ((i+2*p) % r))
        assert not running
    rebuilt = 0
    for i, tape in enumerate(tapes):
        if result >> i & 1:
            rebuilt ^= tape
    assert rebuilt == target
    return result


def planted():
    stats = Counter()
    rng = Random(222)
    for length, multiple in product((2, 4, 8, 16), (4, 8, 16)):
        r = multiple*length
        for multiplier in (2, 4, 8):
            c = multiplier*r*r
            m = c*length
            physical = (c//2-1)*pow(3, -1, c) % c
            assert (3*physical+1) % c == c//2
            assert (physical+pow(3, -1, c)) % c
            starts = [(0, 0, 0), (-5, 3, c-1), (-m//2, -m//2, physical),
                      ((-5*m+2)//6, -m//2, physical), (3, -13, 1)]
            for x, y, rho in starts:
                answer = program(x, y, rho, c, length, r, stats)
                if answer is None:
                    continue
                p, tapes = answer
                for trial in range(4):
                    target = 0
                    for _ in range(9):
                        e = rng.randrange(2)
                        v = x+rng.randrange(c)
                        t = matched_t(e, v, y, rho, c)
                        target ^= direct(e, v, t, rho, c, length, r)
                    assert order(target, r) >= 2*length-2
                    mask = synthesize(target, p, tapes, length)
                    assert mask.bit_count() <= r
                    stats["reconstructed"] += 1
                slots = min(length, 8)
                step = rng.randrange(r) | 1
                positions = [(trial*step+3) % r for trial in range(slots)]
                for pattern in range(1 << slots):
                    response = 0
                    for j, pos in enumerate(positions):
                        if pattern >> j & 1:
                            response ^= tapes[pos] ^ tapes[(pos+2*p) % r]
                    assert all((response >> w & 1) == (pattern >> j & 1)
                               for j, w in enumerate(positions))
                    stats["slot patterns"] += 1
    assert stats["wrap errors"] and stats["short precision failures"]
    print("synthesis", dict(stats))


def slide(word, unit, length, r):
    """Cyclic convolution by the positions 0,unit,...,(length-1)unit."""
    value = sum(word >> ((-j*unit) % r) & 1 for j in range(length)) % 2
    result = value
    for i in range(1, r):
        value ^= word >> (i*unit % r) & 1
        value ^= word >> ((i-length)*unit % r) & 1
        result |= value << (i*unit % r)
    return result


def arbitrary_masks():
    stats = Counter()
    rng = Random(1222)
    for c, length, r in ((2, 4, 16), (8, 2, 8), (64, 4, 16), (256, 8, 32), (2048, 4, 32)):
        for x, y, rho in ((0, 0, 1), (-13, 7, 0), (15, -32, c-1)):
            groups = defaultdict(int)
            raw = 0
            columns = []
            for e, v in product((0, 1), range(x, x+c)):
                t = matched_t(e, v, y, rho, c)
                d, p, q = data(e, v, t, rho, c)
                column = direct(e, v, t, rho, c, length, r)
                columns.append(column)
                assert order(column, r) == 2*length-2
                if c >= r:
                    predicted = support((d+p*i+q*j for i, j in product(range(length), repeat=2)), r)
                    assert column == predicted
                    if rng.getrandbits(1):
                        groups[p % r, q % r] ^= 1 << (d % r)
                        raw ^= column
                    stats["direct affine"] += 1
            if c < r:
                assert rank(columns) < r-2*length+2
                stats["deficient"] += 1
                continue
            total = 0
            for (p, q), word in groups.items():
                total ^= slide(slide(word, p, length, r), q, length, r)
            assert total == raw
            stats["grouped"] += 1
    print("arbitrary", dict(stats))


def slope_capacity():
    stats = Counter()
    for m, c, k_words in ((8, 4, 128), (16, 8, 256), (32, 16, 512)):
        for r in (4*m//c, 2*m, 4*m):
            for unit, rho in ((1, 1), (5, 0), (7, 3)):
                counts = defaultdict(Counter)
                chosen = defaultdict(set)
                for e, v, t in product((0, 1), range(-m//2, m//2), range(-m//2, m//2)):
                    value = branch(e, v)+g(t)
                    anchor, rem = divmod(value-rho, c*unit)
                    if rem or not 0 <= anchor < k_words:
                        continue
                    slope = (12*v+6*e-1)*pow(16*t+3, -1, r) % r
                    counts[anchor % r][slope] += 1
                    chosen[anchor % r].add(anchor)
                for low in range(r):
                    bound = 4*m//r
                    histogram = counts[low]
                    assert max(histogram.values(), default=0) <= bound
                    coarse = Counter()
                    for code, count in histogram.items():
                        coarse[code % (r//2)] += count
                    assert max(coarse.values(), default=0) <= 2*bound
                    stats["coarser errors"] += max(coarse.values(), default=0) > bound
                    stats["extra information errors"] += len(chosen[low]) > bound
                    stats["shared slope"] += max(histogram.values(), default=0) > 1
                    stats["contexts"] += 1
    assert stats["coarser errors"] and stats["extra information errors"] and stats["shared slope"]
    print("slope", dict(stats))


def same_cell():
    stats = Counter()
    for e, v, t, c in product((0, 1), (-20, -3, 0, 19), (-21, 0, 17), (4, 8, 16)):
        for r in (2, 4, 8):
            if r > 2*c:
                continue
            width = 16
            target = branch(e, v)+g(t)
            p, q = 12*v+6*e-1, 16*t+3
            groups = defaultdict(list)
            for i, j in product(range(width+1), repeat=2):
                groups[(p*i+q*j) % r].append((i, j))
            fiber = max(groups.values(), key=len)
            i0, j0 = fiber[0]
            for axis, sign in product((0, 1), (-1, 1)):
                false = set()
                for i, j in fiber[1:]:
                    diff = (i-i0, j-j0)
                    direction = sign if diff[axis] >= 0 else -sign
                    for multiple in (1, 2):
                        dx, dy = (direction*multiple*u for u in diff)
                        assert abs(dx) <= 2*width and abs(dy) <= 2*width
                        assert sign*(dx, dy)[axis] >= 0
                        value = branch(e, v+c*dx)+g(t+c*dy)
                        assert (value-target) % (r*c) == 0
                        if value != target:
                            false.add((dx, dy))
                            break
                        stats["chords"] += 1
                    else:
                        raise AssertionError("three equally spaced points on one strictly convex level")
                assert 4*len(false) >= len(fiber)-1
                assert len(fiber)*r >= (width+1)**2
                stats["border tests"] += 1
    assert stats["chords"]
    print("same cell", dict(stats))


def physical_bounds():
    k = H//2
    for h in (110944625, 111817598):
        l = k-2-h
        r = (h-2)//2
        assert h-2*(l+2) >= 2
        assert r >= l+2 and h+r <= 220000000
        assert 2*k-220000000-h-22-3 > 375210
        hidden = k+400-r
        proposal = Fraction(62, 1)/(hidden*Fraction(".69314"))
        assert proposal < Fraction("8.12e-7")
        print("physical", h, "L bits", l, "depth", h+r, "hidden", hidden,
              "BT", float(proposal), "cell", l-hidden, "orbit", 2*l-hidden,
              "collision", 23-l, "alias", 2*k-220000000-h-25)
    print("400 hidden proposal", float(Fraction(62, 400)/Fraction(".69314")))


if __name__ == "__main__":
    planted()
    arbitrary_masks()
    slope_capacity()
    same_cell()
    physical_bounds()
