"""One shared reflected distance on the rounded shift grid, with exact borrow handling."""

from collections import Counter
from fractions import Fraction as F
from math import factorial, prod
from random import Random

from prime_reflection import reverse
from probe import EULER, HI, LO, exp_upper
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle import addresses


def ceilings():
    n, length, count, cut = 166_096_853, 83_048_426, 1 << 24, 4196
    assert 2*length+1 == n
    width = length-cut
    trial = 25*LO
    ratio = EULER*25*HI*(1+1/(2*trial**2))*exp_upper(F(60_000_000, 25*2**25))
    assert ratio < 34
    exponent = F(2*16384**2, width)
    tail = 2/sum(exponent**j/factorial(j) for j in range(48))
    assert tail < F(".003115")
    # Top cut+1 bits, low cut bits and at most 2^4063 affine wrap intervals.
    lost = 2*cut+1+4063
    for bits, euler in ((0, F("12.59690")), (60_000_000, F(34))):
        per = 2*euler/((n-lost-bits)*LO)
        cap = 6*32769*per+tail+F(1, 2**128)
        assert cap < F(".19") and 6*65536*per < F(".364")
        print("lcm bits, one fixed output, full distance cap, arbitrary 16-bit cap",
              bits, float(per), float(cap), float(6*65536*per))
    print("independent, shared typical, shared worst positions",
          length*count, width+cut*count, 2*width+cut*count)


def distance(word, length):
    return sum(((word >> j) ^ (word >> (2*length-1-j))) & 1 for j in range(length))


def shared_scores(origin, length, cut, offsets):
    """A second core is computed only if a low subtraction crosses the cut."""
    mask = (1 << cut)-1
    full = (1 << (2*length+1))-1
    assert 0 < cut < length and offsets[0] == 0 and max(offsets) <= mask
    cores = {}
    result = []
    for offset in offsets:
        borrow = (origin & mask) < offset
        if borrow not in cores:
            template = (origin-(borrow << cut)) & full
            upper = reverse((template >> length) & ((1 << length)-1), length)
            core = (((template & ((1 << length)-1)) ^ upper) >> cut).bit_count()
            cores[borrow] = core, upper & mask
        core, high = cores[borrow]
        result.append(core+(((origin-offset) & mask) ^ high).bit_count())
    return result, len(cores)


def grid(k, n, wheel, stats):
    length = n//2
    d = k-8
    shared = 2 << d
    step, limit = shared*wheel, 1 << (2*k)
    period = 8*limit
    primes = (67, 71, 73)
    p = prod(primes)
    highs, scaled, shifts = addresses(step, period, 64, primes, (1, 1, 1))
    offsets = [v//shared for v in scaled]
    for h, v, shift, low in zip(highs, scaled, shifts, offsets):
        assert v == low*shared and period*h-v == p*step*shift
    # Compute the same offsets using only powers modulo small integers.
    rem = pow(2, 2*k+3-(d+1), 64*wheel)
    for i, prime in enumerate(primes):
        local = pow(2, 2*k+3-(d+1), 64*wheel*prime)
        y = local//(64*wheel)
        expected = (p//prime)*(rem+wheel*((64*y) % prime))
        assert offsets[1 << i] == expected
    cut = max(offsets).bit_length()+2
    mask = (1 << n)-1
    assert 0 < cut < length and period % (shared << n) == 0
    fixed = (1 << d)-1
    lower = (limit//2)//shared
    constant = lower+((1-fixed)*pow(shared, -1, wheel)-lower) % wheel
    base = fixed+constant*shared
    assert base % wheel == 1 and base+step*(mask+shifts[-1]) < limit
    rng = Random(106001+k)
    targets = [0, 1, offsets[-1]-1, offsets[-1], (1 << cut)-1, 1 << cut, (1 << cut)+1, mask]
    targets.extend(rng.randrange(1 << n) for _ in range(96))
    for origin in targets:
        anchor = (origin*pow(p, -1, mask+1)-constant)*pow(wheel, -1, mask+1) & mask
        scores, cores = shared_scores(origin, length, cut, offsets)
        assert cores == 1+int((origin % (1 << cut)) < max(offsets))
        stats["second core"] += cores == 2
        stats["one core"] += cores == 1
        for score, shift, low in zip(scores, shifts, offsets):
            label = base+step*(anchor+shift)
            moving = label//shared
            word = p*moving & mask
            assert word == (origin-low) & mask
            assert score == distance(word, length)
            stats["scores"] += 1
            stats["wrap"] += origin < low
            stats["unscaled differs"] += score != distance(moving & mask, length)
    print("k, anchor bits, cut, slots", k, n, cut, len(shifts))


def progression_control():
    n, bottom, top, slope, offset = 14, 3, 4, 35, 127
    size = 1 << n
    states = {}
    for anchor in range(size):
        wraps, word = divmod(offset+slope*anchor, size)
        edges = (word % (1 << bottom), word >> (n-top))
        modulus = 6 if edges[0] % 2 else 5
        first = anchor % modulus
        second = 4 if first < 2 else 3
        key = wraps, edges, first, anchor % second
        states.setdefault(key, []).append(anchor)
    nontrivial = 0
    for (_, edges, first, _), values in states.items():
        step = 1 << bottom
        step *= 3 if edges[0] % 2 else (5 if first < 2 else 15)
        assert values == list(range(values[0], values[-1]+1, step))
        nontrivial += len(values) > 1
    assert sum(map(len, states.values())) == size and nontrivial
    print("adaptive components, nonsingletons, anchors", len(states), nontrivial, size)


if __name__ == "__main__":
    ceilings()
    stats = Counter()
    grid(64, 57, 3, stats)
    grid(80, 67, 105, stats)
    assert all(stats[key] for key in ("one core", "second core", "wrap", "unscaled differs"))
    print("shared updates", dict(stats))
    progression_control()

