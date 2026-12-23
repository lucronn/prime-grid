"""Short cubic segments with small rational shifts and a bounded prefix reader."""

from fractions import Fraction
from itertools import product
from math import comb, prod

import numpy as np
from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import D_EXP, PRIMARY, REPLAY, SQUARE
from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_mix import END, LIMIT, MESH, ROUNDS, SCALE, bounds
from prime_norm_window_sampler_occupancy import V_MAX, V_MIN
from prime_norm_window_sampler_rotate import transition
from prime_norm_window_sampler_stages import ball

GROUPS = 6
TRIES = 4096
DEN = 56
JITTER = 36
PROOFS = 4
SLOWDOWN = Fraction(3573, 2611)


def errors():
    """Keep both sides of the first-hit recurrence. Check the original upper side."""
    grid = np.arange(MESH, END+1, dtype=np.int64)
    top = (3564*(SCALE//1000)*MESH-1)//grid+1-SCALE
    top[grid >= 2*MESH] = 782*SCALE//1000
    top[grid >= 4*MESH] = 105*SCALE//1000
    top[grid >= 8*MESH] = 2*SCALE//1000
    bottom = np.full_like(top, SCALE)
    j = grid[MESH:-1]

    def refine(side):
        v = side[:-MESH-1]
        mass = np.cumsum(v[::-1])[::-1]
        upper = 1_000_003*(mass+END)+6*j*v
        return 1+(upper-1)//(999_997*j)

    for _ in range(ROUNDS):
        new_top, new_bottom = refine(bottom), refine(top)
        for side, revised in ((top, new_top), (bottom, new_bottom)):
            side[MESH:-1] = np.minimum(side[MESH:-1], revised)
            side[-1] = 1
            assert np.all(side[:-1] >= side[1:]) and np.min(side) > 0
    assert np.array_equal(top, bounds())
    return top, bottom


def shifts():
    two = arb(2)
    cutoff = 2**DEN
    count = 2*cutoff/arb(2*cutoff).log()-arb("1.25506")*cutoff/arb(cutoff).log()
    contraction = (START_BITS//DEN)/count+arb.pi()/2**JITTER
    bad = (1-2*count/cutoff)**TRIES+4*two**(DEN+1-192)
    assert contraction < arb("4e-9") and bad < two**-128
    tape = TRIES*DEN+4*(192+JITTER)
    print("transition norm, bad draw, bytes", float(contraction), float(bad), tape//8)
    return contraction, bad, tape


def rates(level, table):
    top, bottom = table
    j = LIMIT*MESH//level-MESH
    two = arb(2)
    low_p = 1/(arb(V_MAX)*H*two.log())
    high_p = 1/(arb(V_MIN)*(H-34)*two.log())
    a = level*two.log()
    gamma = (-arb.const_euler()).exp()
    low_m = (1-arb(int(bottom[j]))/SCALE)*gamma/(arb(V_MAX)*(a+1/(2*a)))
    high_m = (1+arb(int(top[j]))/SCALE)*gamma/(arb(V_MIN)*(a-1/(2*a)))
    low_f, high_f = low_m-high_p, high_m-low_p
    assert 0 < low_p < high_p < low_f < high_f < arb(".001")
    print("relative upper and lower units", top[j], bottom[j])
    return high_p, high_p-low_p, high_p+high_f, low_p+low_f


def comparison(width, prime_range, upper, lower, pair=None):
    """One-sided cost after removing all single-position corrections."""
    epsilon = arb(2)**-176
    cost = width*(prime_range+2*epsilon)
    second = 2*(upper**2-lower**2)
    if pair is not None:
        prime, size, modulus = pair
        # An inserted false mark can cost a success at the last allowed
        # attempt, or push the current group past the overflow cap.
        overflow = comb(size-width, 4)*(upper**4+64*epsilon)/comb(modulus-1, 4)
        pivotal = prime/upper+overflow
        assert pivotal < 1
        pp = prime**2-(prime-prime_range)**2
        second = 2*pp+pivotal*(upper**2-lower**2-pp)
    cost += comb(width, 2)*(second+8*epsilon)
    cost += 4*comb(width, 3)*(upper**3-lower**3+8*epsilon)
    cost += 17*comb(width, 4)*(upper**4+16*epsilon)/2
    return cost


def calendar(proofs, total, segments, calls):
    available = 290*86400-10_800-120-Fraction(total, 1000)-Fraction(segments-1, 4)
    proof_cost = (proofs*PRIMARY+REPLAY)*SQUARE
    seconds = available-proof_cost
    slower = available-proof_cost*SLOWDOWN
    print("seconds, per call, per position", *map(float, (seconds, seconds/calls, seconds/total)))
    print("slower proof cost, seconds left, per call, per position",
          *map(float, (proof_cost*SLOWDOWN, slower, slower/calls, slower/total)))
    after_first = slower-Fraction(3*total, 100)
    if proofs == 4:
        assert slower < 0
    else:
        assert after_first > 0
        index_bits = H-110_730_948-2
        assert 2*index_bits+3*(D_EXP-1) == PRIMARY and 2*H == REPLAY
        linear = proofs*(4*index_bits+D_EXP-3)+4*H-2
        unfused = after_first-Fraction(linear, 1000)
        print("after first screen, separate extra replay case", float(after_first),
              float(after_first-REPLAY*SQUARE*SLOWDOWN))
        print("linear operations, break-even ms, left at 1 ms, per slot",
              linear, float(1000*after_first/linear), float(unfused), float(unfused/total))


def plan(level, segments, table, shift, width=2**16, modulus=8, proofs=PROOFS, groups=GROUPS):
    assert 0 < segments < 1024 and segments % groups == 0 and 0 < width <= 2**16
    assert proofs in (2, 3, 4) and modulus >= 5
    assert 3+110_730_949+2**21+START_BITS+60 < H-30
    assert H//2+30+48-START_BITS < -180
    assert LIMIT+90+48-START_BITS < -180
    total = segments*width
    size = total//groups
    p, prime_range, q, lower = rates(level, table)
    miss = 1-p/q

    def mass(n, j):
        return comb(n, j)*q**j*(1-q)**(n-j)

    success = 1-miss**proofs
    for j in range(proofs):
        success -= mass(total, j)*(miss**j-miss**proofs)
    overflow = groups*(1-sum(mass(size, j) for j in range(modulus)))
    pair = (p, size, modulus) if proofs < 4 else None
    compare = segments*comparison(width, prime_range, q, lower, pair)
    contraction, bad, tape = shift
    mixing = (segments-1)*((proofs+1)*modulus*contraction/4+bad)
    net = success-overflow-compare-mixing-ball(LOSS+DEBIT)
    assert net > arb(".5")
    calls = groups-1+proofs*(1+(size-1).bit_length())
    bits = 4*START_BITS+(segments-1)*tape
    print("proofs, width, groups, modulus", proofs, width, groups, modulus)
    print("level, segments, positions, calls, tape bytes", level, segments, total,
          calls, (bits+7)//8)
    print("iid, overflow, comparison, mixing, net",
          *map(float, (success, overflow, compare, mixing, net)))
    calendar(proofs, total, segments, calls)
    if level == 31_000_000 and segments == 168 and proofs == 4:
        chunks = (level+6)//7
        collision = chunks*127*arb(2)**-64+arb(2)**-34
        projected = net-total*collision
        assert projected > arb(".5")
        print("extra input bytes, collision charge, projected net",
              8*(chunks+34), float(total*collision), float(projected))
    return net


def search(groups, cap, modulus):
    found = []
    queries = 0
    for g, row in enumerate(groups):
        start = 0
        while start < len(row):
            queries += 1
            if sum(row[start:]) % modulus == 0:
                break
            lo, hi = start, len(row)
            while hi-lo > 1:
                mid = (lo+hi)//2
                queries += 1
                if sum(row[lo:mid]) % modulus:
                    hi = mid
                else:
                    lo = mid
            found.append((g, lo))
            if len(found) == cap:
                return found, queries
            start = lo+1
    return found, queries


def small():
    valid = wrapped = wrong = maximum = 0
    for word in product((0, 1), repeat=14):
        groups = [word[:7], word[7:]]
        oracle, calls = search(groups, 4, 4)
        literal = [(i//7, i % 7) for i, v in enumerate(word) if v][:4]
        maximum = max(maximum, calls)
        assert calls <= 2-1+4*(1+3)
        if max(map(sum, groups)) < 4:
            assert oracle == literal
            valid += 1
        else:
            wrapped += 1
            wrong += oracle != literal
    assert wrong and maximum > 0
    print("exact, wrapped, wrong after wrap, max calls", valid, wrapped, wrong, maximum)
    # Each coordinate is moved modulo the same dyadic K with its own numerator.
    checks = 0
    for q in (5, 7, 11):
        for x, a, b in product(range(32), range(q), range(4)):
            y, u, v = transition(x, 32, q, a, b)
            assert y == (x+(32*a)//q+b) % 32
            assert (q*(y-x)-u*32-v) == 0
            checks += 1
    print("exact displacement checks", checks)


def signed_control():
    """The first four moments can agree despite a detectable fifth-order change."""
    words = list(product(range(3), repeat=5))
    mass = [prod((14, 1, 1)[v] for v in word) for word in words]
    perturbed = [m+prod((-1, 1, 0)[v] for v in word) for m, word in zip(mass, words)]
    assert min(perturbed) >= 0 and sum(perturbed) == sum(mass) == 16**5
    for j in range(5):
        for pattern in product(range(3), repeat=4):
            matches = [i for i, x in enumerate(words) if x[:j]+x[j+1:] == pattern]
            assert sum(mass[i]-perturbed[i] for i in matches) == 0
    tv = Fraction(sum(abs(x-y) for x, y in zip(mass, perturbed)), 2*sum(mass))
    assert 0 < tv <= Fraction(17, 2)*comb(5, 4)*Fraction(2, 16)**4
    tests = 0
    for word in words:
        def credit(w):
            active = [x for x in w if x]
            return len(active) < 5 and 1 in active[:4]

        for i, v in enumerate(word):
            if not v:
                assert credit(word[:i]+(2,)+word[i+1:]) <= credit(word)
                tests += 1
    print("four-way marginals, TV, extra false marks", 5*3**4, tv, tests)


def pair_control():
    """Check the sign and the two pivotal cases against complete tiny futures."""
    suffixes = list(product(range(3), repeat=4))
    tests = last = wraps = 0
    for proofs in (2, 3):
        for prefix in product(range(3), repeat=2):
            prefix_marks = [v for v in prefix if v]
            charged = 0
            for suffix in suffixes:
                future = [v for v in suffix if v]

                def credit(x, y):
                    active = prefix_marks+[v for v in (x, y) if v]+future
                    return int(len(active) < 5 and 1 in active[:proofs])

                empty = credit(0, 0)
                pivotal = empty-credit(2, 0)
                assert 0 <= pivotal <= 1
                for x, y in product((1, 2), repeat=2):
                    delta = credit(x, y)-credit(x, 0)-credit(0, y)+empty
                    assert -2 <= delta <= (2 if x == y == 1 else pivotal)
                    tests += 1
                if pivotal and len(prefix_marks)+len(future) == 4:
                    wraps += 1
                elif pivotal:
                    remaining = proofs-len(prefix_marks)
                    assert remaining > 0 and future[remaining-1] == 1
                    charged += 1
                    last += 1
            assert 2*charged <= len(suffixes)
    assert last and wraps
    print("pair differences, last-rank events, overflows", tests, last, wraps)


def slower_plans(table, shift):
    for k, level, segments, width, groups, modulus in (
            (3, 39, 960, 16_384, 6, 16),
            (3, 42, 624, 16_384, 6, 8),
            (3, 48, 256, 32_768, 4, 8),
            (3, 60, 224, 32_768, 4, 8),
            (3, 70, 868, 8_192, 4, 8),
            (3, 72, 864, 8_192, 4, 8),
            (2, 58, 600, 32_768, 6, 16),
            (2, 60, 864, 16_384, 6, 8),
            (2, 62, 768, 16_384, 3, 16),
            (2, 66, 720, 16_384, 3, 16),
            (2, 70, 672, 16_384, 3, 8),
            (2, 72, 870, 12_288, 3, 16)):
        plan(level*10**6, segments, table, shift, width, modulus, proofs=k, groups=groups)


if __name__ == "__main__":
    with ctx.workprec(192):
        table, shift = errors(), shifts()
        plan(29_900_000, 576, table, shift, width=2**15, modulus=16)
        for level, segments in ((31, 162), (31, 168), (32, 150), (34, 132),
                                (38, 120), (44, 114), (48, 108)):
            plan(level*10**6, segments, table, shift)
        slower_plans(table, shift)
    small()
    signed_control()
    pair_control()
