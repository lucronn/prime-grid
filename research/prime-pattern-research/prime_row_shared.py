"""Validate a common unweighted rectangular product and its stopped-read bounds."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt
from subprocess import check_output
from sys import argv

from prime_cache_edges import actual_points
from prime_cube_compact import LOG_HI, LOG_LO
from prime_moment_row import check_polynomial, evaluate, monomial
from prime_row_origin import H, K_LOG, crt, guard_check
from primitive import divide
from quadratic_line_radius_strip_ternary_line import SQUARE
from theta_decode import Field, decode, moments


LENGTH = 2**21-1
GUARDS = LENGTH-1
SCALE = 2**56


def price(path, *, full=False):
    output = check_output([path, "--full"] if full else [path], text=True)
    data = {}
    for line in output.splitlines():
        key, *values = line.split()
        data[key] = list(map(int, values))
    assert data["prefix"] == [82025, 1510927]
    assert data["base"] == [155611, 3023362]
    guards = LENGTH if full else GUARDS
    last, guard_bits, wheel_bits = ((74183633, 52002530, 55025892) if full
                                    else (74183609, 52002504, 55025866))
    assert data["guards"] == [guards, 2097257, last, guard_bits]
    bits, ratio_lo, ratio_hi, mass, survival = data["combined"]
    assert bits == wheel_bits
    ell = bits+457+bits % 2
    d = H//2-ell
    assert 3*d-H > 1_000_000
    sigma = F(mass, SCALE)
    accept = F(survival, SCALE)-F(1, 2**300)
    assert accept > F(".896") and sigma < F(".110")
    assert data["guards"][-1] < K_LOG-300
    assert (guards+1)**5*2**29 < 2**(400-260)
    assert 2*(guards+1)**4*2**29 < 2**(368-250)
    assert 4*(1-accept)**64 < F(1, 2**200)
    distance_slack = 3*d-H-1-1_000_000
    assert 4*LENGTH < accept*2**distance_slack
    assert F(255, 256*LENGTH)-F(1, 2**100) > F(1, 2**22)

    mu_lo = F(LENGTH*ratio_lo, SCALE*H)/LOG_HI
    mu_hi = F(LENGTH*ratio_hi, SCALE*H)/LOG_LO
    lower = mu_lo*(1-sigma**6/(720*accept)-F(1, 2**180))
    inflation = 1+sigma**5/(120*accept)
    upper = mu_hi*(F(H, H-27)*inflation+F(1, 2**180))
    second = mu_hi**2*(F(H, H-27)**2*inflation+F(1, 2**180))
    extra = (mu_hi*F(H, H-283)/2**21+F(LENGTH, 2**127))/accept
    assert lower*accept*2**25 > LENGTH
    print("height, ell, d, distance slack", H, ell, d, 3*d-H)
    print("guard mass upper, acceptance lower, mean bracket, second, extra",
          *map(float, (sigma, accept, lower, upper, second, extra)))

    squares = 3*(H//2)+ell-4
    linear = 4*(H//2)+2*ell-5
    remaining = [290*86400-7200-inputs-2*(squares*SQUARE+linear*c)
                 for inputs, c in ((60, F(".001")), (12, F(0)))]
    print("squares, linear per path, remaining seconds", squares, linear, *map(int, remaining))
    for capacity, reads in ((1, 4), (2, 3)):
        good = lower-second/capacity
        for count in (reads-1, reads):
            chance = good*sum((1-upper)**i for i in range(count))
            score = chance-count*extra-F(".002002")-F(1, 2**60)
            assert (score > F(".5")) == (count == reads)
            print("bits, reads, net floor, random byte cap, slow seconds/read",
                  capacity*21, count, float(score), (K_LOG-32+64*count*K_LOG+7)//8,
                  int(remaining[0]/count))


def rectangle(cap):
    """Full product, with the normalized 96-unit addresses as exponents."""
    left = [4*x*x for x in range(1, isqrt(cap//4)+1, 2) if x % 3]
    right = [3*y*y for y in range(1, isqrt(cap//3)+1, 2) if y % 16 in (3, 13)]
    words = 0
    for u in left:
        for v in right:
            assert u % 96 == 4 and v % 96 == 27
            words ^= 1 << ((u-4)//96+(v-27)//96)
    return words


def read_bits(words, anchor, step):
    return sum(((words >> (j//96)) & 1) << i
               for i, j in enumerate(range(anchor-31, words.bit_length()*96, step)))


def rectangle_checks():
    modulus = 96*11*17
    a0 = crt({96: 31, 11: 3, 17: 4})
    initial = crt({96: 0, 11: -1, 17: -1})
    anchors = [a0+modulus*a for a in range(8)]
    stats = Counter()
    for delta in range(18, 34):
        step = initial+modulus*delta
        assert 2*anchors[-1] < step
        words = rectangle(anchors[-1]+2*step)
        short = rectangle(anchors[0]+2*step)
        for anchor in anchors:
            labels = [anchor+i*step for i in range(3)]
            target = 0
            for i, _, _ in actual_points(labels):
                target ^= 1 << i
            result = read_bits(words, anchor, step)
            assert result < 32 and result % 8 == target
            if guard_check(anchor, step, {11: 3, 17: 4}):
                assert result == target
                stats["accepted"] += 1
                stats["short errors"] += read_bits(short, anchor, step) != target
            else:
                stats["rejected"] += 1
                stats["guard errors"] += result != target
        stats["products"] += 1
    assert stats["guard errors"] and stats["short errors"]
    print("common products", dict(stats))


def quotient_checks():
    field = Field(21)
    alpha = field.generator()
    assert alpha == 2 and field.order == LENGTH
    assert all(field.power(alpha, LENGTH//p) != 1 for p in (7, 127, 337))
    positions = (0, 1, 2, 21, 889, 2359, 2**20, LENGTH-2, LENGTH-1)
    for capacity in (1, 2):
        exponents = (1, 3)[:capacity]
        modulus = check_polynomial(field, alpha, exponents)
        columns = {i: monomial(i, modulus) for i in positions}
        checks = bad = 0
        for size in range(3):
            for support in combinations(positions, size):
                word = 0
                for i in support:
                    word ^= columns[i]
                readings = [evaluate(field, word, field.power(alpha, e)) for e in exponents]
                assert readings == moments(field, alpha, support, capacity)
                recovered = decode(field, alpha, readings)
                if size <= capacity:
                    assert recovered == support
                    checks += 1
                else:
                    assert len(recovered) == 1 and not set(support).intersection(recovered)
                    bad += 1
        print("modulus, recovered, forced singleton errors", hex(modulus), checks, bad)
    size = LENGTH+1
    assert comb(size, 3) > (2**41-size)*(size//3)


def stop_checks():
    """All ordered tuples of miniature supports, allowing repeated addresses."""
    field = Field(3)
    alpha = field.generator()
    for capacity, count in ((1, 4), (2, 3)):
        outcomes = {}
        for size in range(4):
            for support in combinations(range(4), size):
                tag = moments(field, alpha, support, capacity)
                if not any(tag):
                    outcomes[support] = None
                else:
                    output = decode(field, alpha, tag)
                    outcomes[support] = bool(output and output[0] in support)
        trials = covered = sacrificed = 0
        for choices in product(outcomes, repeat=count):
            first = next((positions for positions in choices if positions), ())
            succeeds = next((outcomes[x] for x in choices if outcomes[x] is not None), False)
            if 0 < len(first) <= capacity:
                assert succeeds
                covered += 1
            if len(first) > capacity and not succeeds:
                sacrificed += 1
            trials += 1
        assert sacrificed
        print("stop capacity, tuples, guaranteed, adverse", capacity, trials, covered, sacrificed)


if __name__ == "__main__":
    if len(argv) != 2:
        raise SystemExit("pass the compiled prime_row_wheel executable")
    price(argv[1])
    quotient_checks()
    rectangle_checks()
    stop_checks()
