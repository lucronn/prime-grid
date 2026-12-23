"""One-sided and two-sided strip products, guard CRT and directed budgets."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, prod

from prime_cache_edges import actual_points
from prime_cube_compact import H as OLD_HEIGHT, density, prefix_data, primes_through
from prime_moment_row import Q, check_polynomial, monomial
from primitive import divide, multiply
from quadratic_line_radius_strip_ternary_line import SQUARE
from theta_decode import Field


H = 332_192_840
K_LOG = H//2+400
GUARDS = 1_980_000
LENGTH = 9_500_000


def crt(residues):
    product = prod(residues)
    return sum(value*(product//p)*pow(product//p, -1, p)
               for p, value in residues.items()) % product


def guard_check(anchor, step, assignment):
    wheel = prod(assignment)
    address = crt({p*p: j for p, j in assignment.items()})
    value = (anchor+address*step) % (wheel*wheel)
    assert value % wheel == 0
    accepted = gcd(value//wheel, wheel) == 1
    assert accepted == all((anchor+j*step) % (p*p) for p, j in assignment.items())
    return accepted


def strips(anchor, step, length, h, modulus, stats):
    """Match only the requested residue. Keep integer turns until reduction."""
    edge = anchor+(length-1)*step
    period = step//8
    offset, target = divmod((anchor-7)//8, period)
    turns = 0
    width = (h+1)*step
    seen = []
    right = defaultdict(list)
    for y in range(1, isqrt(edge//3)+1, 2):
        v = 3*y*y
        right[((v-3)//8) % period].append((v, y))
    for x in range(1, isqrt((edge-1)//4)+1, 2):
        u = 4*x*x
        lower = u//width*width
        upper = min(edge, lower+width)
        left = (u-4)//8
        for v, y in right.get((target-left) % period, ()):
            if not max(0, anchor-upper) < v <= edge-lower:
                continue
            turn, residue = divmod(left+(v-3)//8, period)
            assert residue == target
            i = turn-offset
            assert -h <= i < length+h and u+v == anchor+i*step
            seen.append((i, x, y))
            turns ^= 1 << turn
    raw = divide(turns, modulus)[1]
    answer = divide(multiply(raw, monomial(-offset % Q, modulus)), modulus)[1]
    stats["normalization errors"] += raw != answer
    stats["strips"] += (edge+width-1)//width
    return answer, seen


def small_case(anchor, step, length, h, guards, modulus, stats):
    accepted = guard_check(anchor, step, guards)
    word, seen = strips(anchor, step, length, h, modulus, stats)
    labels = [anchor+i*step for i in range(length)]
    points = actual_points(labels)
    assert sorted(points) == sorted(p for p in seen if 0 <= p[0] < length)
    target = 0
    for i, _, _ in points:
        target ^= 1 << i
    correct = word == divide(target, modulus)[1]
    if accepted:
        assert len(seen) == len(points) and correct
    if anchor == 3367+3*4488 and step == 1464:
        assert not accepted and (-1, 55, 33) in seen
    stats["draws"] += 1
    stats["labels"] += length
    stats["accepted"] += accepted
    stats["points"] += len(points)
    stats["spills"] += len(seen)-len(points)
    stats["unguarded errors"] += not correct


def controls():
    field = Field(24)
    modulus = check_polynomial(field, field.generator())
    two = Counter()
    for a in range(8):
        for delta in range(4):
            small_case(3367+4488*a, 1464+4488*delta, 8, 1, {11: -1, 17: 8}, modulus, two)
    assert two["normalization errors"] and two["unguarded errors"]
    print("two-sided controls", dict(two))

    one = Counter()
    m = 24*83*89
    base_step = crt({24: 0, 83: -1, 89: -1})
    for length in (8, 16, 80):
        guards = {83: length, 89: length+1}
        anchor = crt({24: 7, **guards})
        # Check the gcd over a whole period of each prime, without lifting points.
        for p, j in guards.items():
            hits = 0
            for a in range(p):
                n = anchor+m*a
                guard_check(n, base_step, guards)
                hits += (n+j*base_step) % (p*p) == 0
                one["local classes"] += 1
            assert hits == 1
        for a in range(3):
            for delta in (3, 4):
                step = base_step+m*delta
                assert anchor+m*a < step
                small_case(anchor+m*a, step, length, 2, guards, modulus, one)
    assert one["accepted"] and not one["normalization errors"]
    print("one-sided controls", dict(one))


def prices():
    for row in prefix_data(primes_through(2**20)):
        pass
    assert row[:2] == (1048573, 1510927)
    lo, hi = [value*OLD_HEIGHT/H for value in density(row)]
    sigma = F(GUARDS, 2**25)
    accept = 1-sigma-F(1, 2**300)
    assert accept > F(".94") and (1-accept)**64 < F(1, 2**240)
    assert 27*GUARDS < K_LOG-300
    # Modulus-three endpoint estimates, using an outward upper log.
    log_hi = F(".694")
    supply = F(2**27-2**25, 2*27)/log_hi
    supply -= F(".11")*((isqrt(2**27)+1)*27+(isqrt(2**25)+1)*25)*log_hi
    assert supply > GUARDS and LENGTH+GUARDS < 2**25

    ell = row[1]+27*GUARDS+457
    ell += (ell % 2 == 0)
    d = H//2-ell
    assert 3*d-H > 1_182_200
    assert F(1, 2**27)+F(1, 2**56)+F(1, 2**100) < F(1, 2**26)
    assert F(255, 256*LENGTH)-F(1, 2**100) > F(1, 2**24)
    assert F(255, 256)+F(1, 2**26)+F(LENGTH, 2**88) < F(511, 512)
    assert (LENGTH+GUARDS)//(GUARDS+1) == 5

    # Bound the accumulated GRH endpoint errors relative to the rates.
    assert (GUARDS+1)**5 * 2**29 < 2**(400-260)
    assert 2*(GUARDS+1)**4 * 2**29 < 2**(368-250)
    single = 1-sigma**6/(720*accept)-F(1, 2**180)
    pair = F(H, H-27)**2*(1+F(1, 2**20))*(1+sigma**5/(120*accept))+F(1, 2**180)
    assert single > F(".999999") and pair < F("1.000002")
    low = LENGTH*lo
    high = LENGTH*hi/accept
    extra = (high*F(H, H-283)/row[0]+F(LENGTH, 2**127))/accept
    assert extra < F(".000002")
    scores = [(3*single*mu-pair*mu**2)/4 for mu in (low, high)]
    floor = min(scores)-extra-F(".002002")-F(1, 2**60)
    assert floor > F(".502")
    assert (1 << 25)*lo*single > 1
    print("inert supply lower, ell cap, d lower, distance exponent upper",
          int(supply), ell, d, H-3*d+26)
    print("accept lower, mean range, single/pair factors, ordinary charge, floor",
          *map(float, (accept, low, high, single, pair, extra, floor)))

    squares = 3*(H//2)+ell-4
    linear = 4*(H//2)+2*ell-5
    costs = [290*86400-7200-inputs-2*(squares*SQUARE+linear*price)
             for inputs, price in ((60, F(".001")), (12, F(0)))]
    print("max squares and linear per proof, seconds left, slow seconds per strip",
          squares, linear, *map(int, costs), int(costs[0]/5))
    print("bytes per draw, packed guard residues, max checked draw bytes",
          (2*K_LOG-32+7)//8, (54*GUARDS+7)//8, 64*((2*K_LOG-32+7)//8))


if __name__ == "__main__":
    controls()
    prices()
