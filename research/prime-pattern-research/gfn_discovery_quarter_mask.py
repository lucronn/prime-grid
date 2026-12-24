"""Check binary square ambiguities for all pairs of missing quarter branches."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, prod

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_grid import LOW, N, PRIMES, VARIABLE
from gfn_discovery_parity_kernel import plan as first
from gfn_discovery_trits_price import root_of_order


BINS = 8192
EXTREME = 3112
CENTRAL = 566
MASKS = comb(44, 2)
ONE = (1, 0, 0, 0)


def rotate(x):
    return (-x[-1],) + x[:-1]


def multiply(x, y):
    """Quartic integer product in the basis 1, Y, Y², Y³ with Y⁴ = -1."""
    a, b, c, d = x
    e, f, g, h = y
    return (a*e - b*h - c*g - d*f, a*f + b*e - c*h - d*g,
            a*g + b*f + c*e - d*h, a*h + b*g + c*f + d*e)


def energy(x):
    return sum(v*v for v in x)


def norm_adjoint(x):
    a, b, c, d = x
    size = energy(x)
    cross = a*b + b*c + c*d - a*d
    norm = size*size - 2*cross*cross
    adjoint = multiply((a, -d, -c, -b), (size, -cross, 0, cross))
    assert multiply(x, adjoint) == (norm, 0, 0, 0)
    return norm, adjoint


def evaluate(x, root, q):
    value = 0
    for coefficient in reversed(x):
        value = (value*root + coefficient) % q
    return value


def balance(x):
    """Minimize the sum of squares along powers of the unit 1 + sqrt(2)."""
    while True:
        neighbors = [multiply(x, (sign, 1, 0, -1)) for sign in (-1, 1)]
        best = min(neighbors, key=energy)
        if energy(best) >= energy(x):
            return x
        x = best


@cache
def branch_factor(q, root):
    """Find a small polynomial vanishing at this branch by Euclidean division."""
    x = (q, 0, 0, 0)
    y = (-root, 1, 0, 0)
    while any(y):
        norm, adjoint = norm_adjoint(y)
        quotient = tuple((v + norm//2)//norm for v in multiply(x, adjoint))
        remainder = tuple(a - b for a, b in zip(x, multiply(y, quotient), strict=True))
        assert norm_adjoint(remainder)[0] < norm
        x, y = y, remainder
    result = balance(x)
    assert norm_adjoint(result)[0] == q and evaluate(result, root, q) == 0
    return result


@cache
def vanishing_polynomial(branches):
    x = ONE
    for branch in branches:
        x = multiply(x, branch_factor(*branch))
    x = balance(x)
    norm = prod(q for q, _ in branches)
    assert norm_adjoint(x)[0] == norm and energy(x)**2 <= 2*norm
    return x


def branches_of(plan):
    branches = []
    for q, _, _, scale in plan.fields:
        assert 0 < scale % q
        omega = root_of_order(q, 8)
        for index in (1, 3, 5, 7):
            root = pow(omega, index, q)
            assert pow(root, 4, q) == q - 1
            branches.append((q, root))
    assert len(set(branches)) == 44
    return tuple(sorted(branches))


def witnesses(plan):
    branches = branches_of(plan)
    for pair in combinations(branches, 2):
        kept = tuple(b for b in branches if b not in pair)
        a = vanishing_polynomial(kept[21:])
        b = vanishing_polynomial(kept[:21])
        yield pair, a, b


def power_enclosure(probability, exponent):
    """Bound a power of two number of trials with directed fixed-point rounding."""
    assert exponent > 0 and exponent & (exponent - 1) == 0
    scale = 1 << 128
    low = probability*scale // 1
    high = -(-probability*scale // 1)
    while exponent > 1:
        low = low*low // scale
        high = -(-high*high // scale)
        exponent //= 2
    return Fraction(low, scale), Fraction(high, scale)


def uniform_bounds():
    qmax, qmin = max(PRIMES), min(PRIMES)
    assert N == 2**21 and len(PRIMES) == 64 and set(VARIABLE) == set(sorted(PRIMES)[:58])
    assert (qmin, qmax) == (810_024_961, 1_103_626_241)
    assert all((q - 1) % (N//4) == 0 for q in PRIMES)
    assert 1000**4*qmax**21 < (619*LOW)**4
    assert 1000**4*qmax**3 < (465*458)**4*qmin**2
    assert 16*qmax**21 < qmin**22
    for level in range(2, 12):
        k = 1 << level
        assert N % k == 0 and (N//4) % (2*k) == 0
        assert 2*k*1000 < 995*5450 and N//k >= 4 and 2*k < LOW**2
        assert 11*k - k//2 == 2*(21*k//4)

    # Explicit corners suffice since each admissible set is an interval.
    slack = Fraction(1, 2**15) + Fraction(1, LOW - 1)
    assert slack < Fraction(1, 2*BINS)
    assert Fraction(2*EXTREME - 1, 2*BINS) + slack + Fraction(619, 1000) < 1
    assert Fraction(BINS - CENTRAL + 1, 2*BINS) > Fraction(465, 1000) + slack
    assert 2*EXTREME + CENTRAL <= BINS
    orbits = set()
    for signs in product((-1, 1), repeat=4):
        orbit = set()
        x = signs
        for _ in range(8):
            orbit.add(x)
            x = rotate(x)
        assert len(orbit) == 8 and x == signs
        orbits.add(frozenset(orbit))
    assert len(orbits) == 2 and len(set().union(*orbits)) == 16

    width = N//4
    a_event = 8*Fraction(EXTREME, BINS)**4
    b_event = Fraction(CENTRAL, BINS)**4
    p = 2*a_event*b_event
    miss_one = power_enclosure(1-p, width//2)[1]
    miss_both = power_enclosure(1-2*p, width//2)[0]
    adjacent = 1 - 2*miss_one + miss_both
    count = MASKS*width*8*2
    assert adjacent > Fraction(74541, 100000) and adjacent/count > Fraction(939, 10**13)
    print("Fixed mask failure floor", float(p/32))
    print("Adjacent probability, fixed input count and floor", float(adjacent), count,
          float(adjacent/count))

    # Allow the A and B offsets to be any two distinct columns.
    all_masks = (1 - power_enclosure(1-b_event, width)[1]
                 - 2*power_enclosure(1-a_event, width)[1])
    assert all_masks > Fraction(9999935, 10**7)
    # For the averaging argument only, keep the B offset fixed to zero.
    m = width - 1
    mean = m*a_event
    penalty = 209
    assert penalty**2 > mean/2
    floor = b_event*(mean - penalty)/(MASKS*m*8*2)
    assert floor > Fraction(2502, 10**13)
    print("Free offsets simultaneous probability", float(all_masks))
    print("Fixed B mean count, conservative failure floor", float(mean), float(floor))
    print("Half-field proportional visits and percent of binary step",
          2048*(641+591+1286),
          [100*2048*(641+591+1286)/price for price in (137_404_118, 137_338_550)])


def make_input(a, b, t, s, width, sign):
    words = {}
    for j in range(4):
        words[j*width+t] = a[j]
        words[j*width+s] = sign*b[j]
    return words


def raw_square(words, n, wrap=-1):
    result = Counter()
    for i, x in words.items():
        for j, y in words.items():
            index = i + j
            result[index % n] += x*y*(wrap if index >= n else 1)
    return {i: x for i, x in result.items() if x}


def project(words, width, root, q):
    result = Counter()
    for index, x in words.items():
        j, offset = divmod(index, width)
        result[offset] += x*pow(root, j, q)
    return {i: x % q for i, x in result.items() if x % q}


def short_square(words, width, root, q, scale):
    """Independently reduce the input by polynomial division, then square."""
    values = [scale*words.get(i, 0) % q for i in range(4*width)]
    for j in reversed(range(width, 4*width)):
        values[j-width] += root*values[j]
    row = [v % q for v in values[:width]]
    square = [0]*width
    for i, x in enumerate(row):
        if x:
            for j, y in enumerate(row):
                square[(i+j) % width] += x*y*(root if i+j >= width else 1)
    return {i: v % q for i, v in enumerate(square) if v % q}


def check_integer(plan, words, width):
    radix = plan.radix
    modulus = radix**(4*width) + 1
    square = raw_square(words, 4*width)
    before = plan.d*sum(x*radix**i for i, x in words.items()) % modulus
    lifted = plan.d**2*sum(x*radix**i for i, x in square.items()) % modulus
    assert before**2 % modulus == lifted
    return tuple(a*lifted % modulus for a in (1, 3))


def check_pair(plan, branches, scales, pair, a, b, reverse, stats):
    width = N//4
    small = 8
    t, s = (1, 2) if reverse else (2, 1)
    full = [make_input(a, b, width-t, width-s, width, sign) for sign in (1, -1)]
    tiny = [make_input(a, b, small-t, small-s, small, sign) for sign in (1, -1)]
    assert all((x - full[1][i]) % 2 == 0 for i, x in full[0].items())
    outputs = [check_integer(plan, words, small) for words in tiny]
    assert all(x != y for x, y in zip(*outputs, strict=True))

    squares = [raw_square(words, N) for words in full]
    assert squares[0] != squares[1]
    for square in squares:
        assert max(map(abs, square.values())) < 8*plan.radix**2
    assert 8000*plan.radix**2 < 995*plan.s*plan.t
    cyclic = raw_square(full[0], N, wrap=1)
    damaged = 0
    old_diff = 0
    for branch in branches:
        q, root = branch
        scale = scales[q]
        physical = [project(square, width, root, q) for square in squares]
        assert (physical[0] != physical[1]) == (branch in pair)
        if branch not in pair:
            damaged += project(cyclic, width, root, q) != physical[0]
        old_diff += project(full[0], width, root, q) != project(full[1], width, root, q)
        for image, words in zip(physical, tiny, strict=True):
            # Both offsets count backwards from the end of each branch.
            scaled = {i-width+small: v*scale**2 % q for i, v in image.items()}
            assert scaled == short_square(words, small, root, q, scale)
    assert old_diff == 23 and damaged == len(branches) - len(pair)
    stats["changed wrap"] += damaged
    stats["old distinctions"] += old_diff
    stats["scaled checks"] += 2*len(branches)
    stats["restored"] += len(pair)
    stats["retained"] += len(branches) - len(pair)
    stats["one field" if pair[0][0] == pair[1][0] else "two fields"] += 1


def replay(plan):
    assert 458 <= plan.d <= 638
    scales = {q: scale for q, _, _, scale in plan.fields}
    branches = branches_of(plan)
    stats = Counter()
    peak_a = peak_b = 0
    for index, (pair, a, b) in enumerate(witnesses(plan)):
        peak_a = max(peak_a, *map(abs, a))
        peak_b = max(peak_b, *map(abs, b))
        assert 1000*peak_a < 619*plan.radix and 1000*peak_b < 465*plan.radix
        check_pair(plan, branches, scales, pair, a, b, index % 2, stats)
    assert stats["one field"] == 66 and stats["two fields"] == 880
    print("Fixture and maximum A/C, B/C", plan.d, peak_a/plan.radix, peak_b/plan.radix)
    print("Counts", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all arithmetic checks")
    uniform_bounds()
    replay(first())
    replay(second())
