"""Exact classification of four-product output rows with no short pair.

Python 3.10+, standard library. Let b_i = λ_i(t_i−t_h)/(t_i−P) modulo p.
Assume no two tail entries agree up to sign and a factor 1, 2 or 1/2.
After choosing one leading form (1,s), s zero or a signed unit, subtract
it from any other leading forms. The three remaining tail words have
absolute sum at most three. Divide each by its gcd and ignore its sign.

The program enumerates the attainable three-dimensional row spaces.
For each orbit it prints two integer normals. A residual b−Ms belongs
to a space exactly when both normals vanish on it, using the same signed
permutation for both. For the first filter n·b must be 0 or ±M n_i modulo p.
Keep the same leading coordinate and sign when testing the second normal.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import ceil, gcd, prod


M = 2**18
FIELDS = (2070, 2067, 2049, 2015, 2010)
TAILS = (2105, 2102, 2097, 2090, 2084, 2081)
MIN_P = 1+2*M*min(FIELDS)
SLOTS = range(5)
PAIRS = tuple(combinations(SLOTS, 2))
REST = tuple(tuple(k for k in SLOTS if k not in pair) for pair in PAIRS)


def no_shifted_pair():
    """A shifted entry cannot acquire a pair anywhere in the level box."""
    v = prod(1+2*M*t for t in TAILS)
    step = Fraction(2*M*(2*1_087_000**8+2_140_758_220_993), v)
    # T + step*S < M/100, S >= 5. Four other λ entries cost at least four.
    limit = ceil(Fraction(M, 100)-5*step)-1
    assert limit == 2615
    pair_limit = limit-4
    assert 24*(limit-5) < 11*M and 95*M+24*(limit-5) < MIN_P
    # Thus b_i is never 0 or ±M. The full-box level radius is at least
    # q_h, so a leading word can contain at most one unit tail.
    smallest = 1+2*M*min(TAILS)
    assert smallest+2*(smallest//2) > 2**31
    assert 3*M*max(TAILS) < 2**31 < 4*M*min(TAILS)

    # If i is shifted, clear both denominators. Up to overall sign the
    # equation is ±u λ_i ± w λ_j = a M (i−P)(j−P) modulo p.
    assert 2*24*95*pair_limit < MIN_P//2
    remaining = []
    for field in FIELDS:
        p = 1+2*M*field
        for i, j, h in permutations(TAILS, 3):
            for a, b in ((1, 1), (1, 2), (2, 1)):
                u = a*(i-h)*(j-field)
                w = b*(j-h)*(i-field)
                d = (a*M*(i-field)*(j-field)+p//2) % p-p//2
                if abs(d) <= pair_limit*max(abs(u), abs(w)) and d % gcd(u, w) == 0:
                    remaining.append((field, i, j, h, a, b, u, w, d))
    assert remaining == [(2010, 2097, 2102, 2081, 1, 2, 1472, 3654, -9437186)]
    *_, u, w, d = remaining[0]
    # A witness at sum 3322 stops the search once x reaches 3322.
    sums = []
    for x in range(1, 3322):
        for sign in (-1, 1):
            y, rem = divmod(abs(d+sign*u*x), abs(w))
            if not rem and y:
                sums.append((x+y, x, y))
    assert min(sums) == (3322, 527, 2795) and pair_limit < 3322
    print("Shifted pair tests, survivors of size and gcd, least required sum, budget",
          5*6*5*4*3, len(remaining), min(sums)[0], pair_limit)


def primitive(values):
    """Canonical primitive vector modulo overall sign, or () on zero."""
    g = gcd(*values)
    if not g:
        return ()
    if next(x for x in values if x) < 0:
        g = -g
    return tuple(x//g for x in values)


def spaces():
    """Represent a rank-three row space by complementary signed minors."""
    words = [r for r in product(range(-2, 3), repeat=5)
             if sum(map(abs, r)) <= 3 and r == primitive(r)]
    assert len(words) == 105
    # By Hadamard every 3x3 minor has magnitude <= sqrt(5)^3 < 12.
    # Proportionality of two minor lists lifts by cross multiplication.
    assert 2*12**2 < MIN_P
    # Each pair of columns must extend to an independent triple. Otherwise
    # one column is zero or two are parallel. Nonzero column entries have
    # magnitude 1 or 2, so that would force a forbidden short pair.
    extensions = [[k for k, triple in enumerate(REST) if i in triple and j in triple]
                  for i, j in PAIRS]
    result = set()
    for x, y, z in combinations(words, 3):
        if any(not (x[i] or y[i] or z[i]) for i in SLOTS):
            continue
        minors = []
        for (i, j), (a, b, c) in zip(PAIRS, REST, strict=True):
            det = (x[a]*(y[b]*z[c]-y[c]*z[b])
                   +x[b]*(y[c]*z[a]-y[a]*z[c])
                   +x[c]*(y[a]*z[b]-y[b]*z[a]))
            minors.append(-det if (i+j) % 2 else det)
        if all(any(minors[k] for k in pos) for pos in extensions):
            result.add(primitive(minors))
    # A lower-rank representation could be extended by coordinate units.
    # In fact two short words can cover at most four slots without an
    # equal/doubled pair: each can have at most one private coordinate.
    assert len(result) == 13_920
    return result


def shape(normal):
    return tuple(sorted(abs(x) for x in normal if x))


def certificate(key):
    """Rows of the skew matrix of complementary minors span the annihilator."""
    matrix = [[0]*5 for _ in SLOTS]
    for (i, j), value in zip(PAIRS, key, strict=True):
        matrix[i][j] = value
        matrix[j][i] = -value
    candidates = {primitive(row) for row in matrix}
    candidates.discard(())
    # A triple relation vanishes on two slots, hence lies along one of
    # these rows. A zero skew row corresponds to an identically zero slot
    # of the annihilator. Two such zero rows would permit a normal of
    # support two, already excluded. Use the other vanishing position.
    ordered = sorted(candidates, key=lambda n: (len(shape(n)), sum(shape(n)), shape(n), n))
    return ordered[0], ordered[1]


def classify(keys):
    seen = set()
    first = set()
    second = set()
    counts = Counter()
    sizes = Counter()
    for key in sorted(keys):
        if key in seen:
            continue
        a, b = certificate(key)
        orbit = set()
        # Fix the first coordinate's sign. Negating all five preserves a space.
        for perm in permutations(SLOTS):
            for signs in product((1, -1), repeat=4):
                indices = tuple(zip(perm, (1, *signs), strict=True))
                x = tuple(a[i]*s for i, s in indices)
                y = tuple(b[i]*s for i, s in indices)
                first.add(primitive(x))
                second.add(primitive(y))
                orbit.add(primitive([x[i]*y[j]-x[j]*y[i] for i, j in PAIRS]))
        assert key in orbit and orbit.isdisjoint(seen) and orbit <= keys
        seen.update(orbit)
        sizes[len(orbit)] += 1
        counts[len(shape(a))] += len(orbit)
        print("Normals, labeled spaces", a, b, len(orbit))
    assert seen == keys and counts == {3: 12960, 4: 960}
    assert sizes == {240: 2, 480: 2, 960: 9, 1920: 2}
    print("Orbits, labeled spaces, size frequencies", sum(sizes.values()), len(seen), sorted(sizes.items()))
    by_shape = Counter(map(shape, first))
    assert by_shape == {(1, 1, 1): 40, (1, 1, 2): 120, (1, 2, 2): 120, (1, 1, 1, 1): 40}
    assert len(first | second) == 880
    print("First filter by shape", sorted(by_shape.items()))
    print("All normals, spaces with and without a triple", len(first | second), counts[3], counts[4])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact checks")
    no_shifted_pair()
    classify(spaces())
