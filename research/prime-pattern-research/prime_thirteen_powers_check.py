"""Recover the thirteen distinct primes from five power sums, with no symmetry assumed."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import comb, isqrt, prod

CENTER = 15_113_803
STEP = 30_030
LINE = tuple(CENTER + STEP*i for i in range(-6, 7))
DEGREES = range(1, 6)


def moments(values):
    return tuple(sum(x**d for x in values) for d in DEGREES)


def residue_multisets(q, degree=5):
    """Split each sorted 13-tuple immediately after its sixth entry."""
    assert STEP % q == 0 and CENTER % q
    residues = [a for a in range(q) if (CENTER+a) % q]
    left = defaultdict(list)
    for six in combinations_with_replacement(residues, 6):
        key = tuple(value % q for value in moments(six)[:degree])
        left[key].append(six)
    for seven in combinations_with_replacement(residues, 7):
        key = tuple(-value % q for value in moments(seven)[:degree])
        for six in left.get(key, ()):
            if six[-1] <= seven[0]:
                yield six + seven


def survives_lifts(residues, q):
    """On up to two occupied nonzero classes, test a polynomial constant on each lift."""
    nonzero = sorted(set(residues) - {0})
    if not nonzero or len(nonzero) > 2:
        return True
    modulus = 27 if q == 3 else q*q
    if len(nonzero) == 1:
        a, = nonzero

        def polynomial(x):
            return 3*a*x**2 - 2*x**3
    else:
        a, b = nonzero

        def polynomial(x):
            return 3*x**4 - 4*(a+b)*x**3 + 6*a*b*x**2

    # Every replacement has the same sum of this polynomial as LINE.
    for r in set(residues):
        assert all((polynomial(x)-polynomial(r)) % modulus == 0
                   for x in range(r, modulus, q))
    required = sum(polynomial(n-CENTER) for n in LINE)
    return (sum(map(polynomial, residues))-required) % modulus == 0


def restricted_residues():
    # The centered second moment excludes every prime <= 13.
    assert CENTER - isqrt(182*STEP**2) > 13
    for q in (2, 3, 5, 7, 11, 13):
        before = list(residue_multisets(q))
        after = [row for row in before if survives_lifts(row, q)]
        print("Prime, multisets, after polynomial tests", q, len(before), len(after))
        if q < 13:
            assert after == [(0,)*13]
        else:
            sixth = [t for t in after if sum(x**6 for x in t) % 13 == 0]
            assert sixth == [(0,)*13]
            return after


def absolute_limit(scale):
    """Use (B+t)(t²−9)² at the largest absolute offset in units of STEP."""
    # Negate all t if necessary so B occurs. The odd moments still vanish.
    # The sum over the thirteen terms is B times weight. No term is negative.
    reference = tuple(range(-6, 7))
    odd = sum(t*(t*t-9)**2 for t in reference)
    weight = sum((t*t-9)**2 for t in reference)
    assert odd == 0 and weight == 2327
    # 2(B²−9)² <= weight, with B = max |y| / scale.
    upper_square = 9*scale**2 + isqrt(weight*scale**4//2)
    return isqrt(upper_square)


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


def selections(pattern, choices, prefix=()):
    """Emit increasing y within each equal-residue block."""
    if not pattern:
        yield prefix
        return
    for y in choices[pattern[0]]:
        if prefix and prefix[-1] % 13 == pattern[0] and prefix[-1] >= y:
            continue
        yield from selections(pattern[1:], choices, prefix+(y,))


def row_check():
    """An independent check with four sums, via multisets of horizontal changes."""
    def allowed(p):
        return {row for row in residue_multisets(p, 4) if survives_lifts(row, p)}

    for p in (2, 3, 5, 7):
        assert allowed(p) == {(0,)*13}
    at_eleven = allowed(11)
    scale = 210
    limit = 12
    assert scale*143 == STEP
    possible = {x: [i for i, v in enumerate(LINE) if prime(v+x*scale)]
                for x in range(-limit, limit+1)}

    def assign(order, remaining, selected):
        if not order:
            if moments(selected)[:4] == moments(LINE)[:4]:
                yield tuple(sorted(selected))
            return
        x = order[0]
        for i in possible[x]:
            if i in remaining:
                yield from assign(order[1:], remaining-{i}, selected+[LINE[i]+scale*x])

    matches = set()
    considered = 0
    for pattern in allowed(13):
        choices = []
        for r, n in Counter(pattern).items():
            lifts = [x for x in possible if scale*x % 13 == r]
            choices.append(combinations_with_replacement(lifts, n))
        for groups in product(*choices):
            delta = sum(groups, ())
            if sum(delta) or sum(x*x for x in delta) % 286:
                continue
            if tuple(sorted(scale*x % 11 for x in delta)) not in at_eleven:
                continue
            if any(sum(x**k for x in delta) % 143 for k in (3, 4)):
                continue
            if not any(delta):
                matches.add(LINE)
                continue
            considered += 1
            order = sorted(delta, key=lambda x: len(possible[x]))
            matches.update(assign(order, set(range(13)), []))
    print("Four powers, nonzero offset multisets and solutions", considered, len(matches))
    assert matches == {LINE}


def search():
    residue_rows = restricted_residues()
    unit = prod((2, 3, 5, 7, 11))
    scale = STEP//unit
    bound = absolute_limit(scale)
    assert scale == 13 and bound == 85
    choices = defaultdict(list)
    for y in range(-bound, bound+1):
        if prime(CENTER+unit*y):
            choices[y % scale].append(y)
    print("Bound, available primes", bound, sum(map(len, choices.values())))
    target = moments(LINE)
    square_sum = 182*scale**2
    inverse = pow(unit, -1, scale)
    feasible = subsets = left_count = right_count = pairs = 0
    answers = []
    for row in residue_rows:
        pattern = tuple(sorted(x*inverse % scale for x in row))
        size = prod(comb(len(choices[r]), k) for r, k in Counter(pattern).items())
        if not size:
            continue
        feasible += 1
        subsets += size
        table = defaultdict(list)
        for six in selections(pattern[:6], choices):
            key = sum(six), sum(x*x for x in six)
            table[key].append(six)
            left_count += 1
        for seven in selections(pattern[6:], choices):
            right_count += 1
            key = -sum(seven), square_sum-sum(x*x for x in seven)
            for six in table.get(key, ()):
                if pattern[5] == pattern[6] and six[-1] >= seven[0]:
                    continue
                values = tuple(sorted(CENTER+unit*y for y in six+seven))
                assert len(set(values)) == 13
                pairs += 1
                if moments(values) == target:
                    answers.append(values)
    print("Feasible residue patterns, subsets", feasible, subsets)
    print("Sixes, sevens, first-two matches, all-five matches",
          left_count, right_count, pairs, len(answers))
    assert answers == [LINE] and all(map(prime, LINE))
    print("Unique set", answers[0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all assertions")
    search()
    row_check()
