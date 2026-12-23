"""Check early Lucas-Lehmer endpoints and the signed weight of earlier states."""

from collections import Counter, deque
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt

TARGET = 334_424_399
KNOWN = (3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279)


def prime_exponent(p):
    return all(p % j for j in range(2, isqrt(p) + 1))


def length_budget(rows, mass):
    """Floor of rows*log2(1+mass/rows), with directed integer division."""
    if rows == 0:
        return 0
    return (((mass + rows)**rows) // rows**rows).bit_length() - 1


def two_step_refinement():
    """At weight 22, bound the gaps after selecting same-position rows first."""
    weight = 22
    mass = weight**2 + 3
    assert (comb(weight+2, 2)+1) * (mass.bit_length()-1) < TARGET
    ceilings = []
    for ties in range(weight + 1):
        # Nonzero outgoing carry needs 2^gap strictly below 4*(ties+1).
        max_gap = (4*(ties+1) - 1).bit_length() - 1
        positive = weight + 1 - ties
        total = min(max_gap * positive, length_budget(positive, mass))
        ceilings.append((2*total + 2) * (1 << (weight-1)))
    assert max(ceilings) == 322_961_408 < TARGET
    print("Weight 22, ranks, largest adjusted minor", len(ceilings), max(ceilings))


@cache
def bounds(weight, steps):
    """Return separate thresholds on p for a long gap and a rational lift."""
    assert steps >= 2 and weight > 0
    degree = 1 << (steps - 1)
    mass = weight
    for _ in range(steps - 1):
        mass = mass * mass + 2
    mass += 1
    sites = comb(weight + degree, degree) + 1
    gap = sites * (mass.bit_length() - 1)
    rows = weight + 1
    length = length_budget(rows, mass)
    lift = degree**weight * (length + 1)
    return gap, lift


def cutoff(p, steps):
    weight = 1
    while max(bounds(weight, steps)) < p:
        weight += 1
    return weight - 1


def minimum_weight(x, p):
    """Minimize the number of nonzero signed bits with a circular carry."""
    answer = p + 1
    for start in (0, 1):
        costs = {start: 0}
        for i in range(p):
            updated = {}
            for incoming, cost in costs.items():
                total = ((x >> i) & 1) + incoming
                for outgoing in (0, 1):
                    digit = total - 2 * outgoing
                    if abs(digit) <= 1:
                        updated[outgoing] = min(updated.get(outgoing, p+1), cost + abs(digit))
            costs = updated
        answer = min(answer, costs.get(start, p+1))
    assert answer <= p
    return answer


def check_weights(p):
    """Shortest paths using every allowed signed rotation, including repeats."""
    modulus = (1 << p) - 1
    moves = [sign << j for sign in (-1, 1) for j in range(p)]
    distance = {0: 0}
    queue = deque([0])
    while queue:
        x = queue.popleft()
        for move in moves:
            y = (x + move) % modulus
            if y not in distance:
                distance[y] = distance[x] + 1
                queue.append(y)
    assert len(distance) == modulus
    assert all(minimum_weight(x, p) == d for x, d in distance.items())
    return len(distance)


def independent_trace(updates, modulus):
    """Trace of (2+sqrt(3))^(2^updates) using two integer coordinates."""
    a, b = 2, 1
    for _ in range(updates):
        a, b = (a*a + 3*b*b) % modulus, (2*a*b) % modulus
    assert (a*a - 3*b*b) % modulus == 1
    return (2*a) % modulus


def endpoints():
    signs = Counter()
    weights = traces = count = 0
    passing = []
    for p in range(3, 1280, 2):
        if not prime_exponent(p):
            continue
        count += 1
        modulus = (1 << p) - 1
        root = 1 << ((p + 1) // 2)
        assert root * root % modulus == 2
        states = deque([4], maxlen=17)
        for _ in range(p - 2):
            states.append((states[-1]**2 - 2) % modulus)
        for left in range(min(3, len(states))):
            assert independent_trace(p-2-left, modulus) == states[-1-left]
            traces += 1
        sign = 0
        if states[-2] == root:
            sign = 1
        if states[-2] == modulus - root:
            sign = -1
        assert bool(sign) == (states[-1] == 0) == (p in KNOWN)
        signs[sign] += 1
        if p == 11:
            assert states[-1] == 1736 and sign == 0
        if sign:
            passing.append(p)
            actual = []
            for left in range(2, len(states)):
                weight = minimum_weight(states[-1-left], p)
                assert weight > cutoff(p, left)
                actual.append(weight)
                weights += 1
            print("Prime exponent, sign, weights at 2..5 left", p, sign, actual[:4])
    assert tuple(passing) == KNOWN and signs[1] and signs[-1]
    print("Exponents, endpoint counts, quadratic traces, earlier weights",
          count, dict(signs), traces, weights)


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    if len(rows) == 2:
        (a, b), (c, d) = rows
        return a*d - b*c
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)


def minors(rows, w, degree, p):
    """Check each ordinary and augmented minor in the small systems."""
    assert w in (1, 2)
    rank = augmented = checked = 0
    for size in range(1, min(len(rows), w + 1) + 1):
        for group in combinations(rows, size):
            for cols in combinations(range(w + 1), size):
                if size == w + 1:
                    det = determinant(group)
                else:
                    det = determinant([tuple(r[i] for i in cols) for r in group])
                checked += 1
                if w not in cols:
                    assert abs(det) <= degree**size
                    if det:
                        rank = size
                else:
                    assert abs(det) <= degree**(size-1) * sum(abs(r[-1]) for r in group)
                    if size == w+1:
                        assert det % (2*p) == 0
                    if det:
                        augmented = size
    return checked, augmented > rank


def relations(p, indices, signs, steps, target_sign):
    """Expand the small polynomial, order the sites, and split at zero carries."""
    w = len(indices)
    origin = (0,) * w
    polynomial = Counter()
    for i, sign in enumerate(signs):
        powers = tuple(int(i == j) for j in range(w))
        polynomial[powers] = sign
    for _ in range(steps - 1):
        square = Counter({origin: -2})
        for a, left in polynomial.items():
            for b, right in polynomial.items():
                square[tuple(x+y for x, y in zip(a, b))] += left*right
        polynomial = square

    terms = []
    for powers, coefficient in polynomial.items():
        if coefficient:
            pos = sum(e*i for e, i in zip(powers, indices)) % p
            terms.append((pos, powers, 0, coefficient))
    terms.append(((p+1)//2, origin, 1, -target_sign))
    terms.sort()
    total = sum(c << i for i, _, _, c in terms)
    wraps, remainder = divmod(total, (1 << p) - 1)
    assert remainder == 0
    mass = sum(abs(c) for _, _, _, c in terms)
    # Remove any empty positions before the first occupied bit.
    first, remainder = divmod(wraps, 1 << terms[0][0])
    assert remainder == 0
    incoming = first
    rows = []
    cost = 0
    for j, (pos, vector, const, coefficient) in enumerate(terms):
        end, nxt, offset, _ = terms[(j+1) % len(terms)]
        gap = end - pos + (p if j+1 == len(terms) else 0)
        carry, remainder = divmod(coefficient + incoming, 1 << gap)
        assert remainder == 0
        if carry or gap == 0:
            cost += (1 << gap) - 1
            row = tuple(b - a for a, b in zip(vector, nxt))
            rhs = 2*gap + const - offset
            assert (sum(2*x*y for x, y in zip(row, indices)) - rhs) % p == 0
            rows.append(row + (rhs,))
        incoming = carry
    assert incoming == first and cost <= mass
    assert p <= max(bounds(w, steps))
    return minors(rows, w, 1 << (steps-1), p)


def small():
    scanned = hits = tested = failures = vertices = 0
    for p in range(3, 32, 2):
        if not prime_exponent(p):
            continue
        if p <= 13:
            vertices += check_weights(p)
        modulus = (1 << p) - 1
        root = 1 << ((p + 1) // 2)
        for w in (1, 2):
            for indices in combinations_with_replacement(range(p), w):
                for signs in product((-1, 1), repeat=w):
                    x = sum(s << i for s, i in zip(signs, indices)) % modulus
                    for steps in range(2, 6):
                        x = (x*x - 2) % modulus
                        scanned += 1
                        if x in (root, modulus-root):
                            hits += 1
                            checks, failed = relations(p, indices, signs, steps,
                                                       1 if x == root else -1)
                            tested += checks
                            failures += failed
    assert failures > 0
    print("Signed weights by BFS, suffixes, hits, minors, failed lifts",
          vertices, scanned, hits, tested, failures)


def main():
    if not __debug__:
        raise RuntimeError("enable all checks")
    assert prime_exponent(TARGET)
    assert cutoff(TARGET, 2) == 21
    two_step_refinement()
    small()
    endpoints()
    print("Target exponent, ordinary steps, shorter steps, bit index",
          TARGET, TARGET-2, TARGET-3, (TARGET+1)//2)
    for steps in range(2, 17):
        weight = cutoff(TARGET, steps)
        reached = bounds(weight, steps) if weight else None
        print("Steps left, excluded weight, bounds, next bounds",
              steps, weight, reached, bounds(weight+1, steps))


if __name__ == "__main__":
    main()
