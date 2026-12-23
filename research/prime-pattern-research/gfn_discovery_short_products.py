"""Check compact integer products and the price of rescaling the GFN transform."""

from argparse import ArgumentParser
from collections import Counter, deque
from contextlib import redirect_stdout
from fractions import Fraction
from math import ceil, gcd
from random import Random

from flint import fmpz

from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_discovery_phase_common import minimum
from gfn_skip_twiddle_cut import solve


R = 1 << 32
ORDER = 1 << 19
FIELDS = PRIMES[:6]
SPECIAL = 825_753_601


def low(x):
    return (x+R//2) % R-R//2


def signed_class(x, q):
    a = x % q
    return min(a, q-a)


def root(q):
    g = next(i for i in range(2, 100) if pow(i, (q-1)//2, q) == q-1)
    beta = pow(g, (q-1)//ORDER, q)
    assert pow(beta, ORDER//2, q) == q-1
    return beta


def word_check(q, rng):
    """Check the inequalities and all signed exceptional product witnesses."""
    h = q//2
    width = 3*q//2
    block = R//ORDER
    d = (q-1)//ORDER
    assert fmpz(q).is_prime() and q == 1+d*ORDER
    assert (2-q)*q % R == 1
    assert width < R//2-2 and 2*q+1+width < R and width < 2*(q-1)
    assert 2*width < 3*q and 2*width+1 < R
    assert q < R//2-1 < R//2+1 < 3*q
    limit = R//(q-1)
    assert 3 <= limit <= 5 and R % (q-1)

    # Independently check the largest gap in a full block of the low word
    # orbit. Translation covers every bias and every starting position.
    largest = 0
    distance = q-2*block
    for m in range(1, (R//2+1)//q+1):
        # Nonzero j=|(r-v)/m|. The zero case gives a slope divisible by q.
        for j in range(1, (2*R//(q-1)+1)//m+1):
            for branch in range(m):
                t = low(j*(2-q)+branch*(R//m))
                assert t and (m*q*t-m*j) % R == 0
                mesh = gcd(j*d-branch*(block//m), block)*ORDER
                gap_cap = mesh+2*j*block
                if q in FIELDS:
                    orbit = sorted(t*i % R for i in range(block))
                    gap = max(b-a for a, b in zip(orbit, orbit[1:]+[R], strict=True))
                    assert gap <= gap_cap
                largest = max(largest, gap_cap)
                # Use this inequality only for a nonzero integer r.
                assert max(1, m*j-1)*distance > 2*gap_cap
                assert distance*R+(q*m-1)*(R-2*gap_cap)-2*R > width*R

    checks = 0
    for j in range(-limit-1, limit+2):
        if not j:
            continue
        t = low(-j*(2-q))
        v = 1 if j > 0 else -1
        assert (q*t+j) % R == 0 and abs(v-j)*h < R//2
        slope = (q*t+j)//R
        assert R*slope % q == j % q
        window = block if q in FIELDS else 64
        inputs = set(range(-h, -h+window)) | set(range(h+1-window, h+1))
        inputs.update(rng.randrange(-h, h+1) for _ in range(window//2))
        inputs.update(range(-8, 9))
        for y in inputs:
            z = low(t*y)
            actual = (q*z+v*y+R//2)//R
            assert abs(actual) <= h+1
            assert actual == slope*y-q*((t*y-z)//R)
            assert (R*actual-j*y) % q == 0
        checks += len(inputs)

    # Dropping the signed linear addend breaks the largest slope.
    top = limit+1
    t = low(-top*(2-q))
    assert (R*((q*low(t*h)+R//2)//R)-top*h) % q != 0
    # r=0 can have a nonzero change in the high-word increments.
    t = low(2-q)
    for y in (-h, -1, 0, 1, h):
        out = ((q+1)*low(t*y)-y+R//2)//R
        assert (R*out+y) % q == 0
    return largest, checks


def exceptional(q):
    return [j*pow(R, -1, q) % q for j in range(1, R//(q-1)+2)]


def root_census(q, weights):
    """Visit all natural roots modulo signs, including the unit."""
    beta = root(q)
    discounts = {signed_class(a, q) for a in weights}
    assert len(discounts) == 4
    assert all(pow(a*b, ORDER, q) != 1 for a in weights for b in weights)
    x = 1
    for _ in range(ORDER//2):
        assert signed_class(x, q) not in discounts
        x = x*beta % q
    assert x == q-1


def word_ball(q, weights, depth):
    """Shortest nontrivial signed root relations with inverses allowed."""
    steps = weights+[pow(x, -1, q) for x in weights]
    layer = {1: ()}
    seen = {1}
    first = {}
    for distance in range(1, depth+1):
        following = {}
        for x, path in layer.items():
            for step in steps:
                y = signed_class(x*step, q)
                if y not in seen:
                    seen.add(y)
                    following[y] = path+(step,)
        layer = following
        for value, path in layer.items():
            if pow(value, ORDER, q) == 1:
                exponent = next(k for k in range(2, 20) if pow(value, 1 << k, q) == 1)
                first.setdefault(exponent, (distance, path))
    return first


def period(key, q, size):
    x = 1
    for length in range(1, size+1):
        x = x*key % q
        if x == 1:
            return length
    raise AssertionError("Coset period exceeds group size")


def section(q, weights, *, interleaved=False):
    """First representatives in breadth-first order on the quotient by roots."""
    size = (q-1)//ORDER
    two = period(pow(2, ORDER, q), q, size)
    third = period(pow(weights[2], ORDER, q), q, size)
    chain = min(Fraction(two-32, 2*two), Fraction(third-1, 2*third))
    if q in FIELDS:
        assert chain > Fraction(1, 3)

    steps = weights+[pow(v, -1, q) for v in weights]
    edges = [(v, pow(v, ORDER, q)) for v in steps]
    n = len(weights)
    order = edges
    if interleaved:
        order = [item for pair in zip(edges[:n], edges[n:], strict=True) for item in pair]
    reps = {}
    seed = 0
    while len(reps) < size:
        seed += 1
        assert seed < q
        start = pow(seed, ORDER, q)
        if start in reps:
            continue
        reps[start] = seed
        todo = deque([start])
        while todo:
            key = todo.popleft()
            for v, jump in order:
                dest = key*jump % q
                if dest not in reps:
                    reps[dest] = reps[key]*v % q
                    todo.append(dest)
    assert len(reps) == size
    assert all(pow(x, ORDER, q) == key for key, x in reps.items())
    hits = [sum(signed_class(x*v, q) == signed_class(reps[key*jump % q], q)
                for key, x in reps.items()) for v, jump in edges]
    assert hits[:n] == hits[n:]
    if q in FIELDS:
        assert 2*min(hits) > size
        print(q, "periods, cosets, aligned", two, third, size, hits[:n])
    return reps, Fraction(min(hits), size)


def repair(q, weights, reps):
    """Improve the least-covered generators by changing one lift at a time."""
    size = len(reps)
    target = ceil(Fraction(53*size, 100))
    index = {v*v % q for v in reps.values()}  # Squares identify residues up to sign.
    hits = [sum((v*w)**2 % q in index for v in reps.values()) for w in weights]
    print(q, "before lift changes", hits)
    neighbors = []
    for j, w in enumerate(weights):
        for step in (w, pow(w, -1, q)):
            neighbors.append((j, pow(step, ORDER, q), pow(step, -1, q)))

    def penalty(i, change):
        return max(0, target-hits[i]-change)**2

    for _ in range(8):
        changed = False
        for key, value in reps.items():
            votes = {}
            for i, jump, inverse in neighbors:
                candidate = signed_class(reps[key*jump % q]*inverse, q)
                counts = votes.setdefault(candidate, [0]*len(weights))
                counts[i] += 1
            current = signed_class(value, q)
            prior = votes.get(current, [0]*len(weights))
            score = sum(penalty(i, 0) for i in range(len(weights)))
            choice = current
            for candidate, row in votes.items():
                cost = sum(penalty(i, n-prior[i]) for i, n in enumerate(row))
                if cost < score:
                    score, choice = cost, candidate
            if choice != current:
                reps[key] = choice
                for i, n in enumerate(votes[choice]):
                    hits[i] += n-prior[i]
                changed = True
            if 2*min(hits) > size:
                break
        if not changed or 2*min(hits) > size:
            break
    # Recompute from the new table by following the actual field products.
    assert all(pow(x, ORDER, q) == key for key, x in reps.items())
    for i, w in enumerate(weights):
        for step in (w, pow(w, -1, q)):
            actual = 0
            for v in reps.values():
                y = v*step % q
                z = reps[pow(y, ORDER, q)]
                actual += y == z or y == q-z
            assert actual == hits[i]
    print(q, "after lift changes", hits)
    return Fraction(min(hits), size)


def variable_check(q, weights):
    short_roots = [j for j, v in enumerate(weights, 1) if pow(v, ORDER, q) == 1]
    if q == SPECIAL:
        assert short_roots == [1, 2, 4] and section(q, weights)[1] == 0
        return None
    assert not short_roots and all(pow(x*y, ORDER, q) != 1 for x in weights for y in weights)
    best = Fraction(0)
    best_reps = None
    for interleaved in (False, True):
        for seq in (weights, weights[::-1]):
            for k in range(len(seq)):
                reps, p = section(q, seq[k:]+seq[:k], interleaved=interleaved)
                if p > best:
                    best, best_reps = p, reps
                if 2*p > 1:
                    if k or interleaved or seq != weights:
                        print(q, "alternate order, reversed, rotation, interleaved, fraction",
                              seq != weights, k, interleaved, p)
                    return p
    print(q, "best tested fraction", best)
    return repair(q, weights, best_reps)


def inventory():
    from gfn_discovery_field_forecast import SCREEN42, advance, digest, field_counts
    from gfn_discovery_parity_extremes import active

    with redirect_stdout(None):
        columns, rows, prior = active()
        live, _ = advance(columns, rows, prior, 41)
    assert digest(live) == SCREEN42 and live.sum() == 3_603_715
    count = int(field_counts(columns, rows, live)[VARIABLE.index(SPECIAL)])
    by_row = sum(int(live[i].sum()) for i, row in enumerate(rows) if row.key % SPECIAL == 0)
    by_column = sum(int(live[:, i].sum()) for i, (x, _) in enumerate(columns) if x % SPECIAL == 0)
    assert count == by_row+by_column
    print("Exceptional field, total, by row and column, max quota share", SPECIAL, count,
          by_row, by_column, count/1_591_069)


def special_roots(rng):
    q = SPECIAL
    beta = root(q)
    assert pow(2, 1 << 16, q) == q-1
    targets = {signed_class(v, q) for v in exceptional(q)}
    targets.update(signed_class(pow(v, -1, q), q) for v in list(targets))
    hits = Counter()
    samples = 0
    for depth in range(18):
        first = pow(beta, 1 << (17-depth), q)
        step = first*first % q
        x = first
        for _ in range(1 << depth):
            if signed_class(x, q) in targets:
                hits[depth] += 1
                # The j=1 root works even at the full symmetric signed limit.
                for w in (x, pow(x, -1, q)):
                    j = R*w % q
                    if j not in (1, q-1):
                        continue
                    sign = 1 if j == 1 else -1
                    t = low(-sign*(2-q))
                    tests = [1-R//2, -q, -1, 0, 1, q, R//2-1]
                    tests.extend(rng.randrange(1-R//2, R//2) for _ in range(4096))
                    for y in tests:
                        result = (q*low(t*y)+R//2)//R
                        assert (result-w*y) % q == 0 and abs(result) <= q//2
                    samples += len(tests)
            x = x*step % q
    assert hits == {10: 2, 14: 2, 15: 2}
    assert samples == 2*(4096+7)
    total = 2*sum(n*(1 << (20-depth)) for depth, n in hits.items())
    print("Exceptional field, roots including reciprocals, scalar ceiling, share %",
          q, dict(hits), total, 100*total/(36*11*(1 << 20)))
    print("Full signed-range witnesses sampled", samples)


def graph_check(q, reps, probability, cycle, rng):
    """Test projection on a cycle that cannot make every edge a unit."""
    phases = [1]
    edges = []
    beta = root(q)
    for weight in cycle[:-1]:
        h = pow(beta, rng.randrange(ORDER), q)
        nxt = weight*phases[-1]*pow(h, -1, q) % q
        edges.append((len(phases)-1, len(phases), h))
        phases.append(nxt)
    closing = cycle[-1]*phases[-1] % q
    assert pow(closing, ORDER, q) == 1
    edges.append((len(phases)-1, 0, closing))
    defect = 1
    for _, _, h in edges:
        defect = defect*h % q
    assert signed_class(defect, q) != 1
    # Add fixed phases, sign changes, free edges and arbitrary paid edges.
    for i in range(1, 4):
        phases.append(pow(beta, i, q))
        edges.append((len(phases)-1, 0, (-1)**i*phases[-1] % q))
        edges.append((len(phases)-1, len(phases)-2, pow(beta, 7*i, q)))

    def labels(vector):
        inverse = [pow(x, -1, q) for x in vector]
        return [signed_class(h*vector[v]*inverse[u], q) for u, v, h in edges]

    original = labels(phases)
    assert original[:len(cycle)] == [signed_class(v, q) for v in cycle]
    keys = [pow(x, ORDER, q) for x in phases]
    inv = {key: pow(x, -1, q) for key, x in reps.items()}
    counts = [0]*len(edges)
    for key, x in reps.items():
        projected = [p*x*inv[key*k % q] % q for p, k in zip(phases, keys, strict=True)]
        assert projected[0] == 1 and projected[-3:] == phases[-3:]
        actual = labels(projected)
        assert any(v != 1 for v in actual[:len(cycle)])
        for i, value in enumerate(actual):
            counts[i] += value == 1
            if pow(original[i], ORDER, q) == 1:
                assert value == original[i]
    assert min(counts[:len(cycle)]) >= probability*len(reps)
    return len(reps)*len(edges)


def skip_cap(length):
    """Dual bound with at most half the arms skipped at one level."""
    # Normalize per butterfly. Two arms following every skip must be treated.
    credit = Fraction(1)
    total = 0
    for _ in range(length):
        total += credit
        credit = 1-credit/2
    return total


def pricing(probability):
    from gfn_discovery_phase_inverse import endpoints

    q = FIELDS[0]
    h = q//2
    joins, cap = endpoints(q)
    assert 4*h >= R//2 and cap < 2*h and min(joins) >= R//2-h
    assert q+2*((q+3)//4) >= R//2-h
    # Existing prefix and block minima use only ordinary nonunit products.
    assert [minimum(odd) for odd in (False, True)] == [31, 46]
    for start in (5, 9, 13):
        assert [solve(16 << start, odd)[0] for odd in (0, 1)] == [12, 19]
    products = Fraction(77, 2)+3*31
    # First 17 levels, fixed terminal charge of 40 in each direction.
    # Retain the high depth-16 entry, original carry cap and forward input q.
    treatments = 34*16-8*(skip_cap(17)+skip_cap(15))
    per_lane = 80+2*products+2*treatments
    full = ceil(per_lane*45056)
    print("Fixed cuts, products per direction, treatments both, price, floor, maximum cut %",
          products, treatments, per_lane, full, 100*(1-full/52625408))

    # No intermediate reset. Fix forward input and inverse output scales.
    n = 1 << 18
    rectangles = Fraction(1, 32)+sum(Fraction(18//r+1, 2**(r+1)) for r in range(5, 19))
    ordinary = ceil(n*(Fraction(53, 8)+rectangles))
    assert ordinary == 1_775_359
    print("Whole graph, reference products, paired and one-way discount penalties",
          ordinary, float(2*probability-1), float(3*probability-1))
    for direction, free in (("forward", 18), ("inverse", 16)):
        treatment = 18*n-(n//2)*skip_cap(free)
        assert treatment.denominator == 1
        expensive = ceil((ordinary-(1-probability)*treatment)/probability)
        assert expensive > 0
        print(direction, "min treated, joint price floor", treatment, 2*treatment+expensive)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", action="store_true")
    if parser.parse_args().inventory:
        inventory()
        return
    rng = Random(20261222811)
    words = edges = 0
    probabilities = []
    for q in FIELDS:
        gap, checked = word_check(q, rng)
        words += checked
        weights = exceptional(q)
        root_census(q, weights)
        depth = 33 if q == FIELDS[0] else 16
        relations = word_ball(q, weights, depth)
        length, cycle = min(relations.values())
        print(q, "gap cap, first relation, order exponents", gap, length,
              {k: v[0] for k, v in relations.items()})
        if q == FIELDS[0]:
            assert length == 12 and min(relations) > 6
        reps, probability = section(q, weights)
        probabilities.append(probability)
        edges += graph_check(q, reps, probability, cycle, rng)
    print("Word cases, graph edge cases, worst unit probability", words, edges, min(probabilities))
    assert max(probabilities) < 1
    pricing(probabilities[0])
    variable = {}
    sizes = Counter()
    for q in VARIABLE:
        words += word_check(q, rng)[1]
        weights = exceptional(q)
        sizes[len(weights)] += 1
        if (p := variable_check(q, weights)) is not None:
            variable[q] = p
    assert len(variable) == 57 and min(variable.values()) > Fraction(1, 2)
    print("Extra fields, menu sizes, minimum fraction and field, total word checks",
          len(VARIABLE), sizes, min((p, q) for q, p in variable.items()), words)
    special_roots(rng)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable integer checks")
    main()
