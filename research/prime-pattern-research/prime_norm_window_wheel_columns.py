"""Two replies for a wrapped line, with exact finite-mask probability checks."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod

from prime_norm_window_wheel_wrap import COST, P1_HI, P1_LO, YEAR

LOW = F(P1_LO)*F(999999, 1000000)
HIGH = F(P1_HI)*F(1000001, 1000000)
FIVE = ((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 1))


def table(columns, chosen):
    if columns == 5 and chosen == 2:
        return FIVE
    return tuple(tuple((chosen*k+j) % columns for j in range(chosen)) for k in range(8))


def selection(probabilities, masks):
    none = prod(1-p for p in probabilities)
    single = none*sum(p/(1-p) for p in probabilities)
    even = (1+prod(1-2*p for p in probabilities))/2
    return single*sum(even**k for k in range(masks))


def coefficients(columns, chosen, masks, degree):
    choices = table(columns, chosen)
    rates = sorted({F(sum(j in pair for pair in choices), 8) for j in range(columns)})
    limit = 3 if degree == 1 else 7
    floor = [min(selection(p, masks) for p in combinations_with_replacement(rates, k))
             for k in range(1, limit+1)]+[F(0)]
    return envelope(columns, chosen, floor)


def envelope(columns, chosen, floor):
    limit = len(floor)-1
    # At positive count k the minorant is k*(a-b*(k-1)).
    heights = [g/(k+1) for k, g in enumerate(floor)]
    vertices = []
    rows = 2**22//chosen
    n = rows*columns
    for left, right in combinations(range(limit+1), 2):
        b = (heights[left]-heights[right])/(right-left)
        a = heights[left]+left*b
        if b < 0 or any(a-k*b > g for k, g in enumerate(heights)):
            continue
        gross = a*n*LOW - b*n*(n-1)*HIGH**2
        vertices.append((gross, a, b))
    gross, a, b = max(vertices)
    assert a <= 1 and a <= limit*b
    for k, g in enumerate(floor, 1):
        assert k*(a-b*(k-1)) <= g <= 1
    collisions = rows*comb(columns, 2)*HIGH**2
    net = gross-collisions-F(2002, 10**6)-n*F(P1_HI)/2**23-F(1, 2**59)-F(1, 2**259)
    return net, a, b, floor, collisions


def row_controls(stats):
    for bits, degree, through in ((3, 1, 3), (4, 2, 7)):
        terms = [sum(1 << j for j in subset) for d in range(degree+1)
                 for subset in combinations(range(bits), d)]
        vectors = [sum((x & term == term) << j for j, term in enumerate(terms))
                   for x in range(2**bits)]
        for count in range(1, through+1):
            for subset in combinations(vectors, count):
                total = 0
                for v in subset:
                    total ^= v
                assert total
                stats["independent subsets"] += 1
        if degree == 1:
            assert vectors[0] ^ vectors[1] ^ vectors[2] ^ vectors[3] == 0
    for cols, chosen in ((2, 1), (3, 1), (4, 2), (5, 2), (6, 2)):
        lookup = table(cols, chosen)
        assert all(len(set(pair)) == chosen for pair in lookup)
        multiplicity = [sum(j in pair for pair in lookup) for j in range(cols)]
        assert max(multiplicity)-min(multiplicity) <= 1
        for count in (1, 2, 3):
            for pattern in combinations_with_replacement(range(cols), count):
                events = Counter()
                for tags in product(lookup, repeat=count):
                    events[sum(col in tag for col, tag in zip(pattern, tags))] += 1
                even = sum(v for k, v in events.items() if k % 2 == 0)
                trials = 8**count
                for masks in (2, 3, 4):
                    wins = sum(events[1]*even**j*trials**(masks-1-j) for j in range(masks))
                    assert F(wins, trials**masks) == selection(
                        [F(multiplicity[c], 8) for c in pattern], masks)
                    stats["pattern laws"] += 1
    for size, rows in ((1, (0,)), (2, (0, 1)), (3, (0, 1, 2)), (3, (0, 0, 1))):
        marks = [(row, col) for col, row in enumerate(rows)]
        outcomes = []
        for tags in product(FIVE, repeat=len(set(rows))):
            marked = [(row, tags[row].index(col)) for row, col in marks if col in tags[row]]
            output = 0
            for row, label in marked:
                output ^= 2*row+label
            recovered = (output//2, tags[output//2][output % 2]) if output//2 < len(tags) else None
            if len(marked) == 1:
                assert recovered in marks
            outcomes.append((len(marked), recovered))
        for first in {(k, i) for k, i in outcomes}:
            for second in outcomes:
                selected = first if first[0] % 2 else second
                if selected[0] == 1:
                    assert selected[1] in marks
                if first[0] % 2 == second[0] % 2 == 0:
                    stats["unobserved even"] += 1
                stats["omitted parity branches"] += 1
        if len(set(rows)) != size:
            stats["repeated-row outcomes"] += len(outcomes)
    for j in range(5):
        for flag in (None, 1):
            truth = [int(j in pair) if flag is None else int(pair[flag] == j) for pair in FIVE]
            coeff = truth[:]
            for bit in (1, 2, 4):
                for mask in range(8):
                    if mask & bit:
                        coeff[mask] ^= coeff[mask ^ bit]
            for word, value in enumerate(truth):
                assert sum(c for mask, c in enumerate(coeff) if word & mask == mask) % 2 == value
                stats["truth table checks"] += 1
            stats["degree three functions"] += coeff[7]
    assert stats["degree three functions"]


def price():
    for degree in (1, 2):
        for masks in (2, 3, 4):
            results = []
            for chosen, columns in ((1, 2), (1, 3), (2, 4), (2, 5), (2, 6)):
                law = coefficients(columns, chosen, masks, degree)
                results.append((law[0], columns, chosen, law[1:]))
            print("degree, masks", degree, masks,
                  [(c, d, round(float(net), 9)) for net, c, d, _ in results])
            net, c, d, (a, b, floor, loss) = max(results)
            print("best", c, d, float(net), a, b, [round(float(v), 6) for v in floor],
                  "pair debit", float(loss))
            n = 2**22//d*c
            room = F(YEAR-COST)-9400-n*F(10003, 10**7)
            print("slots, seconds left, per bit", n, float(room), float(room/(21+masks)))
    for deg in (2, 4, 7):
        print("row degree, monomials, intervals per horizontal",
              deg, sum(comb(21, k) for k in range(deg+1)),
              10*sum(comb(21, k)*2**k for k in range(deg+1)))


def first_singleton(laws):
    win, reach = F(0), F(1)
    for probabilities in laws:
        win += reach*selection(probabilities, 1)
        reach *= (1+prod(1-2*p for p in probabilities))/2
    return win


def ternary():
    for width in (3, 4, 5):
        counts = Counter(i % 3 for i in range(2**width))
        base = [F(counts[j], 2**width) for j in range(3)]
        for mode in ("fixed", "rotated", "shuffled"):
            floor = []
            for k in range(1, 8):
                probabilities = []
                for columns in combinations_with_replacement(range(3), k):
                    laws = [[base[(c+shift) % 3] for c in columns] for shift in range(3)]
                    if mode == "fixed":
                        value = selection(laws[0], 3)
                    elif mode == "rotated":
                        value = first_singleton(laws)
                    else:
                        single = sum(selection(law, 1) for law in laws)/3
                        even = sum((1+prod(1-2*p for p in law))/2 for law in laws)/3
                        value = single*(1+even+even**2)
                    probabilities.append(value)
                floor.append(min(probabilities))
            result, a, b, _, _ = envelope(3, 1, floor+[F(0)])
            print("ternary", width, mode, round(float(result), 12),
                  "a,b", a, b, [round(float(g), 6) for g in floor])
            if width == 3 and mode == "rotated":
                for k in (1, 2, 3):
                    for cols in product(range(3), repeat=k):
                        laws = [[base[(c+j) % 3] for c in cols] for j in range(3)]
                        assert first_singleton(laws) >= floor[k-1]
    for columns in (3, 4):
        floor = [selection([F(1, columns)]*k, 3) for k in range(1, 8)]
        result, a, b, _, _ = envelope(columns, 1, floor+[F(0)])
        print("uniform", columns, float(result), a, b)
    for degree in (3, 4, 5):
        print("ternary mask bits, monomial count, rectangle bound", degree,
              sum(comb(22, j) for j in range(2*degree+2)),
              6*sum(comb(22, j)*2**j for j in range(2*degree+2)))


def relation_types(k):
    yield ()
    if k >= 4:
        yield (15,)
    if k == 6:
        yield (63,)
        yield (15, 51)


def syndrome(word, relations):
    out = []
    for dep in relations:
        val = 0
        for j, symbol in enumerate(word):
            if dep >> j & 1:
                val ^= symbol
        out.append(val)
    return tuple(out)


def affine_floor(masks):
    floor = []
    for k in range(1, 7):
        worst = None
        for equations in relation_types(k):
            counts = Counter()
            for errors in product(range(4), repeat=k):
                counts[syndrome(errors, equations), errors.count(0)] += 1
            for rhs in product(range(4), repeat=len(equations)):
                total = 4**(k-len(equations))
                assert sum(counts[rhs, i] for i in range(k+1)) == total
                single = F(counts[rhs, 1], total)
                even = F(sum(counts[rhs, i] for i in range(0, k+1, 2)), total)
                win = single*sum(even**i for i in range(masks))
                if worst is None or win < worst[0]:
                    worst = win, equations, rhs, single, even
        floor.append(worst[0])
        print("affine worst", masks, k, *worst)
    return floor+[F(0)]


def cube_laws(stats):
    """Compare real row evaluations with the complete additive syndrome count."""
    lines = []
    for u, v in product(range(16), repeat=2):
        lines.append([((u & (8+x)).bit_count() % 2) + 2*((v & (8+x)).bit_count() % 2)
                      for x in range(8)])
    for k in range(1, 7):
        for rows in combinations(range(8), k):
            rel = []
            for subset in range(1, 1 << k):
                check = 0
                for j, row in enumerate(rows):
                    if subset >> j & 1:
                        check ^= 8+row
                if not check:
                    rel.append(subset)
            assert len(rel) in (0, 1, 3)
            assert all(d.bit_count() in (4, 6) for d in rel)
            if len(rel) == 3:
                assert sorted(d.bit_count() for d in rel) == [4, 4, 4]
                assert rel[0] ^ rel[1] == rel[2]
            responses = Counter(tuple(line[j] for j in rows) for line in lines)
            assert len(responses) == 4**(k-min(len(rel), 2))
            assert len(set(responses.values())) == 1
            assert all(not any(syndrome(values, rel)) for values in responses)
            stats["affine cubes"] += 1
            if k == 4 and rel:
                assert responses[(0, 0, 0, 0)]*4**4 != len(lines)
                stats["dependent rectangles"] += 1
    # All supports through four in two rows, including same-row coincidences.
    for k in range(1, 5):
        for support in combinations(range(8), k):
            for tags in product(range(4), repeat=2):
                marked = [rank for rank in support if tags[rank % 2] == rank//2]
                message = sum(rank % 2 for rank in marked) % 2
                proposal = 2*tags[message]+message
                if len(marked) == 1:
                    assert proposal == marked[0]
                stats["column retrievals"] += 1
    assert stats["dependent rectangles"]


def four_columns():
    for masks in (2, 3):
        for law, floor in (("affine", affine_floor(masks)),
                           ("quadratic", [selection([F(1, 4)]*k, masks)
                                          for k in range(1, 8)]+[F(0)])):
            net, a, b, _, loss = envelope(4, 1, floor)
            print("four-column law", law, masks, float(net), a, b, float(loss))
            for i, lower in enumerate(floor, 1):
                assert i*(a-(i-1)*b) <= lower
    print("degree-three monomials, rectangles", sum(comb(22, j) for j in range(4)),
          8*sum(comb(22, j)*2**j for j in range(4)))
    budget = F(YEAR-COST)-9400-2**24*F(10003, 10**7)
    print("calendar four columns", float(budget), float(budget/24))


def multiply_masks(left, right):
    """Squarefree product of Boolean polynomials in the rank bits."""
    out = set()
    for a, b in product(left, right):
        out.symmetric_difference_update({a | b})
    return out


def selector(row_bits, seed):
    # Both random affine equalities must hold for the designated column.
    constant = 1 << row_bits
    terms = {0}
    for bit, word in enumerate(seed):
        linear = {1 << j for j in range(row_bits) if word >> j & 1}
        if not word & constant:
            linear.add(0)
        linear.add(constant << bit)
        terms = multiply_masks(terms, linear)
    return terms


def column_value(row_bits, seed, row):
    return sum((((row | 1 << row_bits) & word).bit_count() % 2) << j
               for j, word in enumerate(seed))


def coded_reader(marked, row_bits, seeds, stats):
    """Evaluate both replies from parity moments and compare to direct XOR."""
    terms = [selector(row_bits, seed) for seed in seeds]
    polys = [terms[0], terms[1]]
    polys += [multiply_masks(poly, {1 << j}) for poly in terms for j in range(row_bits)]
    monomials = set.union(*polys)
    assert all(m.bit_count() <= 3 for m in monomials)
    odd = {m for m in monomials if sum(i & m == m for i in marked) % 2}
    row_mask = (1 << row_bits)-1
    included = [[i for i in marked
                 if column_value(row_bits, seed, i & row_mask) == i >> row_bits]
                for seed in seeds]
    control = [len(group) % 2 for group in included[:2]]
    reply = [len(p & odd) % 2 for p in polys[:2]]
    assert control == reply
    chosen = next((j for j, value in enumerate(reply) if value), 2)
    start = 2+chosen*row_bits
    second = polys[start:start+row_bits]
    row = sum((len(p & odd) % 2) << j for j, p in enumerate(second))
    simple = 0
    for rank in included[chosen]:
        simple ^= rank & row_mask
    assert row == simple
    rank = row | (column_value(row_bits, seeds[chosen], row) << row_bits)
    if len(included[chosen]) == 1:
        assert rank == included[chosen][0]
    stats["cubic deletions changed"] += any(
        sum(m.bit_count() == 3 for m in p & odd) % 2 for p in second)
    stats["empty third"] += not included[chosen]
    stats["true singleton returns"] += len(included[chosen]) == 1
    stats["two-round decodes"] += 1


def reader_checks(stats):
    from random import Random
    from prime_norm_window_wheel_wrap import sweep

    rng = Random(20261220)
    for bits, period in ((2, 17), (3, 37)):
        n = 4 << bits
        base, stride = 7, 2
        end = base+period*stride
        xs = sorted(((2*x*x+x, x) for x in range(-12, 13)), reverse=True)
        zs = sorted((9*z*z-2*z, z) for z in range(-12, 13))
        # Count canonical positive norm pairs independently, without signed indices.
        counts = {}
        for level in range(base, end, stride):
            label = 72*level+17
            counts[level] = sum(a*a+2*b*b == label for a in range(1, 80) for b in range(1, 58))
        for v, w in product(range(period), repeat=2):
            hits = sweep(base, stride, v, w, period, n, xs, zs, stats)
            actual = Counter(i for i, _, _ in hits)
            assert all(actual[i] == counts[base+stride*((v+i*w) % period)] for i in range(n))
            odd = [i for i in actual if actual[i] % 2]
            stats["even cancellations"] += sum(val//2 for val in actual.values())
            seeds = [[rng.getrandbits(bits+1) for _ in range(2)] for _ in range(3)]
            coded_reader(odd, bits, seeds, stats)
    for size in (0, 1, 2, 3, 4, 7, 11):
        ranks = [0, 2**24-1]+[rng.getrandbits(24) for _ in range(12)]
        for _ in range(2):
            seeds = [[rng.getrandbits(23) for _ in range(2)] for _ in range(3)]
            coded_reader(ranks[:size], 22, seeds, stats)
    assert all(stats[name] for name in ("even cancellations", "cubic deletions changed",
                                        "true singleton returns", "empty third"))


if __name__ == "__main__":
    stats = Counter()
    row_controls(stats)
    cube_laws(stats)
    reader_checks(stats)
    print(dict(stats))
    price()
    ternary()
    four_columns()
