"""Permanent and accidental reuse through six fixed products of the lookup keys."""
from collections import Counter, defaultdict
from decimal import Decimal as D
from fractions import Fraction
from itertools import combinations, groupby, product
from math import comb, gcd

from flint import fmpz

from gfn_family_key_reflection import (
    EARLY, MARGIN, N, SCREEN_SECONDS, SIZE, STEP, STOP, TOTAL, VARIABLE,
    WIDTH, WINDOWS, YEAR, YEARS, _grid,
)


def components(edges):
    graph = defaultdict(set)
    for pairs in edges.values():
        for i, j in pairs:
            graph[i].add(j)
            graph[j].add(i)
    partition = []
    seen = set()
    for i in range(TOTAL):
        if i in seen:
            continue
        component = set()
        pending = {i}
        while pending:
            j = pending.pop()
            component.add(j)
            pending.update(graph[j]-component)
        partition.append(sorted(component))
        seen.update(component)
    print("Pivots, edges, keys touched, components including singletons, recoverable",
          len(edges), sum(map(len, edges.values())), sum(bool(v) for v in graph.values()),
          len(partition), TOTAL-len(partition))
    print("Component sizes", sorted(Counter(map(len, partition)).items()))
    return partition


def permanent(columns, rows):
    # Index every triple by a pair of fields it contains. Complete
    # cancellation leaves a rational product equal to d / third.
    completions = defaultdict(list)
    for j, (_, triple) in enumerate(columns):
        for pair in combinations(triple, 2):
            completions[pair].append((j, sum(triple)-sum(pair)))
    edges = defaultdict(set)
    degrees = Counter()
    for i, r in enumerate(rows, SIZE):
        for j, third in completions[r.pair]:
            edges[r.d, third].add((j, i))
        for p in r.pair:
            degrees[r.d, p] += 1
    ds = set(r.d for r in rows)
    factorizations = Counter(a*b for a, b in product(ds, repeat=2))
    # The surviving row field is determined by the product with one
    # cancellation. Count the possible partners of this field at fixed d.
    limit = max(10, 3*max(factorizations.values()), max(degrees.values()))
    ordered = sorted(edges, key=lambda key: (-len(edges[key]), key))
    top = ordered[:6]
    print("Single cancellation bound, homogeneous bound", max(degrees.values()),
          max(10, 3*max(factorizations.values())))
    print("First pivots", [(key, VARIABLE[key[1]], len(edges[key])) for key in ordered[:10]])
    assert len(edges[top[-1]]) >= limit
    return {key: edges[key] for key in top}, edges, limit


def rational_check(columns, rows, selected, all_edges):
    # Discard coprime cross products, whose reduced numerator and
    # denominator already specify the unique input pair.
    singles = 0
    doubles = Counter()
    parent = list(range(TOTAL))

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    indexed = sorted(enumerate(rows, SIZE), key=lambda ir: ir[1].d)
    for d, entries in groupby(indexed, key=lambda ir: ir[1].d):
        distribution = Counter()
        for i, r in entries:
            for j, (x, _) in enumerate(columns):
                common = gcd(x, r.key)
                if common > VARIABLE[0]:
                    assert r.key//common == d
                    doubles[d, x//common] += 1
                    parent[root(i)] = root(j)
                elif common != 1:
                    distribution[r.key//common, x//common] += 1
        singles = max(singles, max(distribution.values(), default=0))
    print("Exact single, double, top six total", singles, max(doubles.values()),
          sum(n for _, n in doubles.most_common(6)))
    sets = defaultdict(list)
    for j in range(TOTAL):
        sets[root(j)].append(j)
    assert components(all_edges) == sorted(sets.values())
    assert {(d, VARIABLE[t]): len(v) for (d, t), v in all_edges.items()} == doubles
    assert sum(map(len, selected.values())) == sum(n for _, n in doubles.most_common(6))

    values = [Fraction(1, x) for x, _ in columns]+[Fraction(r.key) for r in rows]
    indices = {v: i for i, v in enumerate(values)}
    assert len(indices) == TOTAL
    for (d, field), pairs in selected.items():
        pivot = Fraction(d, VARIABLE[field])
        found = set()
        for i, label in enumerate(values):
            j = indices.get(pivot/label)
            if j is not None and j > i:
                found.add((i, j))
        assert found == pairs
    saved = TOTAL-len(components(selected))
    assert saved == sum(map(len, selected.values()))
    return saved


def synthetic(columns, rows, selected):
    synthetic_multiplier = 5
    total_primes = tested = broken = 0
    for bits in range(71, 84):
        first = 1 << (bits-23)
        current = 0
        for k in range(first, first+WIDTH):
            q = STEP*k+1
            assert k < STOP
            if not fmpz(q).is_prime():
                continue
            ex = 6*N
            fields = [pow(p, ex, q) for p in VARIABLE]
            inverses = [pow(v, -1, q) for v in fields]
            scale = {d: pow(synthetic_multiplier*d, ex, q) for d in set(r.d for r in rows)}
            values = [inverses[a]*inverses[b]*inverses[c] % q for _, (a, b, c) in columns]
            for r in rows:
                a, b = r.pair
                values.append(fields[a]*fields[b]*scale[r.d] % q)
            index = {v: i for i, v in enumerate(values)}
            assert len(index) == TOTAL
            inverse = [pow(v, -1, q) for v in values]
            for (d, field), expected in selected.items():
                pivot = pow(synthetic_multiplier*d*pow(VARIABLE[field], -1, q), ex, q)
                actual = set()
                for i, v in enumerate(inverse):
                    j = index.get(v*pivot % q)
                    if j is not None and j > i:
                        actual.add((i, j))
                assert actual == expected
                tested += len(actual)
                damaged = pow(synthetic_multiplier*(d+1)*pow(VARIABLE[field], -1, q), ex, q)
                assert all(values[i]*values[j] % q != damaged for i, j in expected)
                broken += 1
            current += 1
            if current == 8:
                break
        assert current == 8
        total_primes += current
    print("Synthetic primes, matched edges, rejected pivots", total_primes, tested, broken)


def costs(saved, edges, limit):
    order = 6*N
    # A pair ratio has numerator and denominator below 2^160.
    # The quotient of two pair products has both below 2^320.
    direct = comb(TOTAL, 2)*(160*order//70)
    per_pivot = comb(TOTAL, 2)*(320*order//70)
    accidental = 6*per_pivot
    largest = sorted((len(group) for group in edges.values() if len(group) > limit), reverse=True)
    for windows, p, c in ((WINDOWS, 35_583, 27), (1 << 39, 22_112, 27)):
        late = windows-EARLY
        primes = p*late*4
        composite = c*late*4
        assert primes in (62_999_146_794_620_352, 48_618_866_581_962_752)
        all_free = D(saved*primes+direct+accidental+composite*TOTAL)
        rate = all_free/((primes+composite)*TOTAL)
        fee = late*SCREEN_SECONDS*MARGIN**2/YEAR
        print("Windows, accidental extra per prime, total fraction, conditional years, percent",
              windows, (direct+accidental)/primes, rate, rate*fee, 100*rate*fee/YEARS)
        for target in (Fraction(487535-219390, 487535), Fraction(420285-203045, 420285)):
            previous = Fraction(0)
            permanent_cap = 0
            for n in range(1, TOTAL+1):
                permanent_cap += largest[n-1] if n <= len(largest) else limit
                removed = permanent_cap*primes + direct + n*per_pivot + TOTAL*composite
                estimate = Fraction(removed, TOTAL*(primes+composite))
                if estimate >= target:
                    print("Target, first possible menu, permanent cap, adjacent bounds",
                          float(target), n, permanent_cap, float(previous), float(estimate))
                    break
                previous = estimate
            else:
                raise AssertionError("missing crossing")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    columns, rows, _ = _grid()
    palette, edges, limit = permanent(columns, rows)
    recoverable = rational_check(columns, rows, palette, edges)
    synthetic(columns, rows, palette)
    costs(recoverable, edges, limit)
