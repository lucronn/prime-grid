"""Fit rational Lucas jumps, including jumps on the decimated orbit actually visited."""

from collections import Counter
from itertools import product

from flint import fmpz, fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx


def orbit(p):
    modulus = 2**p - 1
    t = 4
    x, y = fmpz(2), fmpz(1)
    result = []
    for _ in range(p - 1):
        assert 2 * x % modulus == t
        result.append(t)
        t = (t * t - 2) % modulus
        x, y = (x * x + 3 * y * y) % modulus, (2 * x * y) % modulus
    assert result[-1] == 0 and len(set(result)) == len(result)
    return result


def equations(states, degree, modulus):
    table = []
    for x, y in states:
        row = [1]
        for _ in range(degree):
            row.append(row[-1] * x % modulus)
        table.append(row + [-y * power % modulus for power in row])
    return table


def evaluate(poly, x, modulus):
    value = 0
    for c in reversed(poly):
        value = (value * x + c) % modulus
    return value


def fit(states, degree, modulus):
    """Return an interpolant if the first rows have nullity one, or detect a rank loss."""
    count = 2 * degree + 1
    table = equations(states[:count + 1], degree, modulus)
    field = fmpz_mod_ctx(modulus)
    reduced, rank = fmpz_mod_mat(table[:-1], field).rref()
    if rank < count:
        return None
    pivots = [next(j for j in range(count + 1) if reduced[i, j]) for i in range(count)]
    free, = set(range(count + 1)) - set(pivots)
    vector = [1] * (count + 1)
    for i, j in enumerate(pivots):
        vector[j] = -int(reduced[i, free]) % modulus
    assert all(sum(c * b for c, b in zip(vector, row)) % modulus == 0 for row in table[:-1])
    num, den = vector[:degree + 1], vector[degree + 1:]
    scores = []
    for x, y in states:
        b = evaluate(den, x, modulus)
        scores.append(bool(b) and evaluate(num, x, modulus) == y * b % modulus)
    full_rank = fmpz_mod_mat(table, field).rank() == count + 1
    assert not full_rank or not scores[count]
    return scores, full_rank


def experiments():
    stats = Counter()
    for p in (61, 89, 107, 127, 521, 607, 1279, 2203):
        values = orbit(p)
        for degree in (1, 2, 4, 8):
            train = 2 * degree + 1
            lags = (1, 2, 3, 4, 7, 9, 17, 31, 61, p // 4, p // 2)
            for lag in sorted(set(lags)):
                if lag <= 0:
                    continue
                for stride in sorted({1, lag}):
                    positions = range(0, len(values) - lag, stride)
                    if len(positions) < train + 1:
                        continue
                    states = [(values[j], values[j + lag]) for j in positions]
                    result = fit(states, degree, 2**p - 1)
                    if 2**lag < degree:
                        # Multiples of the known exact solution give rank deficiency.
                        assert result is None
                        stats["redundant"] += 1
                        continue
                    assert result is not None
                    scores, full_rank = result
                    assert all(scores[:train])
                    if 2**lag == degree:
                        assert all(scores) and not full_rank
                        stats["identity fits"] += 1
                        stats["identity checks"] += len(scores) - train
                        continue
                    sample = "stride one" if stride == 1 else "stride lag"
                    stats[sample, "fits"] += 1
                    stats[sample, "rank exclusions"] += int(full_rank)
                    stats[sample, "holdouts"] += len(scores) - train
                    stats[sample, "hits"] += sum(scores[train:])
    print(dict(stats))


def transition(f, g, ring):
    """Given f/g, recover a possible next rational function from its even powers."""
    top, bottom = f * f - 2 * g * g, g * g
    if any(a[i] for a in (top, bottom) for i in range(1, a.degree() + 1, 2)):
        return None
    x = ring.gen()
    def descend(poly):
        result = ring(poly.coeffs()[::2])(x + 2)
        assert result(x * x - 2) == poly
        return result
    return descend(top), descend(bottom)


def transition_checks(q, degree):
    """Enumerate all reduced nonconstant rational maps of bounded degree over F_q."""
    ring = fmpz_mod_poly_ctx(q)
    x = ring.gen()
    chebyshev = [ring([2]), x]
    for _ in range(2, degree + 1):
        chebyshev.append(x * chebyshev[-1] - chebyshev[-2])
    counts = Counter()
    for j in range(degree + 1):
        for low in product(range(q), repeat=j):
            g = ring(list(low) + [1])
            for entries in product(range(q), repeat=degree + 1):
                f = ring(list(entries))
                n = max(f.degree(), j)
                if n == 0 or f.gcd(g) != 1:
                    continue
                expected = g == 1 and f in (chebyshev[n], -chebyshev[n])
                steps = (2 * n).bit_length()
                pair = (f, g)
                for s in range(steps):
                    pair = transition(*pair, ring)
                    if pair is None:
                        counts[s] += 1
                        break
                assert (pair is not None) == expected
                if expected:
                    counts["full"] += 1
    assert counts["full"] == 2 * degree
    print("field", q, "max degree", degree, "total", sum(counts.values()), dict(counts))


def budget():
    p = 337_223_773
    lag = 110_664
    starts = p - 1 - lag
    for count, degree in ((1, 8), (64, 256), (64, 1024)):
        depth = (2 * degree).bit_length()
        run = depth * (1 + 4 * degree * count * count)
        assert run < starts
        print("dictionary", count, "degree", degree, "maximum run", run, "starts", starts)


if __name__ == "__main__":
    experiments()
    transition_checks(7, 2)
    transition_checks(5, 3)
    budget()
