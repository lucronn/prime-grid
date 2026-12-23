"""Worst-case singleton recovery and a distinguished-prime loss bound."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, lcm, log

from quadratic_line_radius_strip_singular_grid_cmdebris import COUNTS, OMISSION
from quadratic_line_radius_strip_singular_grid_cmdeep import sieve_days
from quadratic_line_radius_strip_singular_grid_cmwheel import merge

HEIGHT = 332981295
LAGS = (22, 22, 21, 20, 20)
ORDER = 17
TARGET = F(40, 49)


def mixed_value(actions):
    """Maximize the least arm probability, enumerating small rational supports."""
    unit = lcm(*(x.denominator for row in actions for x in row))
    vectors = {tuple(int(x*unit) for x in row) for row in actions}
    rows = [row for row in vectors if not any(
        other != row and all(x >= y for x, y in zip(other, row)) for other in vectors
    )]
    best = max(map(min, rows))
    scale = 1
    for a, b in combinations(rows, 2):
        for i, j in combinations(range(3), 2):
            left = b[j]-b[i]
            right = a[i]-a[j]
            if left*right <= 0:
                continue
            left, right = abs(left), abs(right)
            recovered = min(left*x+right*y for x, y in zip(a, b))
            if recovered*scale > best*(left+right):
                best, scale = recovered, left+right
    for group in combinations(rows, 3):
        x, y, z = zip(*group)
        u = [a-b for a, b in zip(x, y)]
        v = [a-b for a, b in zip(y, z)]
        weights = (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
        if min(weights) <= 0 <= max(weights):
            continue
        total = abs(sum(weights))
        recovered = abs(sum(a*b for a, b in zip(x, weights)))
        if recovered*scale > best*total:
            best, scale = recovered, total
    return F(best, scale*unit)


def actions_at(sizes, q, table, partial):
    previous = table[q-1]
    n = sum(sizes)
    for i, size in enumerate(sizes):
        first = previous[size]
        yield tuple(first if a == i else previous[n-size] for a in range(3))
        yield tuple(first if a == i else table[q-2][sizes[a]] for a in range(3))
        if q not in partial:
            continue
        cap = {3: 4, 4: 7, 5: 12}[q]
        assert previous[cap] == 1
        if n-size <= cap:
            continue
        j, k = (i+1) % 3, (i+2) % 3
        for keep in (max(0, cap-sizes[k]), min(cap, sizes[j])):
            row = [first]*3
            row[j] = F(keep, sizes[j])
            row[k] = F(cap-keep, sizes[k])
            yield tuple(row)


def guaranteed(partial):
    table = []
    checks = 0
    for q in range(6):
        row = [F(1)]
        for n in range(1, 35):
            if q <= 2 or n <= 4:
                row.append(min(F(1), F(1 << q, n)))
                continue
            value = F(1)
            for a in range(1, n//3+1):
                for b in range(max(a, n-n//2-a), (n-a)//2+1):
                    sizes = (a, b, n-a-b)
                    assert a <= b <= sizes[2] <= n//2
                    value = min(value, mixed_value(list(actions_at(sizes, q, table, partial))))
                    checks += 1
            row.append(max(value, row[-1]*(n-1)/n))
        assert all(a >= b for a, b in zip(row, row[1:]))
        table.append(row)
    assert table[3][9] == F(7, 9)
    assert table[5][33] <= F(27, 33)
    print("Extra allocations, triples, three and five questions", partial, checks,
          [str(x) for x in table[3][10:12]], [str(x) for x in table[5][30:]])
    return table[5]


def adversarial_tree():
    """Maximum weight of a subset recoverable within the external budget."""
    def weights(tree):
        if isinstance(tree, int):
            return {0: 0, 1: tree}
        left, right = map(weights, tree)
        result = {}
        for x, a in left.items():
            for y, b in right.items():
                budget = merge(x, y)
                result[budget] = max(result.get(budget, 0), a+b)
        return result

    a = (3, (3, 3))
    c = (2, (2, 2))
    b = ((2, 2), c)
    arms = ((a, (a, a)), (b, (a, a)), (b, (c, b)))
    costs = weights((arms[0], (arms[1], arms[2])))
    recovered = max(w for cost, w in costs.items() if cost <= 32)
    assert (recovered, max(costs.values())) == (65, 81)
    print("Weighted upper for 33 leaves", F(recovered, max(costs.values())))


def loss_factor(row):
    upper = max(F(r-33, comb(r, ORDER)) for r in range(34, 220))
    assert min(row[1:32]) >= TARGET
    losses = []
    for r in range(1, 220):
        rate = row[r] if r < len(row) else row[-1]*34/r
        if r > ORDER:
            loss = max(0, (TARGET-rate)*r)/comb(r, ORDER)
            losses.append((loss/upper, r))
        else:
            assert rate >= TARGET
    print("Largest relative charge and location", *max(losses))
    return max(losses)[0]


def projection(bits, delta, factor, refined=False, rate=TARGET):
    width = 4096*delta+1024
    k = (HEIGHT-3)//2
    depth = k-width
    assert depth > 2*width+7 and 3*(depth-1) > HEIGHT
    assert k+2 <= 2*depth-4 and (1+27*pow(2, depth-1, 5)) % 5 == 0
    assert 39 <= bits <= 43 and 128 <= delta <= 1024
    denominator = (HEIGHT-25)*log(2) if refined else 99999999*log(10)
    lower = .95*3.6999/(HEIGHT*log(2))
    upper = 3.7003/denominator
    scaling = F(39, bits)**(ORDER-1)*F(288, delta)
    v = 0.
    for i in reversed(range(len(LAGS))):
        a = LAGS[i]
        assert min(i+1, 4)+(a-5)+(6 if i == 0 else 5) == 24
        slots = COUNTS[i+1]
        pairs = 1.05*upper**2*(slots**2+3*slots/.0665848**2)*(1+3e-12)
        p = lower*slots-pairs
        f = 1 if i == 0 else float(rate)
        assert 4*v <= 3*f and p > 0
        original = OMISSION[2] if i == 0 else OMISSION[i+1]
        loss = original*float(scaling*(1 if i == 0 else factor))+2**-490
        v += (f-v)*p-loss

    proof = [2*((HEIGHT+7*width+13)*.0066899224+(HEIGHT+19*width+38)*linear)
             *HEIGHT/332192847/86400 for linear in (0., .001)]
    allowed = [(365-75-sieve_days(bits)-60/86400-x)/24 for x in proof]
    return v-.002, proof, allowed


if __name__ == "__main__":
    adversarial_tree()
    ordinary = guaranteed(())
    assert ordinary[31:35] == [F(40, 49), F(38, 47), F(178, 223), F(56, 71)]
    base = loss_factor(ordinary)
    assert base == F(1815, 1561)
    improved = guaranteed((3,))
    factor = loss_factor(improved)
    extra = guaranteed((3, 4, 5))
    best = loss_factor(extra)
    assert best == factor == F(22, 21) < base
    assert improved[31:35] == [F(40, 49), F(224, 277), F(4, 5), F(34, 43)]
    for bits, delta in ((39, 288), (40, 672), (42, 288)):
        value, proof, days = projection(bits, delta, best)
        print("TF, delta, W", bits, delta, 4096*delta+1024,
              "base / partial / all / adjusted", projection(bits, delta, base)[0],
              projection(bits, delta, factor)[0], value, projection(bits, delta, best, True)[0])
        print("Sieve, proof pair and allowance", sieve_days(bits), proof, days)
        assert (value > .5) == (bits != 39)
        control = projection(bits, delta, F(20, 33), rate=F(20, 33))[0]
        assert control < .5
        print("Uniform thinning to 20 of 33, floor", control)
