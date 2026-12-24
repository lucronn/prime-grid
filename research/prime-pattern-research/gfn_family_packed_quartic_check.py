"""Integer range and cost certificates for the packed prime-test transform."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

from gfn_discovery_five_exchange_price import controls
from gfn_discovery_parity_check import output_limit
from gfn_discovery_parity_kernel import plan
from gfn_family_packed_quartic import INERT, K, L, R, SPLIT


# Integer price of an ordinary fold, followed by potentials at widths 1,...,m.
# Each pair lists forward, then inverse. These are certificates, not fit data.
TARIFFS = {
    3: ((8, (0, 4, 6)), (56, (0, 30, 40))),
    4: ((52, (0, 24, 36, 42)), (10, (0, 4, 8, 8))),
    5: ((116, (0, 48, 72, 84, 90)), (48, (0, 18, 26, 44, 44))),
}

# Also allow every four-complex block to move its rotations to the
# separate odd branches. Each direction can choose independently.
MIXED = {
    3: ((38, (0, 16, 24)), (14, (0, 6, 8))),
    4: ((22, (0, 8, 12, 16)), (14, (0, 4, 8, 8))),
    5: ((156, (0, 56, 84, 112, 126)), (34, (0, 12, 16, 24, 24))),
}


def capacity(q):
    return (R-1)//(q-1)


def limits(q):
    """Upper bounds for the short-ring implementation, also valid at full length."""
    h = q//2
    assert 3*K < 4*q and q < 11*K//10
    assert 2*h < R//2
    first = h + (R//2*q + h*h)//R
    second = (R//2*q + first*h + 4*h*abs(K-q))//R
    third = (R//2*q + second*h + 4*first*abs(K-q))//R
    peak = max(first, second, third)
    assert peak < R//2 and max(second, third) < q
    assert (R//2)*peak + 4*peak + R//2 < 1 << 63
    dot = 8*h*h
    assert dot + R//2*q < 1 << 63
    finish = (dot + R//2*q)//R
    assert finish <= q+h < R//2
    if q in SPLIT:
        assert h <= output_limit(q) < q-1
    else:
        assert h < q-1
    return first, second, third, dot, finish


def sizes():
    """Count complex groups of four and two by two independent tree traversals."""
    groups, pairs = [0, 0], [0, 1]
    for e in range(2, 19):
        groups.append(groups[-1]+2*groups[-2]+2**(e-2))
        pairs.append(pairs[-1]+2*pairs[-2])
    paths = Counter({18: 1})
    full = 0
    for e in range(18, 1, -1):
        full += paths[e]*2**(e-2)
        paths[e-1] += paths[e]
        paths[e-2] += 2*paths[e]
    assert groups[-1] == full == (26*L+1)//9
    assert pairs[-1] == paths[1] == (L-1)//3
    assert 6*full + 2*paths[1] == 18*L
    return full, paths[1]


def direct(m, backward, unit, prices, mixed):
    """Minimize each literal block over inputs, two fold choices and shear resets."""
    widths = range(1, m+1)
    phi = dict(zip(widths, prices, strict=True))

    def wires(x, updates):
        # A raw sum can be folded before it is stored. An unguarded
        # shear growing beyond m must be replaced by a guarded one.
        choices = [(1, unit)]
        if x <= m:
            choices.append((x, 0))
        for _ in range(updates):
            fresh = []
            for v, fee in choices:
                fresh.append((1, fee+unit//2))
                if v < m:
                    fresh.append((v+1, fee))
            choices = fresh
        return choices

    def exit_cost(x):
        return min(fee+phi[v] for v, fee in wires(x, 0))

    def separate(a, b, c, d, k, j):
        if backward:
            def finish(z, count):
                return min(f+phi[x] for x, f in wires(z, count))

            plain = exit_cost(a+b)+exit_cost(c+d)
            return plain+min(f+g+finish(x+y, k)+finish(x+y, j)
                             for x, f in wires(a+b, 0) for y, g in wires(c+d, 0))

        def join(z, partner):
            return min(f+2*exit_cost(x+partner) for x, f in wires(z, 0))

        return min(f+g+join(x+y, c)+join(x+y, d)
                   for x, f in wires(a, k) for y, g in wires(b, j))

    def group(a, b, c, d, k, j):
        if backward:
            left = wires(a+b, k)
            right = wires(c+d, j)
            plain = exit_cost(a+b)+exit_cost(c+d)
            cost = plain+min(f+g+2*exit_cost(x+y) for x, f in left for y, g in right)
        else:
            cost = min(f+2*exit_cost(x+c) for x, f in wires(a+b, k))
            cost += min(f+2*exit_cost(x+d) for x, f in wires(a+b, j))
        if mixed:
            cost = min(cost, separate(a, b, c, d, k, j))
        return cost-phi[a]-phi[b]-phi[c]-phi[d]

    def pair(a, b, k):
        if backward:
            cost = exit_cost(a+b)+min(f+phi[x] for x, f in wires(a+b, k))
        else:
            cost = min(f+2*exit_cost(a+x) for x, f in wires(b, k))
        return cost-phi[a]-phi[b]

    large = [min(group(*z, k, j) for z in product(widths, repeat=4))
             for k, j in ((1, 1), (1, 2), (2, 2))]
    small = [min(pair(a, b, k) for a, b in product(widths, repeat=2)) for k in (1, 2)]
    return large, small


def factored(m, backward, unit, prices, mixed):
    """Independent elimination by branch and sum. No four-input enumeration."""
    p = {i+1: v for i, v in enumerate(prices)}
    widths = list(p)
    incoming = {z: max(p[a]+p[z-a] for a in widths if z-a in p)
                for z in range(2, 2*m+1)}

    def end(z):
        return p.get(z, unit)

    def advance(costs, count):
        # In one update every state can reset. A skip shifts by one bin.
        row = {x: fee for x, fee in costs.items() if x <= m}
        reset = min(costs.values())+unit
        row[1] = min(row.get(1, reset), reset)
        for _ in range(count):
            row = {1: min(row.values())+unit//2,
                   **{x+1: v for x, v in row.items() if x < m}}
        return row

    if backward:
        starts = {z: end(z)-v for z, v in incoming.items()}
        arms = [advance(starts, k) for k in (1, 2)]
        small = [min(v+p[x] for x, v in arm.items()) for arm in arms]
        large = [min(f+g+2*end(x+y) for x, f in arms[i].items()
                     for y, g in arms[j].items()) for i, j in ((0, 0), (0, 1), (1, 1))]
        if mixed:
            odd = advance(starts, 0)
            joins = {x+y for x in odd for y in odd}
            fees = {z: min(odd[x]+odd[z-x] for x in odd if z-x in odd) for z in joins}

            def tail(z, k):
                return min(v+p[x] for x, v in advance({z: 0}, k).items())

            other = [min(f+tail(z, i)+tail(z, j) for z, f in fees.items())
                     for i, j in ((1, 1), (1, 2), (2, 2))]
    else:
        finish = {x: min(2*end(x+c)-p[c] for c in widths) for x in widths}

        def branch(z, k):
            return min(v+finish[x] for x, v in advance({z: 0}, k).items())

        small = [min(branch(z, k)-p[z] for z in widths) for k in (1, 2)]
        large = [min(branch(z, i)+branch(z, j)-fee for z, fee in incoming.items())
                 for i, j in ((1, 1), (1, 2), (2, 2))]
        if mixed:
            arms = [advance({x: -p[x] for x in widths}, k) for k in (1, 2)]
            other = [min(f+g+2*branch(x+y, 0) for x, f in arms[i].items()
                         for y, g in arms[j].items()) for i, j in ((0, 0), (0, 1), (1, 1))]
    if mixed:
        large = [min(a, b) for a, b in zip(large, other, strict=True)]
    return large, small


def certificate(m, full, pairs, *, mixed=False):
    cost = F(0)
    tariffs = MIXED if mixed else TARIFFS
    for inverse, (unit, prices) in enumerate(tariffs[m]):
        assert prices[0] == 0 and list(prices) == sorted(prices) and prices[-1] < unit
        large, small = direct(m, inverse, unit, prices, mixed)
        assert (large, small) == factored(m, inverse, unit, prices, mixed)
        print("Capacity, inverse, unit, big/small minima", m, inverse, unit, large, small)
        # Two scalar groups per complex group. Allow either ordering in each rotation.
        four = min(large[0]+large[2], 2*large[1])
        cost += F(full*four + pairs*sum(small), 2*L*unit)
        if not inverse:
            cost -= F(prices[-1], unit)
    return cost


def compare():
    fields = SPLIT + INERT
    peaks = [limits(q) for q in fields]
    print("First, second, third, dot, reduced peaks", *map(max, zip(*peaks, strict=True)))
    print("Split and inert capacity counts", Counter(map(capacity, SPLIT)), list(map(capacity, INERT)))
    groups, pairs = sizes()
    print("Four/two per transform", groups, pairs)
    floors = {m: certificate(m, groups, pairs) for m in TARIFFS}
    print("Also allowing separate odd rotations")
    mixed = {m: certificate(m, groups, pairs, mixed=True) for m in MIXED}
    for m, floor in floors.items():
        print("Paired and mixed guard floors", m, floor, float(floor), mixed[m], float(mixed[m]))
    active = [capacity(q) for q, *_ in plan().fields if q in SPLIT]
    assert len(active) == 6
    for w in (1, 2):
        reference, carry, _ = controls(F(w))
        old = reference/11
        assert old == F(504+512+83+72*w, 16)+18
        shears = F(6*groups+3*pairs, L)
        new = 3*shears + 18 + F(18+16+36*w, 8)
        assert new == F(237, 4) + 18 + F(9*w, 2) - F(1, L)
        room = old-new
        print("Wide, reference, bare, room", w, float(old), float(new), float(room))
        for m, floor in floors.items():
            assert floor > room + F(1, 2)
            assert (mixed[m] > room + F(1, 2)) == (m <= 4)
            # Even free terminal twists OR saving one wide product
            # per mixed complex product lose at both tariffs for m<=4.
            if m <= 4:
                assert floor > room + F(1, 2) + max(F(18, 8), w)
            print("Capacity, floor total, deficit, break-even guard fraction",
                  m, float(new+floor), float(floor-room), float(room/floor))
        loss = sum(floors[m]-room for m in active)
        print("Physical capacities, extra units per digit, percent incl direct carry",
              active, float(loss), float(100*loss/(reference+carry)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all interval and price checks")
    compare()
