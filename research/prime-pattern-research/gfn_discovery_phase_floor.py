"""Finite phase-packing certificates for the external prime-test butterflies."""

from fractions import Fraction
from itertools import product
from math import ceil

import numpy as np


BITS = (0, 1)
MID = ((0, 4, 0, 0), (0, 5, 2, 3), (6, 4, 6, 0), (2, 5, 0, 3))


def mismatch(values):
    """Fewest incident edges paid by choosing one common vertex phase."""
    return len(values)-max(values.count(x) for x in values)


def minplus(left, right):
    """Eliminate the common endpoint of two pair costs."""
    return np.stack([(row[:, None]+right).min(axis=0) for row in left])


def free_three():
    """Half-order labels suffice in the central four cells of an eight-cycle."""
    pairs = np.array(list(product(range(4), repeat=2)), dtype=np.int16)
    x, y = pairs[:, None], pairs[None, :]

    def center(a):
        hits = sum(((x[:, :, b]-y[:, :, d]-2*a*b) % 4 == 0).astype(np.int16)
                   for b, d in product(BITS, repeat=2))
        return 4-np.minimum(3, hits)

    def outer(delta):
        return 2+np.count_nonzero((y-x-delta) % 4, axis=2)

    first, second = center(0), center(1)
    cross = outer(0)
    path = first
    for cost in (outer([0, 2]), first.T, cross, second, outer([-1, -3]), second.T, cross):
        path = minplus(path, cost)
    assert path.diagonal().tolist() == [16]*16
    print("Free three, all 16 start pairs", path.diagonal().min())


def prefix_four():
    """Fix the zero input phase. Use free or zero output phase as indicated."""
    pairs = np.array(list(product(range(16), repeat=2)), dtype=np.int16)
    x, y = pairs[:, None], pairs[None, :]

    def star(left, right, a, b):
        # Minimize four edge costs for the common vertex. The two
        # constant targets need not be distinct at a fixed exit.
        votes = [np.zeros((256, 256), np.int16)+label for label in (left, right, a, b)]
        scores = [sum((v == u).astype(np.int16) for u in votes) for v in votes]
        return 4-np.maximum.reduce(scores)

    incoming = 0
    for b, t in product(BITS, repeat=2):
        incoming += star((x[:, :, b]+4*t) % 16, (y[:, :, b]+12*t) % 16, 0, 8)

    def suffix(a, fixed):
        total = np.zeros((256, 256), dtype=np.int16)
        for d in BITS:
            j = 1+2*a+4*d
            left = (x[:, :, 0], (x[:, :, 1]-2*j) % 16)
            right = (y[:, :, 0], (y[:, :, 1]-2*j) % 16)
            if fixed:
                total += star(*left, 0, 0)+star(*right, j, j+8)
            else:
                shared = np.logical_or.reduce([(v-u-j) % 8 == 0 for u in left for v in right])
                total += 4-(left[0] == left[1])-(right[0] == right[1])-shared
        return total

    for fixed in (False, True):
        top, bottom = suffix(0, fixed), suffix(1, fixed)
        costs = minplus(incoming, bottom)+minplus(top, incoming)
        i, j = np.unravel_index(costs.argmin(), costs.shape)
        k = int(np.argmin(incoming[i, :]+bottom[:, j]))
        h = int(np.argmin(top[i, :]+incoming[:, j]))
        panel = pairs[[i, h, k, j]].reshape(2, 2, 2).tolist()
        # Direct enumeration at this witness, without the suffix formula.
        total = 0
        for b, c, t in product(BITS, repeat=3):
            targets = [0, 8, (panel[0][c][b]+4*t) % 16, (panel[1][c][b]+12*t) % 16]
            total += mismatch(targets)
        for a, d in product(BITS, repeat=2):
            angle = 1+2*a+4*d
            inputs = [(p[0], (p[1]-2*angle) % 16) for p in panel[a]]
            rows = []
            for u, v in product(range(16), repeat=2):
                initial = sum(word != value for pair, value in zip(inputs, (u, v), strict=True)
                              for word in pair)
                if fixed:
                    last = 2*(u != 0)+(v != angle)+(v != angle+8)
                else:
                    last = sum((v-u-twiddle) % 16 != 0 for twiddle in (angle, angle+8))
                rows.append(initial+last)
            total += min(rows)
        assert total == int(costs.min()) == (31 if fixed else 30)
        print("Fixed input, fixed output", fixed, "products", total, "central pairs", panel)


def cover():
    """Check every anchored set cover of cost at most 12 with cheapest columns."""
    menus = sorted([frozenset(i for i in range(4) if mask >> i & 1)
                    for mask in range(1, 16)], key=len)
    minimum = 32
    for rows in product(menus, repeat=4):
        charge = sum(map(len, rows))
        if 0 not in rows[0] or charge > 8:
            continue
        for b in range(4):
            charge += next(len(menu) for menu in menus
                           if all(any((v-a*b) % 4 in rows[a] for v in menu)
                                  for a in range(4)))
        minimum = min(minimum, charge)
    assert minimum == 12
    print("Four by four cover", minimum)


def free_four():
    """Complete either side of a fixed 4-by-4 midpoint over phases modulo 16."""
    phases = [dict() for _ in range(5)]
    for a, b in product(range(4), repeat=2):
        phases[2][a, b] = MID[a][b]
    for b in range(8):
        bit, c = divmod(b, 4)

        def incoming(pair):
            first = 2-int((pair[0]-pair[1]) % 8 == 0)
            return first+sum((pair[a]-MID[a+2*d][c]-4*bit*(a+2*d)) % 16 != 0
                             for a, d in product(BITS, repeat=2))

        pair = min(product(range(16), repeat=2), key=incoming)
        for a in BITS:
            phases[1][a, b] = pair[a]
        for t in BITS:
            phases[0][0, b+8*t] = pair[0]
    for a in range(8):
        def outgoing(pair):
            last = 2-int((pair[1]-pair[0]-a) % 8 == 0)
            return last+sum((MID[a % 4][2*t+c]-pair[c]-2*a*t) % 16 != 0
                            for t, c in product(BITS, repeat=2))

        pair = min(product(range(16), repeat=2), key=outgoing)
        for b in BITS:
            phases[3][a, b] = pair[b]
        for d in BITS:
            phases[4][a+8*d, 0] = pair[0]

    def path(a, b):
        total = 0
        for t in range(4):
            stride = 8 >> t
            dest = a % (2 << t), b % stride
            source = a % (1 << t), b % (2*stride)
            total += phases[t+1][dest]-phases[t][source]+dest[0]*(b & stride)
        return total

    for a, b in product(range(16), repeat=2):
        assert (path(a, b)-a*b-phases[4][a, 0]+phases[0][0, b]) % 16 == 0
    counts = []
    for t in range(4):
        stride = 8 >> t
        count = 0
        for (a, b), p in phases[t].items():
            for d in BITS:
                freq = a+(d << t)
                angle = phases[t+1][freq, b % stride]-p+freq*(b & stride)
                count += angle % 16 != 0
        counts.append(count)
    assert sum(counts) == 44
    print("Free four, 256 path phases, products", counts)
    # Evaluate the phase graph as a length-16 Fourier matrix. Squaring
    # the primitive 32nd root kills the sign ambiguity of every edge.
    q = 1_103_626_241
    root = next(pow(g, (q-1)//16, q) for g in range(2, 100) if pow(g, (q-1)//2, q) == q-1)
    assert pow(root, 8, q) == q-1
    for basis in range(16):
        data = {(0, b): int(b == basis)*pow(root, phases[0][0, b], q) for b in range(16)}
        for t in range(4):
            stride = 8 >> t
            updated = {}
            for a, b in phases[t+1]:
                value = 0
                for bit in BITS:
                    src = a % (1 << t), b+stride*bit
                    angle = phases[t+1][a, b]-phases[t][src]+a*stride*bit
                    value += data[src]*pow(root, angle, q)
                updated[a, b] = value % q
            data = updated
        assert all(data[a, 0] == pow(root, a*basis+phases[4][a, 0], q) for a in range(16))


def window_gauge():
    """Compare global and local edge phases in units of 1 / 2**(h+b)."""
    for b in range(1, 5):
        for h in range(1, 19-b):
            for prefix in {0, (1 << (h-1))-1}:
                for j in range(b):
                    stride = 1 << (b-1-j)
                    for a, v in product(range(2 << j), range(2*stride)):
                        frequency = prefix+(a << (h-1))
                        original = (1+2*frequency)*(v & stride)
                        source_shift = (1+2*prefix)*v
                        dest_shift = (1+2*prefix)*(v % stride)
                        local = (a << h)*(v & stride)
                        assert original == local+source_shift-dest_shift
    print("Window phase change verified through depth 18 at both prefix extremes")


def rectangles():
    for length in range(1, 9):
        n = 1 << length

        def route(row, column):
            return sum((row % (2 << t))*(column & (n >> (t+1))) for t in range(length))

        for a, b in product(range(0, n, 2), repeat=2):
            holonomy = route(a, b)+route(a+1, b+1)-route(a+1, b)-route(a, b+1)
            assert holonomy % n == 1
        if n >= 4:
            # Varying the wrong bit loses the required order.
            wrong = route(0, 0)+route(2, 1)-route(2, 0)-route(0, 1)
            assert wrong % n == 2
    print("Endpoint rectangles verified through length eight")


def bound(depth, packets):
    """Exact ceiling on the integral price implied by the phase inequalities."""
    assert sum(packets) == depth-4
    floors = {2: Fraction(5, 8), 3: Fraction(16, 16), 4: Fraction(44, 32)}
    base = Fraction(30, 16)+sum(floors[p] for p in packets)
    assert packets[-2:] in ([3, 2], [3, 3])
    # In the final two short packets the uniform projection earns an
    # additional order-16 rectangle, beyond all the wider windows.
    tail = Fraction(1, 32)+sum(Fraction(depth//r+1, 2**(r+1)) for r in range(5, depth+1))
    lower = ceil((base+tail)*(1 << depth))
    ordinary = depth*(1 << (depth-1))
    print("Depth, packet term, longer rectangles, products, standard, maximum cut %",
          depth, base, tail, lower, ordinary, round(100*(1-lower/ordinary), 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all phase checks")
    free_three()
    prefix_four()
    cover()
    free_four()
    window_gauge()
    rectangles()
    bound(9, [3, 2])
    bound(18, [4, 4, 3, 3])
