"""Sharp common product count for the XOR-16 column prefix at d=484."""

from hashlib import sha256
from itertools import product

import numpy as np

from gfn_discovery_parity_kernel import plan, sources
from gfn_discovery_phase_floor import minplus, mismatch
from gfn_discovery_phase_lanes import LAYOUT


def minimum(odd):
    """Cost on one offset parity after eliminating layers zero and three."""
    # Even outputs are anchored at zero. Divide all earlier phases by two.
    modulus = 32 if odd else 16
    unit = 1 if odd else 2
    pairs = np.array(list(product(range(16), repeat=2)), dtype=np.int16)
    x, y = pairs[:, None, :], pairs[None, :, :]

    def table(cost):
        values = np.array([[cost(u, v) for v in range(modulus)]
                           for u in range(modulus)], dtype=np.int16)
        if odd:
            assert np.array_equal(values, np.tile(values[:16, :16], (2, 2)))
        return values[:16, :16]

    def incoming(u, v):
        return sum(mismatch([0, modulus//2, (u+8*t//unit) % modulus,
                             (v+24*t//unit) % modulus]) for t in (0, 1))

    def outgoing(u, v, angle):
        cost = 0
        for j in (angle, angle+8):
            targets = [j, j+16] if odd else [0, 0]
            cost += mismatch([u, (v-2*j//unit) % modulus, *targets])
        return cost

    first = table(incoming)
    across = sum(first[x[:, :, b], y[:, :, b]] for b in (0, 1))
    sides = []
    for a in (0, 1):
        last = 0
        hits = 0
        for d in (0, 1):
            angle = 1+2*a+4*d
            end = table(lambda u, v: outgoing(u, v, angle))
            last += end[x[:, :, d], y[:, :, d]]
            for b in (0, 1):
                shift = 4*b*angle//unit
                hits += ((x[:, :, b]-y[:, :, d]-shift) % 16 == 0).astype(np.int16)
        # Four exact hits are impossible. The cycle defect is half the order.
        center = 4-np.minimum(3, hits)
        sides.append(minplus(minplus(center, last), center.T))
    total = minplus(across, sides[1])+minplus(sides[0], across)
    return int(total.min())


def witness():
    def branch(c):
        return [[0, c, 0, 3*c+8, 0, 5*c, 0, 7*c+8],
                [0, c, 0, 3*c+8]*2, [0, c, 0, c+24, 0, c, 0, c], [0]*8]

    return [[0]*16]+[a+b for a, b in zip(branch(1), branch(3), strict=True)]


# Independent k=5 schedule from gfn_discovery_phase_search.cpp, projected to
# sign order 32. This one allows different sites in the two partner lanes.
SCALAR = [
    [0, 0, 16, 16, 8, 13, 2, 16, 0, 27, 22, 0, 0, 0, 16, 5],
    [0, 25, 14, 19, 8, 13, 2, 23, 0, 3, 30, 1, 8, 8, 2, 13],
    [0, 9, 30, 19, 0, 25, 14, 19, 0, 3, 22, 1, 0, 3, 30, 1],
    [0, 17, 0, 9, 0, 21, 0, 25, 0, 3, 0, 11, 0, 23, 0, 3],
    [0]*16,
]


def steps(phases):
    """Natural weights for a full 32-wire column prefix."""
    tags = [0]*32
    parity = [0, 0]
    network = []
    for level, layer in enumerate(phases):
        s = 16 >> level
        operations = []
        for pair, z in enumerate(layer):
            group, t = divmod(pair, s)
            i = 2*group*s+t
            j = i+s
            k = int(f"{group:0{level}b}"[::-1], 2)
            a = (z-tags[i]) % 64
            b = (z+s*(1+2*k)-tags[j]) % 64
            tags[i] = tags[j] = z
            parity[i % 2] += a % 32 != 0
            parity[j % 2] += b % 32 != 0
            operations.append((i, j, a, b))
        network.append(operations)
    assert not any(tags)
    return network, parity


def registers(network, inverse):
    """Read both partner lanes at every site, including the generated XOR-16."""
    outside = [[2*r+side for r in range(16)] for side in (0, 1)]
    inside = [list(range(16)), list(range(16, 32))]
    lanes = [lane.copy() for lane in (inside if inverse else outside)]
    for level in (range(4, -1, -1) if inverse else range(5)):
        if level == 1 and not inverse:
            lanes = [[lanes[p][k if not half else 8+(k ^ 2)]
                      for k in range(8) for p in (0, 1)] for half in (0, 1)]
        if level == 0 and inverse:
            shuffled = [[None]*16 for _ in range(2)]
            for side, k in product((0, 1), range(8)):
                shuffled[side][k] = lanes[0][2*k+side]
                shuffled[side][8+(k ^ 4)] = lanes[1][2*k+side]
            lanes = shuffled
        layer = network[level]
        edges = {(i, j): (a, b) for i, j, a, b in layer}
        dist = 8 if level == 0 else 16 >> level
        masks = []
        for half, lane in enumerate(lanes):
            row = []
            for r in range(16):
                if r & dist:
                    continue
                i, j = sorted((lane[r], lane[r+dist]))
                a, b = edges.pop((i, j))
                row.append(int(a % 32 != 0)+2*(b % 32 != 0))
                if inverse and level == 1 and half:
                    lane[r], lane[r+dist] = j, i
                else:
                    lane[r], lane[r+dist] = i, j
            masks.append(row)
        assert not edges and masks[0] == masks[1]
        yield masks[0]
    assert lanes == (outside if inverse else inside)


def arithmetic(network, q):
    generator = next(x for x in range(2, 128) if pow(x, q//2, q) == q-1)
    u = pow(generator, (q-1)//64, q)
    assert pow(u, 32, q) == q-1
    roots = [pow(u, 1+2*int(f"{g:05b}"[::-1], 2), q) for g in range(32)]
    for basis in range(32):
        wires = [int(i == basis) for i in range(32)]
        for layer in network:
            for i, j, a, b in layer:
                x, y = wires[i]*pow(u, a, q), wires[j]*pow(u, b, q)
                wires[i], wires[j] = (x+y) % q, (x-y) % q
        assert wires == [pow(root, basis, q) for root in roots]
        for layer in reversed(network):
            for i, j, a, b in layer:
                x, y = wires[i]+wires[j], wires[i]-wires[j]
                wires[i], wires[j] = x*pow(u, -a, q) % q, y*pow(u, -b, q) % q
        assert wires == [32*int(i == basis) for i in range(32)]


def main():
    assert sha256(sources()["gfn_pair_transform.cuh"].encode()).hexdigest() == LAYOUT
    bounds = [minimum(p) for p in (0, 1)]
    assert bounds == [31, 46]
    print("Parity lower bounds", *bounds)
    assert steps(SCALAR)[1] == bounds
    network, parity = steps(witness())
    assert parity == [32, 46]
    print("Common schedule products by offset parity", *parity)
    masks = list(registers(network, False))
    assert list(registers(network, True)) == masks[::-1]
    prices = [sum(m.bit_count() for m in row) for row in masks]
    assert prices == [8, 12, 6, 7, 6] and sum(prices) == (sum(bounds)+1)//2
    print("Common logical masks", masks, "prices", prices)
    fields = plan().fields
    assert len(fields) == 11
    for q, *_ in fields:
        arithmetic(network, q)
    print("Field words per direction", len(fields)*32*32)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable phase checks")
    main()
