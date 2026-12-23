"""Lower bound on fixed forward correction sites in the oriented parity square."""

from functools import lru_cache
from hashlib import sha256
from itertools import product

from gfn_discovery_parity_kernel import sources
from gfn_discovery_phase_folds import LIMIT, Q, alternating, biased, frontier
from gfn_discovery_phase_lanes import LAYOUT


@lru_cache(None)
def subtree(depth, group, inputs):
    """Nondominated (worst register radius, folds) for the live subtree."""
    if depth == 4:
        return [(inputs[0], 0)]
    size = len(inputs)//2
    plain, weighted = inputs[:size], inputs[size:]
    if group & 2:
        plain, weighted = weighted, plain
    choices = []
    for x, y in zip(plain, weighted, strict=True):
        options = [(biased(Q, x, y, fold), fold) for fold in (0, 1)]
        choices.append([pair for pair in options if pair[0] < LIMIT])
    best = {}
    for row in product(*choices):
        radii, mask = zip(*row, strict=True)
        # The two children have the same input radii. Their orientations
        # can differ, and the code may choose a different mask in each.
        left = subtree(depth+1, 2*group, radii)
        right = subtree(depth+1, 2*group+1, radii)
        for (x, a), (y, b) in product(left, right):
            radius = max(x, y)
            cost = sum(mask)+a+b
            best[radius] = min(best.get(radius, cost), cost)
    return frontier(best.items())


def first_run():
    # Retain only the lower half-warp constraints after the XOR-16 exchange.
    # Both lanes have identical entry radii at each of their eight sites.
    candidates = []
    for mask in product((0, 1), repeat=8):
        inputs = tuple(biased(Q, Q, Q, fold) for fold in mask for _ in range(2))
        for radius, cost in subtree(0, 0, inputs):
            candidates.append((radius, cost+sum(mask)))
    return frontier(candidates)


def check_transposes():
    """Each old register is broadcast as a radius to one whole next vector."""
    assert sha256(sources()["gfn_pair_transform.cuh"].encode()).hexdigest() == LAYOUT
    # For each old register use a new lane in the lower half of the first
    # column exchange. The column swizzle adds the same XOR on both sides.
    for register in range(16):
        lane = 16*register
        mask = 4*(register % 4)
        for i in range(16):
            raw = (16*register+(i ^ mask))*16+lane%16
            old_register, outer = divmod(raw, 256)
            assert old_register == register and outer < 256
            assert outer >> 8 == lane >> 8
        # The global column write has word offset group*32+register*1024.
        # Middle loads change the tile, keeping both terms constant.
        for group in range(32):
            physical = group+32*register
            assert physical*32 == group*32+register*1024

    # Padded 16-word vectors in the middle. Ignore permutations within
    # the new vector, which visit its sixteen input registers exactly once.
    for lane in range(256):
        for i in range(16):
            vector_group = 68*(lane >> 4)+17*(i >> 2)+(lane & 15)
            assert vector_group//68 == lane >> 4
            scalar_group = 17*(lane >> 2)+i
            old_register = 4*((scalar_group % 68)//17)+(lane & 3)
            assert old_register == lane % 16


def main():
    check_transposes()
    control = alternating(Q)
    candidates = first_run()
    for layer in (5, 9, 13, 17):
        if layer != 5:
            subtree.cache_clear()
            candidates = frontier((radius, old+cost)
                                  for x, old in candidates
                                  for radius, cost in subtree(0, 0, (x,)*16))
        print("layers, frontier length, cheapest (radius, folds)",
              layer, len(candidates), candidates[-1])
        assert candidates[-1] == (control[layer-1], 4*(layer-1))

    # The terminal half-fold needs |x| < 3*2^29. Each of the eight sites
    # sees the largest preceding radius on both arms in some lane.
    cap = 3*(1 << 29)
    assert biased(Q, Q, Q, 0) >= cap
    assert all(x >= Q for x, _ in candidates)
    assert min(c+8 for x, c in candidates if biased(Q, x, x, 1) < cap) == 72
    print("minimum sites, total forward warp folds", 72, 72*45056)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable orientation checks")
    main()
