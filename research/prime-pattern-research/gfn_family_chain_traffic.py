"""Sum auxiliary, field, conversion and seed requests for one mixed span."""

from gfn_family_chain_map import FIELDS, PLANE, ROWS, SIZE
from gfn_family_chain_paths import STEPS, WARPS


def contacts(indices, width):
    offsets = [i*width for i in indices]
    assert all(0 <= i < SIZE*width for i in offsets)
    return tuple(len({i//line for i in offsets}) for line in (32, 128))


def plus(*pairs):
    return tuple(map(sum, zip(*pairs, strict=True)))


def times(n, pair):
    return tuple(n*x for x in pair)


def auxiliary(indices, chain, seed):
    if chain:
        parent = [((i//2) & ~8192) | ((i & 1) << 20) for i in indices]
        step = 8192
    else:
        parent = [i//2 for i in indices]
        step = SIZE//2
    parity = plus(contacts(parent, 1), contacts([i+step for i in parent], 1))
    # The two ordinary seed digits share a warp. Only odd lanes project.
    draws = indices[1::2] if seed and not chain else indices
    other = contacts(draws, 2)
    if not seed:
        other = plus(other, contacts(indices, 1))
    return parity, other


def census():
    # A warp starts at a multiple of 32. Its low row bits exhaust all
    # alignments of the two parity streams, even at a cyclic boundary.
    regular = {}
    seeds = {}
    for chain in (False, True):
        normal = {auxiliary(range(32*r, 32*r+32), chain, False) for r in range(ROWS)}
        regular[chain], = normal
        if chain:
            # The emitted assembly bypasses projection AND beta on phase 128.
            groups = [[127*PLANE + (32*r+j-1) % PLANE for j in range(32)] for r in range(ROWS)]
        else:
            groups = [[((16*b+j//2)*4096-2+j%2) % SIZE for j in range(32)] for b in range(32)]
        seeds[chain] = plus(*(plus(*auxiliary(group, chain, True)) for group in groups))
    assert regular == {False: ((2, 2), (3, 2)), True: ((4, 4), (3, 2))}
    # Forward conversion moves draws and parity, reverse moves only parity.
    natural = range(32)
    transposed = [i*PLANE for i in natural]
    conversions = times(WARPS, plus(*(contacts(group, width) for width in (1, 2, 1)
                                     for group in (natural, transposed))))
    assert conversions == times(WARPS, (100, 99))
    print("Regular parity, draws+next", regular, "seeds", seeds, "conversions", conversions)
    return regular, seeds, conversions


def span():
    regular, seeds, conversions = census()
    field_warps = WARPS*FIELDS
    row_fields = ROWS*FIELDS
    for name, middle, carry, seed, move in (("ordinary", 2, 1, 1, 0), ("chain", 4, 1, 4, 33),
                                             ("paired", 2, 2, 6, 17), ("conditional", 2, 2, 6, 17),
                                             ("split", 2, 1, 4, 17), ("joint", 2, 1, 4, 17)):
        mapped = name != "ordinary"
        parity, other = regular[mapped]
        parity_warps = WARPS//2 if name in ("conditional", "joint") else WARPS
        normal = plus(times(WARPS, other), times(parity_warps, parity))
        aux = times(STEPS-1, plus(normal, seeds[mapped]))
        if mapped:
            aux = plus(aux, conversions)
        fields = plus(times(2*STEPS*field_warps, (4, middle)),
                      times((STEPS-1)*field_warps, (24, 8+2*carry)),
                      times((STEPS-1)*row_fields, (10 if mapped else 1, seed)),
                      times(2*field_warps, (36 if mapped else 0, move)))
        combined = plus(fields, aux)
        if not mapped:
            baseline = combined
        print(name, "field", fields, "aux", aux, "total", combined,
              "change", *(f"{x/y-1:.6%}" for x, y in zip(combined, baseline, strict=True)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable traffic checks")
    span()
