"""Choose inexpensive folds under uniform per-stage bounds for the 11-field GFN transform."""

from dataclasses import dataclass
from functools import lru_cache

from gfn_warp_quartet import FIELDS, N, R


K = R//4
LIMIT = 2*K


@lru_cache(None)
def primitive(q):
    for seed in range(2, q):
        w = pow(seed, (q-1)//N, q)
        if pow(w, N//2, q) == q-1:
            return w
    raise ValueError("missing transform root")


@lru_cache(None)
def worst_error(q, layer):
    """Walk all odd powers at this level up to sign, including reciprocal roots."""
    count = 1 << layer
    w = pow(primitive(q), N//(4*count), q)
    stride = w*w % q
    assert pow(stride, count, q) == q-1
    maximum = 0
    for _ in range(count):
        remainder = R*w % q
        maximum = max(maximum, min(remainder, q-remainder))
        w = w*stride % q
    assert maximum <= q//2
    return maximum


@dataclass(frozen=True, order=True)
class Schedule:
    full: int
    peak: int
    mask: str


def optimum(exact, inverse):
    """Minimize U count. Only unsafe or already more expensive prefixes are pruned."""
    levels = range(16, 0, -1) if inverse else range(18)
    errors = [[worst_error(q, i) if i < exact else q//2 for q in FIELDS] for i in levels]
    pads = [max(q-K, 2*(K-q)) for q in FIELDS]
    # In inverse the single per-field state is q+P+W, the bound on
    # both inputs to the next reduction. In forward it is just M.
    initial = [q+2*((q+3)//4) if inverse else q for q in FIELDS]
    best = None

    def search(state, mask, full, peak):
        nonlocal best
        if best is not None and full > best.full:
            return
        if len(mask) == len(levels):
            # The final inverse join corrects the shifted sum by exactly one q.
            if inverse and any(m > 2*q for m, q in zip(state, FIELDS, strict=True)):
                return
            if not inverse and any(2*m > 3*q for m, q in zip(state, FIELDS, strict=True)):
                return
            choice = Schedule(full, peak, mask)
            if best is None or choice < best:
                best = choice
            return

        layer = errors[len(mask)]
        next_error = [(m*d+R-1)//R for m, d in zip(state, layer, strict=True)]
        for letter in "AU":
            new = []
            for q, pad, m, e in zip(FIELDS, pads, state, next_error, strict=True):
                baseline = m if letter == "A" else q+pad
                # All reachable states have m >= q.
                assert m >= q
                if baseline+e >= LIMIT:
                    break
                new.append(baseline+e)
            else:
                search(new, mask+letter, full+(letter == "U"), max(peak, max(new)))

    search(initial, "", 0, max(initial))
    assert best is not None
    return best


def verify_pairing():
    """Reconstruct the source type of each inverse pair inside and between runs."""
    count = 0
    for depth in (3, 2, 1):
        half = 8 >> depth
        output = [((i//half) ^ (i//(2*half))) & 1 for i in range(16)]
        for i in range(16):
            assert output[i] != output[i ^ (2*half)]
            count += int(i < (i ^ (2*half)))

    # Inverse shared stride 16 to 256 in middle and columns.
    for lanes in (256, 512):
        scratch = [None]*(16*lanes)
        for lane in range(lanes):
            group, col = divmod(lane, 16)
            for reg in range(16):
                index = 16*(16*group+(reg ^ (8*(group % 2))))+col
                assert scratch[index] is None
                scratch[index] = reg//8
        for lane in range(lanes):
            first = 4096*(lane//256)+lane%256
            for reg in range(0, 16, 2):
                assert scratch[first+256*reg] != scratch[first+256*(reg+1)]
                count += 1

    # A column takes consecutive input registers from physical rows
    # spaced by 32. The high bit of the source register is toggled by
    # the parity of the logical transform row.
    for lane_group in range(32):
        for high in (0, 1):
            output = []
            for reg in range(16):
                physical = 32*reg+lane_group
                row = 512+16*(physical % 32)+physical//32
                output.append(high ^ (row % 2))
            for i in range(0, 16, 2):
                assert output[i] != output[i+1]
                count += 1

    # The last exchange pairs entries k and 8+k, with or without the
    # partner's lane. The source type depends only on register bit 3.
    for k in range(8):
        assert (2*k)//8 != (2*(k ^ 4)+1)//8
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable recurrence and mapping assertions")
    print("Verified pairs", verify_pairing())
    for exact in (0, 3, 6, 10, 14, 18):
        forward = optimum(exact, False)
        inverse = optimum(exact, True)
        cheap = forward.mask.count("A")+inverse.mask.count("A")
        print("Exact levels", exact, "cheap folds", cheap, "extra low products avoided",
              (cheap-17)*8, "forward", forward, "inverse", inverse)
